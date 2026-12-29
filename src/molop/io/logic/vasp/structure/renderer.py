"""Write VASP 5 geometry records in source atom and image order."""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from functools import cached_property
from itertools import groupby
from math import isfinite
from typing import Any, Literal

import numpy as np

from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_types import WriterPlan
from molop.io.export_report import record_writer_mode
from molop.io.frame_selection import FrameSelector, normalize_frame_selector
from molop.io.logic.qm.periodic_writer import (
    CellInput,
    PeriodicSites,
    periodic_export_structure,
    positions_agree,
)
from molop.io.logic.qm.render_geometry import position_values
from molop.io.logic.vasp.structure._header import CONFIGURATION
from molop.io.logic.vasp.structure._requirements import POSCAR, XDATCAR
from molop.io.logic.vasp.structure._requirements import structure_paths as structure_paths
from molop.io.logic.vasp.structure._requirements import use_xdatcar_flags as _use_xdatcar_flags
from molop.structure.utils import pt
from molop.utils.functions import integer_index


def use_xdatcar_flags(source: Any, include_selective_dynamics: bool | None) -> bool:
    """Keep the source-based helper available to existing callers."""
    native = (
        include_selective_dynamics is None
        and getattr(source, "configuration_index", None) is not None
    )
    return _use_xdatcar_flags(native, include_selective_dynamics)


def _title(source: Any, title: str | None, trajectory: bool) -> str:
    if title is None:
        comments = getattr(source, "comments", None)
        if isinstance(comments, str):
            title = comments
        elif comments is not None and callable(getattr(comments, "first_text", None)):
            title = comments.first_text(kind="title")
        else:
            title = ""
        if title is None or (title == "" and getattr(source, "coordinate_mode", None) is None):
            title = "MolOP"
    if not isinstance(title, str):
        raise TypeError("VASP title must be a string")
    if "\0" in title or (title and title.splitlines() != [title]):
        raise ValueError("VASP title must occupy a single line")
    if trajectory and (CONFIGURATION.match(title) or "Direct configuration=" in title):
        raise ValueError("XDATCAR title conflicts with a configuration marker")
    # Keep an intentional leading U+FEFF in the title distinct from a file BOM.
    if title.startswith("\ufeff"):
        return " " + title
    return title


def _triple(row: np.ndarray) -> str:
    # Each decimal converts back to the same float, including tiny components.
    if not all(map(isfinite, row)):
        raise ValueError("Expected finite VASP coordinates")
    return " ".join(str(float(component)) for component in row)


@dataclass(frozen=True, slots=True)
class _Image:
    structure: PeriodicSites
    title: str
    mode: str
    index: int | None


def _groups(structure: PeriodicSites) -> tuple[tuple[str, int], ...]:
    # Sorting would detach site constraints and potentials from their atoms.
    return tuple(
        (pt.GetElementSymbol(number), sum(1 for _ in group))
        for number, group in groupby(structure.atoms)
    )


def _header(image: _Image, groups: tuple[tuple[str, int], ...]) -> str:
    lines = [image.title, "1.0"]
    lines.extend(map(_triple, image.structure.cell.vectors.m_as("angstrom")))
    lines.extend((" ".join(symbol for symbol, _ in groups), " ".join(str(n) for _, n in groups)))
    if image.structure.selective_dynamics is not None:
        lines.append("Selective dynamics")
    return "\n".join(lines)


def _configuration_index(source: Any, source_index: int, value: Any) -> int:
    if value is None:
        frame_id = getattr(source, "frame_id", None)
        value = (
            integer_index(
                source_index if frame_id is None else frame_id, message="Invalid frame ID"
            )
            + 1
        )
    index = integer_index(value, message="XDATCAR configuration_index must be an integer")
    if index < 0:
        raise ValueError("XDATCAR configuration_index cannot be negative")
    return index


def _positions(structure: PeriodicSites, mode: str) -> np.ndarray:
    coords = position_values(structure.coords)
    if mode == "cartesian":
        return coords
    fractional = structure.cell.to_fractional(coords)
    restored = structure.cell.to_cartesian(fractional).m_as("angstrom")
    if not positions_agree(coords, restored):
        raise ValueError("Direct coordinates lose precision. Use coordinate_mode='cartesian'.")
    return fractional


def _check_order(previous: Sequence[int], current: Sequence[int]) -> None:
    if len(previous) != len(current) or any(a != b for a, b in zip(previous, current, strict=True)):
        raise ValueError(
            "XDATCAR requires the same elements in the same order in every frame. "
            "Use embed_in_one_file=False for independent structures."
        )


def _configuration(image: _Image) -> Iterable[str]:
    coords = _positions(image.structure, image.mode)
    masks = image.structure.selective_dynamics
    marker = image.mode.capitalize()
    if image.index is not None:
        marker += f" configuration= {image.index}"
    yield marker
    for index, row in enumerate(coords):
        line = _triple(row)
        if masks is not None:
            line += " " + " ".join("T" if flag else "F" for flag in masks[index])
        yield line


def _join_images(parts: Iterable[tuple[str, Iterable[str]]]) -> str:
    lines: list[str] = []
    previous_header = None
    for header, body in parts:
        # Compare the actual digits. Even a small cell change starts a new segment.
        if header != previous_header:
            lines.append(header)
            previous_header = header
        lines.extend(body)
    return "\n".join(lines) + "\n"


@dataclass(frozen=True)
class StructureDocument:
    """A validated geometry selection shared by structure and directory writers."""

    images: tuple[_Image, ...]

    @cached_property
    def groups(self) -> tuple[tuple[str, int], ...]:
        # Only a POTCAR plan needs species before the first render.
        return _groups(self.images[0].structure)

    @property
    def species(self) -> tuple[str, ...]:
        return tuple(symbol for symbol, _ in self.groups)

    def render(self) -> str:
        return _join_images(
            (_header(image, self.groups), _configuration(image)) for image in self.images
        )


def prepare_document(
    sources: Iterable[tuple[int, Any]],
    *,
    trajectory: bool,
    cell: CellInput | None,
    coordinate_mode: Literal["direct", "cartesian"] | None,
    title: str | None,
    include_selective_dynamics: bool | None = None,
) -> StructureDocument:
    if (
        trajectory
        and include_selective_dynamics is not None
        and not isinstance(include_selective_dynamics, (bool, np.bool_))
    ):
        raise ValueError("include_selective_dynamics must be a boolean or None")
    images: list[_Image] = []
    atoms = None
    for source_index, source in sources:
        configuration = getattr(source, "configuration_index", None) if trajectory else None
        keep_flags = not trajectory or _use_xdatcar_flags(
            configuration is not None, include_selective_dynamics
        )
        if trajectory:
            record_writer_mode(
                XDATCAR, per_frame=True, fields=("selective_dynamics",) if keep_flags else ()
            )
        structure = periodic_export_structure(
            source,
            XDATCAR if trajectory else POSCAR,
            cell=cell,
            selective_dynamics=getattr(source, "selective_dynamics", None) if keep_flags else None,
        )
        if atoms is not None:
            _check_order(atoms, structure.atoms)
        atoms = structure.atoms
        mode = coordinate_mode
        if mode is None and (not trajectory or configuration is not None):
            mode = getattr(source, "coordinate_mode", None)
        if mode is None:
            mode = "direct"
        if not isinstance(mode, str):
            raise TypeError("VASP coordinate_mode must be a string")
        if mode not in ("direct", "cartesian"):
            raise ValueError("VASP coordinate_mode must be 'direct' or 'cartesian'")
        images.append(
            _Image(
                structure,
                _title(source, title, trajectory),
                mode,
                _configuration_index(source, source_index, configuration) if trajectory else None,
            )
        )
    if not images:
        raise MissingExportData("No frames selected for VASP export", "frames")
    return StructureDocument(tuple(images))


def poscar_document(
    source: object,
    *,
    cell: CellInput | None = None,
    coordinate_mode: Literal["direct", "cartesian"] | None = None,
    title: str | None = None,
) -> tuple[str, tuple[str, ...]]:
    """Render a POSCAR and obtain the species order from that same header."""
    document = prepare_document(
        [(0, source)], trajectory=False, cell=cell, coordinate_mode=coordinate_mode, title=title
    )
    return document.render(), document.species


def prepare_vasp(
    value: object,
    *,
    trajectory: bool,
    frame: FrameSelector = -1,
    embed_in_one_file: bool = True,
    cell: CellInput | None = None,
    coordinate_mode: Literal["direct", "cartesian"] | None = None,
    title: str | None = None,
    include_selective_dynamics: bool | None = None,
) -> WriterPlan[str | list[str]]:
    """Plan one structure, a selected trajectory or independent documents."""

    from molop.io.logic.vasp.structure.models.VASPStructureFile import (
        POSCARFileDisk,
        XDATCARFileDisk,
    )

    container = XDATCARFileDisk if trajectory else POSCARFileDisk
    frames = getattr(value, "frames", None)
    if frames is None:
        frames, indices, embed_in_one_file = (value,), [0], True
    else:
        indices = normalize_frame_selector(frame, len(frames), validate_range=True)
    options = {"include_selective_dynamics": include_selective_dynamics} if trajectory else {}
    return container._plan_export(
        frames,
        indices,
        embed_in_one_file=embed_in_one_file,
        cell=cell,
        coordinate_mode=coordinate_mode,
        title=title,
        **options,
    )


def render_vasp(value: object, **options: Any) -> str | list[str]:
    """Render the selected structure documents immediately."""
    return prepare_vasp(value, **options).render()
