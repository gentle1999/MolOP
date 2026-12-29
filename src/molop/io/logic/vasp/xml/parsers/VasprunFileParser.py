"""Read the VASP simulation-cell species and calculation parameters."""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, Any, ClassVar, cast
from xml.etree.ElementTree import Element

import numpy as np

from molop.io.base_models.FileParser import (
    BaseFileParserDisk,
    BaseFileParserMemory,
    _FileParseState,
    _HasFileParseMethod,
)
from molop.io.base_models.source import LocatedSourceSegment
from molop.io.codec_exceptions import FormatMismatchError, ParseError
from molop.io.codec_types import ReaderDetection
from molop.io.codecs._shared.reader_helpers import register_parser_reader
from molop.io.logic.qm.common import QMFrameRoles
from molop.io.logic.qm.derivatives import finite_number
from molop.io.logic.vasp.common import vasp_options, vasp_setup
from molop.io.logic.vasp.xml.frame_models.VasprunFileFrame import (
    VasprunFileFrameDisk,
    VasprunFileFrameMemory,
)
from molop.io.logic.vasp.xml.frame_parsers.VasprunFileFrameParser import (
    VasprunFileFrameParserDisk,
    VasprunFileFrameParserMemory,
)
from molop.io.logic.vasp.xml.locators import VasprunLayout, check_vasprun, locate_vasprun
from molop.io.logic.vasp.xml.models.VasprunFile import VasprunFileDisk, VasprunFileMemory
from molop.structure.utils import ATOMIC_NUMBERS
from molop.unit import atom_ureg


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


def _declared_count(info: Element, name: str) -> int | None:
    entries = info.findall(name)
    if not entries:
        return None
    token = (entries[0].text or "").strip()
    if len(entries) != 1 or not token.isascii() or not token.isdecimal() or int(token) < 1:
        raise ParseError(f"Invalid or duplicate vasprun.xml {name} count")
    return int(token)


def _atom_rows(info: Element, name: str) -> list[Element]:
    arrays = info.findall(f"array[@name='{name}']")
    if not arrays:
        return []
    # Keep a single table boundary. A descendant query alone would combine
    # separate, truncated tables into a seemingly complete list of atoms.
    if len(arrays) != 1 or len(arrays[0]) != 1 or not len(arrays[0][0]):
        raise ParseError(f"Duplicate or incomplete vasprun.xml {name} table")
    return arrays[0][0].findall("rc")


def _atom_info(root: Element) -> tuple[list[int], list[float] | None, float | None]:
    sections = root.findall("atominfo")
    if len(sections) != 1:
        raise ParseError("Missing or duplicate vasprun.xml atominfo")
    info = sections[0]
    count = _declared_count(info, "atoms")
    ntypes = _declared_count(info, "types")
    atoms = []
    type_ids: list[int | None] = []
    elements: dict[int, int] = {}
    for row in _atom_rows(info, "atoms"):
        symbol = row.findtext("c", "").strip().capitalize()
        if not (number := ATOMIC_NUMBERS.get(symbol)):
            raise ParseError(f"Unknown vasprun.xml element {symbol!r}")
        atoms.append(number)
        token = (row[1].text or "").strip() if len(row) > 1 else ""
        if token:
            if not token.isascii() or not token.isdecimal() or int(token) < 1:
                raise ParseError(f"Invalid vasprun.xml atom type {token!r}")
            index = int(token)
            if (ntypes is not None and index > ntypes) or elements.setdefault(
                index, number
            ) != number:
                raise ParseError("Inconsistent vasprun.xml atom type assignment")
            type_ids.append(index)
        else:
            type_ids.append(None)
    if not atoms or (count is not None and count != len(atoms)):
        raise ParseError("Inconsistent vasprun.xml atom count")
    types = _atom_rows(info, "atomtypes")
    if not types:
        return atoms, None, None
    if ntypes is not None and ntypes != len(types):
        raise ParseError("Inconsistent vasprun.xml type count")
    masses: list[float] = []
    valence: list[float] = []
    offset = 0
    for i, row in enumerate(types, 1):
        cells = [(c.text or "").strip() for c in row]
        if len(cells) < 2 or not cells[0].isdecimal():
            raise ParseError("Malformed vasprun.xml atom type")
        n = int(cells[0])
        number = ATOMIC_NUMBERS.get(cells[1].capitalize())
        if not number or offset + n > len(atoms):
            raise ParseError("Invalid vasprun.xml type count or element")
        if len(cells) > 2 and cells[2]:
            mass = finite_number(cells[2])
            if mass <= 0:
                raise ParseError("Nonpositive vasprun.xml atomic mass")
            masses.extend([mass] * n)
        if len(cells) > 3 and cells[3]:
            valence.append(finite_number(cells[3]) * n)
        if any(
            atoms[j] != number or type_ids[j] not in (None, i) for j in range(offset, offset + n)
        ):
            raise ParseError("Inconsistent vasprun.xml atom type order")
        offset += n
    if offset != len(atoms) or (masses and len(masses) != len(atoms)):
        raise ParseError("Inconsistent vasprun.xml atom type counts")
    return atoms, masses or None, sum(valence) if len(valence) == len(types) else None


class VasprunFileParserMixin:
    format_id: ClassVar[str] = "vasprun"
    _quick_check_file_format = staticmethod(check_vasprun)

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        parser = cast(_HasFileParseMethod, self)
        return (
            locate_vasprun(
                file_content,
                last=parser.only_last_frame,
                structure_only=parser.only_extract_structure,
            ),
        )

    def _parse_located_segment_metadata(
        self, state: _FileParseState[Any], layout: LocatedSourceSegment
    ) -> dict[str, Any]:
        assert isinstance(layout, VasprunLayout)
        root = layout.header
        program = root.findtext("generator/i[@name='program']", "").strip()
        if program and program.lower() != "vasp":
            raise FormatMismatchError(f"Expected VASP XML, found {program}")
        try:
            atoms, masses, valence = _atom_info(root)
            params = vasp_options(
                (
                    entry.attrib["name"],
                    (entry.text or "").strip(),
                    entry.get("unit") or entry.get("units"),
                )
                for section in ("incar", "parameters")
                for entry in root.findall(f"{section}//i")
            )
            fields = vasp_setup(params, valence)
        except ParseError:
            raise
        except ValueError as exc:
            raise ParseError(f"Invalid VASP parameter: {exc}") from exc
        common = {
            "atoms": atoms,
            "masses": np.asarray(masses) * atom_ureg.amu if masses else None,
            "isif": params.get("ISIF"),
            "pstress": params.get("PSTRESS", 0.0),
        }
        return {
            **fields,
            "qm_software_version": root.findtext("generator/i[@name='version']", "").strip(),
            "_frame_records": tuple({"step": step, **common} for step in layout.steps),
        }


class VasprunFileParserMemory(
    VasprunFileParserMixin,
    QMFrameRoles,
    BaseFileParserMemory[VasprunFileMemory, VasprunFileFrameMemory, VasprunFileFrameParserMemory],
):
    _release_frame_text_early: ClassVar[bool] = True
    _chem_file = VasprunFileMemory
    _frame_parser = VasprunFileFrameParserMemory


class VasprunFileParserDisk(
    VasprunFileParserMixin,
    QMFrameRoles,
    BaseFileParserDisk[VasprunFileDisk, VasprunFileFrameDisk, VasprunFileFrameParserDisk],
):
    allowed_formats = (".xml", ".vasprun")
    allowed_filenames = ("vasprun.xml", "vasprun.xml-*")
    _release_frame_text_early: ClassVar[bool] = True
    _chem_file = VasprunFileDisk
    _frame_parser = VasprunFileFrameParserDisk

    @staticmethod
    def allow_fallback(filename: str) -> bool:
        """Arbitrary XML names can also refer to molecular formats such as CML."""
        return filename.endswith(".xml") and filename != "vasprun.xml"


def register(registry: Registry) -> None:
    register_parser_reader(
        registry,
        VasprunFileParserDisk,
        VasprunFileParserMemory,
        detection=ReaderDetection(
            allow_fallback=VasprunFileParserDisk.allow_fallback, exclusive_filename=True
        ),
    )
