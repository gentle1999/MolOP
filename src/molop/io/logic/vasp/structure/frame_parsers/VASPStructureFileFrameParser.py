"""Project VASP ionic configurations to Cartesian angstrom coordinates."""

from __future__ import annotations

from collections.abc import Mapping
from enum import Enum, auto
from typing import Any, cast

import numpy as np

from molop.io.base_models.FrameParser import BaseFrameParser, FrameParseContext, _HasParseMethod
from molop.io.base_models.ParseContainers import ModelParseResult, TextParseContext
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import FormatMismatchError, ParseError
from molop.io.logic.qm.numeric import NUMBER
from molop.io.logic.vasp.structure._header import (
    CONFIGURATION,
    StructureHeader,
    element,
    fields,
    numbers,
    read_header,
    without_comment,
)
from molop.io.logic.vasp.structure.frame_models.VASPStructureFileFrame import (
    POSCARFileFrameDisk,
    POSCARFileFrameMemory,
    VASPStructureFileFrameDisk,
    VASPStructureFileFrameMemory,
    XDATCARFileFrameDisk,
    XDATCARFileFrameMemory,
)
from molop.unit import atom_ureg


# Fixed-width XDATCAR columns sometimes touch when an ion crosses many
# cells. A leading sign is an unambiguous boundary even without a space.
_POSITION = MolOPPattern(
    content_pattern=rf"^\s*(?P<x>{NUMBER})(?:\s+|(?=[+-]))(?P<y>{NUMBER})"
    rf"(?:\s+|(?=[+-]))(?P<z>{NUMBER})(?!\S)"
)


class StructureParsePhase(Enum):
    MODE = auto()
    POSITIONS = auto()
    CARTESIAN = auto()
    DONE = auto()


def _read_positions(
    rows: list[str], header: StructureHeader, result: ModelParseResult
) -> np.ndarray:
    positions = []
    atoms: list[int] = []
    flags = []
    for index, count in enumerate(header.counts):
        species = header.species[index] if header.species is not None else None
        for _ in range(count):
            row = without_comment(rows[len(atoms)])
            match = _POSITION.match(row)
            if match is None:
                raise FormatMismatchError(f"Invalid VASP position for atom {len(atoms) + 1}")
            positions.append(numbers([match.group(axis) for axis in "xyz"], "position"))
            extra = row[match.end() :].split()
            if header.selective:
                mask = [token.upper() for token in extra[:3]]
                if len(mask) != 3 or any(flag not in {"T", "F"} for flag in mask):
                    raise FormatMismatchError("Selective dynamics requires three T/F flags per ion")
                flags.append(tuple(flag == "T" for flag in mask))
                extra = extra[3:]
            if header.species is None:
                if not extra:
                    raise ParseError(
                        "Missing VASP species. Supply element names before the counts."
                    )
                label = element(extra[0])
                if species is not None and label != species:
                    raise ParseError("Inconsistent VASP element labels within one species")
                species = label
            assert species is not None
            atoms.append(species)
    result.set("atoms", atoms)
    if flags:
        result.set("selective_dynamics", flags)
    return np.asarray(positions)


def _check_restart_sections(tail: list[str], count: int) -> None:
    """Keep CONTCAR velocities out of the geometry and reject extra positions."""
    if not any(row.strip() for row in tail):
        return
    if tail[0].strip().lower().startswith("l"):
        if len(tail) < 8 or not tail[1].strip().isdecimal():
            raise FormatMismatchError("Incomplete VASP lattice velocities")
        for row in tail[2:8]:
            if len(numbers(fields(row), "lattice velocity")) != 3:
                raise FormatMismatchError("Expected a VASP lattice velocity or lattice vector")
        tail = tail[8:]
        if not any(row.strip() for row in tail):
            return
    # A blank line denotes Cartesian velocity input in a CONTCAR. Velocity
    # units depend on the chosen mode and are outside this geometry reader.
    mode = tail[0].strip().lower()
    if mode and mode[0] not in "dck":
        raise FormatMismatchError("Unexpected data after the declared VASP positions")
    if len(tail) < count + 1:
        raise FormatMismatchError("Incomplete VASP ion velocities")
    for row in tail[1 : count + 1]:
        if len(numbers(fields(row), "ion velocity")) != 3:
            raise FormatMismatchError("Expected three VASP ion velocity components")
    # MD predictor-corrector data, when present, follows a blank line.
    if len(tail) > count + 1 and tail[count + 1].strip():
        raise FormatMismatchError("Unexpected data after VASP ion velocities")


class VASPStructureFileFrameParserMixin:
    def _parse_block_to_result(self, block: str, context: FrameParseContext) -> ModelParseResult:
        header = (context.source_records or {}).get("header")
        if header is None:
            header = read_header(TextParseContext(block))
        trajectory = CONFIGURATION.match(header.mode) is not None
        lines = block.splitlines()
        count = sum(header.counts)
        # The header belongs to the first configuration of each segment.
        mode_line = 0 if trajectory and len(lines) == count + 1 else header.mode_line
        start = mode_line + 1
        if len(lines) < start + count:
            raise FormatMismatchError("Incomplete VASP positions for the declared atom count")

        result = ModelParseResult()
        mode = lines[mode_line].strip()
        cartesian = mode.lower().startswith(("c", "k"))
        positions: np.ndarray | None = None
        phase = StructureParsePhase.MODE
        while phase is not StructureParsePhase.DONE:
            if phase is StructureParsePhase.MODE:
                if trajectory:
                    marker = CONFIGURATION.match(mode)
                    if marker is None:
                        raise FormatMismatchError("Missing XDATCAR configuration number")
                    result.set("configuration_index", int(marker.group("index")))
                result.set("coordinate_mode", "cartesian" if cartesian else "direct")
                phase = StructureParsePhase.POSITIONS
            elif phase is StructureParsePhase.POSITIONS:
                positions = _read_positions(lines[start : start + count], header, result)
                if not trajectory:
                    _check_restart_sections(lines[start + count :], count)
                phase = StructureParsePhase.CARTESIAN
            elif phase is StructureParsePhase.CARTESIAN:
                assert positions is not None
                try:
                    if cartesian:
                        with np.errstate(invalid="raise", over="raise"):
                            coords = header.scale.apply(positions) * atom_ureg.angstrom
                    else:
                        coords = header.cell.to_cartesian(positions)
                except (FloatingPointError, ValueError) as exc:
                    raise FormatMismatchError(
                        "Non-finite Cartesian coordinates in VASP structure"
                    ) from exc
                result.update({"coords": coords, "periodic_cell": header.cell})
                if cast(_HasParseMethod, self).capture_source_evidence:
                    result.set("coordinate_source", "observed")
                    result.set("coordinate_provenance", f"VASP positions in {mode} mode")
                phase = StructureParsePhase.DONE
            else:
                raise AssertionError(f"Unexpected VASP structure phase: {phase!r}")
        return result

    def _parse_frame(self, block: str, *, context: FrameParseContext) -> Mapping[str, Any]:
        return self._parse_block_to_result(block, context).model_data()


class VASPStructureFileFrameParserMemory(
    VASPStructureFileFrameParserMixin, BaseFrameParser[VASPStructureFileFrameMemory]
):
    _file_frame_class_ = VASPStructureFileFrameMemory


class VASPStructureFileFrameParserDisk(
    VASPStructureFileFrameParserMixin, BaseFrameParser[VASPStructureFileFrameDisk]
):
    _file_frame_class_ = VASPStructureFileFrameDisk


class POSCARFileFrameParserMemory(VASPStructureFileFrameParserMemory):
    _file_frame_class_ = POSCARFileFrameMemory


class POSCARFileFrameParserDisk(VASPStructureFileFrameParserDisk):
    _file_frame_class_ = POSCARFileFrameDisk


class XDATCARFileFrameParserMemory(VASPStructureFileFrameParserMemory):
    _file_frame_class_ = XDATCARFileFrameMemory


class XDATCARFileFrameParserDisk(VASPStructureFileFrameParserDisk):
    _file_frame_class_ = XDATCARFileFrameDisk
