from collections.abc import Mapping
from enum import Enum, auto
from math import isfinite
from typing import Any

from molop.io.base_models.FrameParser import BaseFrameParser, FrameParseContext
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.codec_exceptions import ParseError
from molop.io.codecs._shared.frame_data import cartesian_positions
from molop.structure.utils import atomic_number

from ..frame_models.MyFmtFileFrame import MyFmtFileFrameDisk, MyFmtFileFrameMemory


class MyFmtParsePhase(Enum):
    HEADER = auto()
    ATOMS = auto()
    DONE = auto()


def _atom_row(row: str, index: int) -> tuple[int, list[float]]:
    try:
        number, x, y, z = row.split()
        xyz = [float(x), float(y), float(z)]
        if not all(map(isfinite, xyz)):
            raise ValueError("Expected finite coordinates")
        return atomic_number(int(number)), xyz
    except ValueError as exc:
        raise ParseError(f"Invalid MYFMT atom on frame line {index}") from exc


class MyFmtFileFrameParserMixin:
    def _parse_block_to_result(self, block: str) -> ModelParseResult:
        lines = iter(block.splitlines())
        atoms, positions = [], []
        phase = MyFmtParsePhase.HEADER
        while phase is not MyFmtParsePhase.DONE:
            if phase is MyFmtParsePhase.HEADER:
                if next(lines, None) != "MYFMT":
                    raise ParseError("Expected MYFMT on frame line 1")
                phase = MyFmtParsePhase.ATOMS
            elif phase is MyFmtParsePhase.ATOMS:
                for index, row in enumerate(lines, start=2):
                    number, xyz = _atom_row(row, index)
                    atoms.append(number)
                    positions.append(xyz)
                if not atoms:
                    raise ParseError("Expected at least one atom after MYFMT")
                phase = MyFmtParsePhase.DONE
            else:
                raise AssertionError(f"Unexpected MYFMT phase: {phase}")
        return ModelParseResult({"atoms": atoms, "coords": cartesian_positions(positions)})

    def _parse_frame(self, block: str, *, context: FrameParseContext) -> Mapping[str, Any]:
        return self._parse_block_to_result(block).model_data()


class MyFmtFileFrameParserDisk(MyFmtFileFrameParserMixin, BaseFrameParser[MyFmtFileFrameDisk]):
    _file_frame_class_ = MyFmtFileFrameDisk


class MyFmtFileFrameParserMemory(MyFmtFileFrameParserMixin, BaseFrameParser[MyFmtFileFrameMemory]):
    _file_frame_class_ = MyFmtFileFrameMemory
