from typing import ClassVar

from molop.io.base_models.FileParser import BaseFileParserDisk, BaseFileParserMemory
from molop.io.base_models.source import LocatedSourceSegment, LocatedTextBlock
from molop.io.codec_exceptions import FormatMismatchError
from molop.io.codec_registry import Registry
from molop.io.codecs._shared.reader_helpers import register_parser_reader

from ..frame_models.MyFmtFileFrame import MyFmtFileFrameDisk, MyFmtFileFrameMemory
from ..frame_parsers.MyFmtFileFrameParser import (
    MyFmtFileFrameParserDisk,
    MyFmtFileFrameParserMemory,
)
from ..models.MyFmtFile import MyFmtFileDisk, MyFmtFileMemory


class MyFmtFileParserMixin:
    format_id: ClassVar[str] = "myfmt"

    @classmethod
    def _quick_check_file_format(cls, file_content: str) -> None:
        if file_content != "MYFMT" and not file_content.startswith(("MYFMT\n", "MYFMT\r")):
            raise FormatMismatchError("Expected a MYFMT header")

    def _locate_segments(self, file_content: str) -> tuple[LocatedSourceSegment, ...]:
        starts = []
        offset = 0
        for line in file_content.splitlines(keepends=True):
            if line.rstrip("\r\n") == "MYFMT":
                starts.append(offset)
            offset += len(line)
        if not starts:
            raise FormatMismatchError("No MYFMT records found")
        frames = tuple(
            LocatedTextBlock(start, end)
            for start, end in zip(starts, [*starts[1:], offset], strict=True)
        )
        return (LocatedSourceSegment(segment=LocatedTextBlock(0, offset), frames=frames),)


class MyFmtFileParserDisk(
    MyFmtFileParserMixin,
    BaseFileParserDisk[MyFmtFileDisk, MyFmtFileFrameDisk, MyFmtFileFrameParserDisk],
):
    allowed_formats = ("myfmt",)
    _frame_parser = MyFmtFileFrameParserDisk
    _chem_file = MyFmtFileDisk


class MyFmtFileParserMemory(
    MyFmtFileParserMixin,
    BaseFileParserMemory[MyFmtFileMemory, MyFmtFileFrameMemory, MyFmtFileFrameParserMemory],
):
    _frame_parser = MyFmtFileFrameParserMemory
    _chem_file = MyFmtFileMemory


def register(registry: Registry) -> None:
    register_parser_reader(registry, MyFmtFileParserDisk, MyFmtFileParserMemory, priority=100)
