"""Locate and parse XYZ records from disk or memory."""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, ClassVar

from molop.io.base_models.FileParser import BaseFileParserDisk, BaseFileParserMemory
from molop.io.base_models.source import LocatedSourceSegment, LocatedTextBlock
from molop.io.codecs._shared.reader_helpers import register_parser_reader
from molop.io.logic.coords.frame_models.XYZFileFrame import XYZFileFrameDisk, XYZFileFrameMemory
from molop.io.logic.coords.frame_parsers.XYZFileFrameParser import (
    XYZFileFrameParserDisk,
    XYZFileFrameParserMemory,
)
from molop.io.logic.coords.models.XYZFile import XYZFileDisk, XYZFileMemory
from molop.io.logic.coords.parsers._coords_file_extractors import locate_xyz_frames


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class XYZFileParserMixin:
    format_id: ClassVar[str] = "xyz"

    @classmethod
    def _quick_check_file_format(cls, file_content: str) -> None:
        _ = file_content

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        frames = locate_xyz_frames(file_content)
        return (
            LocatedSourceSegment(
                segment=LocatedTextBlock(0, len(file_content)),
                frames=frames,
            ),
        )


class XYZFileParserMemory(
    XYZFileParserMixin,
    BaseFileParserMemory[XYZFileMemory, XYZFileFrameMemory, XYZFileFrameParserMemory],
):
    _frame_parser = XYZFileFrameParserMemory
    _release_frame_text_early: ClassVar[bool] = True
    _chem_file = XYZFileMemory


class XYZFileParserDisk(
    XYZFileParserMixin,
    BaseFileParserDisk[XYZFileDisk, XYZFileFrameDisk, XYZFileFrameParserDisk],
):
    allowed_formats = ("xyz",)
    _frame_parser = XYZFileFrameParserDisk
    _release_frame_text_early: ClassVar[bool] = True
    _chem_file = XYZFileDisk


def register(registry: Registry) -> None:
    register_parser_reader(registry, XYZFileParserDisk, XYZFileParserMemory, priority=100)
