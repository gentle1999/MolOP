"""Locate SMILES records in text from disk or memory."""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, ClassVar

from molop.io.base_models.FileParser import BaseFileParserDisk, BaseFileParserMemory
from molop.io.base_models.source import LocatedSourceSegment, LocatedTextBlock
from molop.io.codec_types import ReaderDetection
from molop.io.codecs._shared.reader_helpers import register_parser_reader
from molop.io.logic.coords.frame_models.SMIFileFrame import SMIFileFrameDisk, SMIFileFrameMemory
from molop.io.logic.coords.frame_parsers.SMIFileFrameParser import (
    SMIFileFrameParserDisk,
    SMIFileFrameParserMemory,
)
from molop.io.logic.coords.models.SMIFile import SMIFileDisk, SMIFileMemory
from molop.io.logic.coords.parsers._coords_file_extractors import (
    locate_smi_frames,
)


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class SMIFileParserMixin:
    format_id: ClassVar[str] = "smi"

    @classmethod
    def _quick_check_file_format(cls, file_content: str) -> None:
        _ = file_content

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        frames = locate_smi_frames(file_content)
        return (
            LocatedSourceSegment(
                segment=LocatedTextBlock(0, len(file_content)),
                frames=frames,
            ),
        )


class SMIFileParserMemory(
    SMIFileParserMixin,
    BaseFileParserMemory[SMIFileMemory, SMIFileFrameMemory, SMIFileFrameParserMemory],
):
    _frame_parser = SMIFileFrameParserMemory
    _chem_file = SMIFileMemory


class SMIFileParserDisk(
    SMIFileParserMixin,
    BaseFileParserDisk[SMIFileDisk, SMIFileFrameDisk, SMIFileFrameParserDisk],
):
    allowed_formats = ("smi", "txt")
    _frame_parser = SMIFileFrameParserDisk
    _chem_file = SMIFileDisk


def register(registry: Registry) -> None:
    # Single-token names in other documents can also be valid SMILES.
    register_parser_reader(
        registry,
        SMIFileParserDisk,
        SMIFileParserMemory,
        priority=50,
        detection=ReaderDetection(fallback_only=True),
    )
