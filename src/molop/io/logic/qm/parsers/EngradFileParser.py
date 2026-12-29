"""Shared reader for ORCA and xTB engrad files."""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, Any, ClassVar

from molop.io.base_models.DataClasses import QMTaskRequest
from molop.io.base_models.FileParser import BaseFileParserDisk, BaseFileParserMemory
from molop.io.base_models.source import LocatedSourceSegment, LocatedTextBlock
from molop.io.codec_exceptions import FormatMismatchError
from molop.io.codecs._shared.reader_helpers import register_parser_reader
from molop.io.logic.qm.frame_models.EngradFileFrame import (
    EngradFileFrameDisk,
    EngradFileFrameMemory,
)
from molop.io.logic.qm.frame_parsers._engrad import is_engrad
from molop.io.logic.qm.frame_parsers.EngradFileFrameParser import (
    EngradFileFrameParserDisk,
    EngradFileFrameParserMemory,
)
from molop.io.logic.qm.models.EngradFile import EngradFileDisk, EngradFileMemory


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class EngradFileParserMixin:
    format_id: ClassVar[str] = "engrad"

    @classmethod
    def _quick_check_file_format(cls, file_content: str) -> None:
        if not is_engrad(file_content):
            raise FormatMismatchError("Expected an engrad energy and gradient file")

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        block = LocatedTextBlock(0, len(file_content))
        return (LocatedSourceSegment(segment=block, frames=(block,)),)

    def _parse_artifact_metadata(self, file_content: str) -> dict[str, Any]:
        return {"task_requests": [QMTaskRequest(task_type="gradient", derivative_order=1)]}


class EngradFileParserMemory(
    EngradFileParserMixin,
    BaseFileParserMemory[EngradFileMemory, EngradFileFrameMemory, EngradFileFrameParserMemory],
):
    _chem_file = EngradFileMemory
    _frame_parser = EngradFileFrameParserMemory


class EngradFileParserDisk(
    EngradFileParserMixin,
    BaseFileParserDisk[EngradFileDisk, EngradFileFrameDisk, EngradFileFrameParserDisk],
):
    allowed_formats = (".engrad",)
    allowed_filenames = ("engrad",)
    _chem_file = EngradFileDisk
    _frame_parser = EngradFileFrameParserDisk


def register(registry: Registry) -> None:
    register_parser_reader(registry, EngradFileParserDisk, EngradFileParserMemory)
