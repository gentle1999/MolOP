"""Locate and parse GJF records from disk or memory."""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, Any, ClassVar

from molop.io.base_models.FileParser import BaseFileParserDisk, BaseFileParserMemory
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.base_models.source import LocatedSourceSegment
from molop.io.codecs._shared.reader_helpers import register_parser_reader
from molop.io.logic.gaussian.input.frame_models.GJFFileFrame import (
    GJFFileFrameDisk,
    GJFFileFrameMemory,
)
from molop.io.logic.gaussian.input.frame_parsers.GJFFileFrameParser import (
    GJFFileFrameParserDisk,
    GJFFileFrameParserMemory,
)
from molop.io.logic.gaussian.input.models.GJFFile import GJFFileDisk, GJFFileMemory
from molop.io.logic.gaussian.input.parsers._gjf_file_extractors import (
    ensure_gjf_content,
    locate_gjf_link1_frames,
)


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class GJFFileParserMixin:
    format_id: ClassVar[str] = "gjf"

    @classmethod
    def _quick_check_file_format(cls, file_content: str) -> None:
        ensure_gjf_content(file_content)

    def _parse_artifact_metadata(self, file_content: str) -> dict[str, Any]:
        _ = file_content
        return ModelParseResult(
            {
                "qm_software": "Gaussian",
                "qm_software_version": "Any",
            }
        ).model_data()

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        frames = locate_gjf_link1_frames(file_content)
        return tuple(LocatedSourceSegment(segment=frame, frames=(frame,)) for frame in frames)


class GJFFileParserMemory(
    GJFFileParserMixin,
    BaseFileParserMemory[GJFFileMemory, GJFFileFrameMemory, GJFFileFrameParserMemory],
):
    _frame_parser = GJFFileFrameParserMemory
    _chem_file = GJFFileMemory


class GJFFileParserDisk(
    GJFFileParserMixin,
    BaseFileParserDisk[GJFFileDisk, GJFFileFrameDisk, GJFFileFrameParserDisk],
):
    allowed_formats = ("gjf", "gif", "com", ".gau", ".gjc")
    _frame_parser = GJFFileFrameParserDisk
    _chem_file = GJFFileDisk


def register(registry: Registry) -> None:
    register_parser_reader(registry, GJFFileParserDisk, GJFFileParserMemory, priority=100)
