"""Load CP2K decks containing explicitly declared atomic coordinates."""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, Any, ClassVar

from molop.io.base_models.FileParser import (
    BaseFileParserDisk,
    BaseFileParserMemory,
    _FileParseState,
)
from molop.io.base_models.source import LocatedSourceSegment
from molop.io.codecs._shared.reader_helpers import register_parser_reader
from molop.io.logic.cp2k.input.frame_models.CP2KInpFileFrame import (
    CP2KInpFileFrameDisk,
    CP2KInpFileFrameMemory,
)
from molop.io.logic.cp2k.input.frame_parsers.CP2KInpFileFrameParser import (
    CP2KInpFileFrameParserDisk,
    CP2KInpFileFrameParserMemory,
)
from molop.io.logic.cp2k.input.locators import CP2KInputJob, check_input, locate_jobs
from molop.io.logic.cp2k.input.models.CP2KInpFile import CP2KInpFileDisk, CP2KInpFileMemory


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class CP2KInpFileParserMixin:
    format_id: ClassVar[str] = "cp2kinp"
    _quick_check_file_format = staticmethod(check_input)

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        return locate_jobs(file_content)

    def _parse_located_segment_metadata(
        self, state: _FileParseState[Any], layout: LocatedSourceSegment
    ) -> dict[str, Any]:
        assert isinstance(layout, CP2KInputJob)
        return {
            **layout.metadata(state.options.only_extract_structure),
            "_source_records": {"job": layout},
        }


class CP2KInpFileParserMemory(
    CP2KInpFileParserMixin,
    BaseFileParserMemory[CP2KInpFileMemory, CP2KInpFileFrameMemory, CP2KInpFileFrameParserMemory],
):
    _chem_file = CP2KInpFileMemory
    _frame_parser = CP2KInpFileFrameParserMemory


class CP2KInpFileParserDisk(
    CP2KInpFileParserMixin,
    BaseFileParserDisk[CP2KInpFileDisk, CP2KInpFileFrameDisk, CP2KInpFileFrameParserDisk],
):
    _chem_file = CP2KInpFileDisk
    _frame_parser = CP2KInpFileFrameParserDisk
    allowed_formats = (".inp", ".in", ".cp2k", ".cp2kinp", ".restart")


def register(registry: Registry) -> None:
    register_parser_reader(registry, CP2KInpFileParserDisk, CP2KInpFileParserMemory, priority=135)
