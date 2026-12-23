"""Locate Psi4 input jobs before decoding the selected frames."""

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
from molop.io.logic.psi4.input.frame_models.Psi4InpFileFrame import (
    Psi4InpFileFrameDisk,
    Psi4InpFileFrameMemory,
)
from molop.io.logic.psi4.input.frame_parsers.Psi4InpFileFrameParser import (
    Psi4InpFileFrameParserDisk,
    Psi4InpFileFrameParserMemory,
)
from molop.io.logic.psi4.input.locators import Psi4InputJob, check_input, locate_jobs
from molop.io.logic.psi4.input.models.Psi4InpFile import Psi4InpFileDisk, Psi4InpFileMemory


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class Psi4InpFileParserMixin:
    format_id: ClassVar[str] = "psi4inp"
    _quick_check_file_format = staticmethod(check_input)

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        return locate_jobs(file_content)

    def _parse_located_segment_metadata(
        self, state: _FileParseState[Any], layout: LocatedSourceSegment
    ) -> dict[str, Any]:
        assert isinstance(layout, Psi4InputJob)
        records = {
            "request": layout.request,
            "inherited": layout.request.molecule.start < layout.segment.start_char,
        }
        return {"qm_software": "Psi4", "qm_software_version": "Any", "_source_records": records}


class Psi4InpFileParserMemory(
    Psi4InpFileParserMixin,
    BaseFileParserMemory[Psi4InpFileMemory, Psi4InpFileFrameMemory, Psi4InpFileFrameParserMemory],
):
    _chem_file = Psi4InpFileMemory
    _frame_parser = Psi4InpFileFrameParserMemory


class Psi4InpFileParserDisk(
    Psi4InpFileParserMixin,
    BaseFileParserDisk[Psi4InpFileDisk, Psi4InpFileFrameDisk, Psi4InpFileFrameParserDisk],
):
    _chem_file = Psi4InpFileDisk
    _frame_parser = Psi4InpFileFrameParserDisk
    allowed_formats = (".dat", ".in", ".inp", ".psi4", ".psithon", ".psi4inp")


def register(registry: Registry) -> None:
    register_parser_reader(registry, Psi4InpFileParserDisk, Psi4InpFileParserMemory, priority=135)
