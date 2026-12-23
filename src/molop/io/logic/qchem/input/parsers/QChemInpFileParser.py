"""Locate Q-Chem input jobs before decoding the selected frames."""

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
from molop.io.logic.qchem.input.frame_models.QChemInpFileFrame import (
    QChemInpFileFrameDisk,
    QChemInpFileFrameMemory,
)
from molop.io.logic.qchem.input.frame_parsers.QChemInpFileFrameParser import (
    QChemInpFileFrameParserDisk,
    QChemInpFileFrameParserMemory,
)
from molop.io.logic.qchem.input.locators import QChemInputJob, check_input, locate_jobs
from molop.io.logic.qchem.input.models.QChemInpFile import QChemInpFileDisk, QChemInpFileMemory


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class QChemInpFileParserMixin:
    format_id: ClassVar[str] = "qcheminp"
    _quick_check_file_format = staticmethod(check_input)

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        return locate_jobs(file_content)

    def _parse_located_segment_metadata(
        self, state: _FileParseState[Any], layout: LocatedSourceSegment
    ) -> dict[str, Any]:
        assert isinstance(layout, QChemInputJob)
        blocks = {
            key: state.source.text[start:stop].strip().replace("\r\n", "\n").replace("\r", "\n")
            for key, (start, stop) in layout.sections.items()
        }
        records = {"blocks": blocks, "inherited": layout.inherited}
        return {"qm_software": "Q-Chem", "qm_software_version": "Any", "_source_records": records}


class QChemInpFileParserMemory(
    QChemInpFileParserMixin,
    BaseFileParserMemory[
        QChemInpFileMemory, QChemInpFileFrameMemory, QChemInpFileFrameParserMemory
    ],
):
    _chem_file = QChemInpFileMemory
    _frame_parser = QChemInpFileFrameParserMemory


class QChemInpFileParserDisk(
    QChemInpFileParserMixin,
    BaseFileParserDisk[QChemInpFileDisk, QChemInpFileFrameDisk, QChemInpFileFrameParserDisk],
):
    _chem_file = QChemInpFileDisk
    _frame_parser = QChemInpFileFrameParserDisk
    allowed_formats = (".in", ".inp", ".qcin", ".qin", ".qchem", ".qcheminp")


def register(registry: Registry) -> None:
    register_parser_reader(registry, QChemInpFileParserDisk, QChemInpFileParserMemory, priority=135)
