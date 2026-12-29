"""VASP OUTCAR reader for standalone jobs and concatenated runs."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from copy import deepcopy
from enum import Enum, auto
from typing import TYPE_CHECKING, Any, ClassVar, cast

from molop.io.base_models.FileParser import (
    BaseFileParserDisk,
    BaseFileParserMemory,
    _FileParseState,
    _HasFileParseMethod,
)
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.base_models.source import LocatedSourceSegment
from molop.io.codecs._shared.reader_helpers import register_parser_reader
from molop.io.logic.qm.common import QMFrameRoles
from molop.io.logic.vasp.output._shared import job_status, timings
from molop.io.logic.vasp.output.frame_models.VASPOutputFileFrame import (
    VASPOutputFileFrameDisk,
    VASPOutputFileFrameMemory,
)
from molop.io.logic.vasp.output.frame_parsers._geometry import lattice
from molop.io.logic.vasp.output.frame_parsers.VASPOutputFileFrameParser import (
    VASPOutputFileFrameParserDisk,
    VASPOutputFileFrameParserMemory,
)
from molop.io.logic.vasp.output.locators import OutcarSegment, check_outcar, locate_outcar
from molop.io.logic.vasp.output.models.VASPOutputFile import (
    VASPOutputFileDisk,
    VASPOutputFileMemory,
)
from molop.io.logic.vasp.output.parsers._metadata import calculation, composition


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class VASPOutputMetadataParsePhase(Enum):
    COMPOSITION = auto()
    MODEL = auto()
    STATUS = auto()
    DONE = auto()


class VASPOutputFileParserMixin:
    format_id: ClassVar[str] = "vaspout"
    _assess_segment_calculation_status = True
    _quick_check_file_format = staticmethod(check_outcar)

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        return locate_outcar(file_content)

    def _parse_segment_metadata_result(
        self, state: _FileParseState[Any], layout: OutcarSegment
    ) -> ModelParseResult:
        parser = cast(_HasFileParseMethod, self)
        header = state.normalized_block(layout.header)
        result = ModelParseResult()
        phase = VASPOutputMetadataParsePhase.COMPOSITION
        while phase is not VASPOutputMetadataParsePhase.DONE:
            if phase is VASPOutputMetadataParsePhase.COMPOSITION:
                records = (
                    composition(header, layout.segment.end_char - layout.segment.start_char)
                    if layout.frames
                    else {}
                )
                if parser.only_last_frame and layout.inherited_cell:
                    block = state.normalized_block(layout.inherited_cell)
                    records["inherited_cell"] = lattice(block, len(block))
                result.set("_source_records", records)
                phase = VASPOutputMetadataParsePhase.MODEL
            elif phase is VASPOutputMetadataParsePhase.MODEL:
                result.update(calculation(header, result.fields["_source_records"]))
                phase = (
                    VASPOutputMetadataParsePhase.DONE
                    if parser.only_extract_structure
                    else VASPOutputMetadataParsePhase.STATUS
                )
            elif phase is VASPOutputMetadataParsePhase.STATUS:
                last = state.normalized_block(layout.frames[-1]) if layout.frames else header
                result.set("status", job_status(last))
                result.update(timings(last))
                phase = VASPOutputMetadataParsePhase.DONE
            else:
                raise AssertionError(f"Unexpected VASP OUTCAR metadata phase {phase!r}")
        return result

    def _parse_located_segment_metadata(
        self, state: _FileParseState[Any], layout: LocatedSourceSegment
    ) -> dict[str, Any]:
        assert isinstance(layout, OutcarSegment)
        return self._parse_segment_metadata_result(state, layout).model_data()

    def _prepare_file_metadata(
        self, artifact_metadata: Mapping[str, Any], segment_metadata: Sequence[Mapping[str, Any]]
    ) -> dict[str, Any]:
        fields = {**artifact_metadata, **segment_metadata[-1]}
        fields.pop("_source_records", None)
        return fields

    def _postprocess_parsed_frame(
        self,
        frame: Any,
        chem_file: Any,
        *,
        segment_index: int | None,
        segment_frame_index: int,
        segment_frame_count: int,
    ) -> None:
        # A fixed-cell job need not repeat its lattice. Never borrow the
        # last cell from another calculation or alias a mutable array.
        if frame.cell is None and segment_frame_index and chem_file.frames:
            previous = chem_file.frames[-1]
            if previous.cell is not None:
                frame.cell = previous.cell.copy()

    def _update_file_metadata_from_frames(self, chem_file: Any, metadata: dict[str, Any]) -> None:
        if chem_file.frames and chem_file._segment_frame_counts[-1]:
            final = chem_file.frames[-1]
            chem_file.geometry_optimization_status = deepcopy(final.geometry_optimization_status)


class VASPOutputFileParserMemory(
    VASPOutputFileParserMixin,
    QMFrameRoles,
    BaseFileParserMemory[
        VASPOutputFileMemory, VASPOutputFileFrameMemory, VASPOutputFileFrameParserMemory
    ],
):
    _release_frame_text_early: ClassVar[bool] = True
    _chem_file = VASPOutputFileMemory
    _frame_parser = VASPOutputFileFrameParserMemory


class VASPOutputFileParserDisk(
    VASPOutputFileParserMixin,
    QMFrameRoles,
    BaseFileParserDisk[VASPOutputFileDisk, VASPOutputFileFrameDisk, VASPOutputFileFrameParserDisk],
):
    _release_frame_text_early: ClassVar[bool] = True
    _chem_file = VASPOutputFileDisk
    _frame_parser = VASPOutputFileFrameParserDisk
    allowed_formats = (".outcar", ".vaspout", ".out", ".log")
    allowed_filenames = ("outcar", "outcar.*", "outcar-*")


def register(registry: Registry) -> None:
    register_parser_reader(registry, VASPOutputFileParserDisk, VASPOutputFileParserMemory)
