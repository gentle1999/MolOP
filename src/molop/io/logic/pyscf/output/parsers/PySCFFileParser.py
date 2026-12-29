"""PySCF output from Mole builds, SCF kernels and geometry scanners."""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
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
from molop.io.codec_types import ReaderDetection
from molop.io.codecs._shared.reader_helpers import register_parser_reader
from molop.io.logic.pyscf.output._shared import job_status
from molop.io.logic.pyscf.output.frame_models.PySCFFileFrame import (
    PySCFFileFrameDisk,
    PySCFFileFrameMemory,
)
from molop.io.logic.pyscf.output.frame_parsers.PySCFFileFrameParser import (
    PySCFFileFrameParserDisk,
    PySCFFileFrameParserMemory,
)
from molop.io.logic.pyscf.output.locators import (
    PySCFSegment,
    check_pyscf_output,
    locate_pyscf_jobs,
    output_start,
)
from molop.io.logic.pyscf.output.models.PySCFFile import PySCFFileDisk, PySCFFileMemory
from molop.io.logic.pyscf.output.parsers._metadata import PySCFMetadata
from molop.io.logic.qm.common import QMFrameRoles


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class PySCFMetadataParsePhase(Enum):
    MOLE = auto()
    MODEL = auto()
    REQUESTS = auto()
    STATUS = auto()
    DONE = auto()


class PySCFFileParserMixin:
    format_id: ClassVar[str] = "pyscfout"
    _assess_segment_calculation_status = True
    _geometry_optional = True
    _quick_check_file_format = staticmethod(check_pyscf_output)

    @staticmethod
    def defer_result(frames: Iterable[Any]) -> bool:
        """A bare SCF energy line can also be a title in a complete structure file."""
        return not any(frame.atoms for frame in frames)

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        return locate_pyscf_jobs(file_content)

    @staticmethod
    def _run_mole_metadata_phase(
        state: PySCFMetadata, result: ModelParseResult
    ) -> PySCFMetadataParsePhase:
        result.update(state.molecule())
        return PySCFMetadataParsePhase.MODEL

    def _run_requests_metadata_phase(
        self, state: PySCFMetadata, result: ModelParseResult
    ) -> PySCFMetadataParsePhase:
        result.update(state.requests(result.fields["model_chemistry"]))
        return (
            PySCFMetadataParsePhase.DONE
            if cast(_HasFileParseMethod, self).only_extract_structure
            else PySCFMetadataParsePhase.STATUS
        )

    def _parse_segment_metadata_result(self, state: PySCFMetadata) -> ModelParseResult:
        result = ModelParseResult()
        phase = PySCFMetadataParsePhase.MOLE
        while phase is not PySCFMetadataParsePhase.DONE:
            if phase is PySCFMetadataParsePhase.MOLE:
                phase = self._run_mole_metadata_phase(state, result)
            elif phase is PySCFMetadataParsePhase.MODEL:
                result.update(state.model(result.fields["_source_records"]))
                phase = PySCFMetadataParsePhase.REQUESTS
            elif phase is PySCFMetadataParsePhase.REQUESTS:
                phase = self._run_requests_metadata_phase(state, result)
            elif phase is PySCFMetadataParsePhase.STATUS:
                result.set("status", job_status(state.last))
                phase = PySCFMetadataParsePhase.DONE
            else:
                raise AssertionError(f"Unexpected PySCF metadata phase {phase!r}")
        return result

    def _parse_located_segment_metadata(
        self, state: _FileParseState[Any], layout: LocatedSourceSegment
    ) -> dict[str, Any]:
        assert isinstance(layout, PySCFSegment)
        # Later kernels can reuse the same Mole without printing its header again.
        # Only the selected stage needs to read the corresponding source ranges.
        header = state.normalized_block(layout.header) if layout.header else ""
        first = state.normalized_block(layout.frames[0] if layout.frames else layout.segment)
        first = first[output_start(first, 0, len(first)) :]
        last = state.normalized_block(layout.frames[-1]) if len(layout.frames) > 1 else first
        geometry = (
            state.normalized_block(layout.geometry)
            if layout.geometry and not layout.optimization
            else ""
        )
        inherited = bool(layout.geometry and layout.geometry.start_char < layout.segment.start_char)
        return self._parse_segment_metadata_result(
            PySCFMetadata(header, first, last, geometry, layout.optimization, inherited)
        ).model_data()

    def _prepare_file_metadata(
        self, artifact_metadata: Mapping[str, Any], segment_metadata: Sequence[Mapping[str, Any]]
    ) -> dict[str, Any]:
        fields = {**artifact_metadata, **segment_metadata[-1]}
        fields.pop("_source_records", None)
        return fields

    def _update_file_metadata_from_frames(self, chem_file: Any, metadata: dict[str, Any]) -> None:
        if chem_file.frames and chem_file._segment_frame_counts[-1]:
            for key in ("geometry_optimization_status", "temperature", "pressure"):
                if (value := getattr(chem_file.frames[-1], key)) is not None:
                    setattr(chem_file, key, deepcopy(value))


class PySCFFileParserMemory(
    PySCFFileParserMixin,
    QMFrameRoles,
    BaseFileParserMemory[PySCFFileMemory, PySCFFileFrameMemory, PySCFFileFrameParserMemory],
):
    _chem_file = PySCFFileMemory
    _frame_parser = PySCFFileFrameParserMemory


class PySCFFileParserDisk(
    PySCFFileParserMixin,
    QMFrameRoles,
    BaseFileParserDisk[PySCFFileDisk, PySCFFileFrameDisk, PySCFFileFrameParserDisk],
):
    _chem_file = PySCFFileDisk
    _frame_parser = PySCFFileFrameParserDisk
    allowed_formats = (".out", ".log", ".pyscfout", ".stdout")


def register(registry: Registry) -> None:
    register_parser_reader(
        registry,
        PySCFFileParserDisk,
        PySCFFileParserMemory,
        detection=ReaderDetection(defer_result=PySCFFileParserMixin.defer_result),
    )
