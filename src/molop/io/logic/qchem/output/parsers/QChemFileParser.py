"""Q-Chem outputs and formatted checkpoints use the same result model."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from copy import deepcopy
from enum import Enum, auto
from typing import TYPE_CHECKING, Any, ClassVar, cast

from molop.io.base_models.DataClasses import Energies, EnergyObservation
from molop.io.base_models.FileParser import (
    BaseFileParser,
    BaseFileParserDisk,
    BaseFileParserMemory,
    _HasFileParseMethod,
)
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.base_models.source import LocatedSourceSegment
from molop.io.base_models.timing import accumulate_calculation_timings
from molop.io.codecs._shared.reader_helpers import register_parser_reader
from molop.io.logic.gaussian.fchk.output.locators import locate_fchk_content
from molop.io.logic.gaussian.fchk.output.parsers._fchk_records import ensure_fchk_content
from molop.io.logic.qchem.output._shared import job_status, timing
from molop.io.logic.qchem.output.frame_models.QChemFileFrame import (
    QChemFileFrameDisk,
    QChemFileFrameMemory,
)
from molop.io.logic.qchem.output.frame_parsers.QChemFileFrameParser import (
    QChemFileFrameParserDisk,
    QChemFileFrameParserMemory,
)
from molop.io.logic.qchem.output.locators import check_qchem_output, locate_qchem_jobs
from molop.io.logic.qchem.output.models.QChemFile import QChemFileDisk, QChemFileMemory
from molop.io.logic.qchem.output.parsers._checkpoint import (
    check_checkpoint,
    checkpoint_header,
    checkpoint_records,
)
from molop.io.logic.qchem.output.parsers._metadata import (
    QChemMetadataState,
    read_input,
    read_model,
    read_requests,
)
from molop.io.logic.qchem.output.parsers._paths import path_points


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class QChemMetadataParsePhase(Enum):
    """Output jobs read input, model and requests before optional results."""

    INPUT = auto()
    MODEL = auto()
    REQUESTS = auto()
    PATH = auto()
    TIMING_STATUS = auto()
    CHECKPOINT_HEADER = auto()
    CHECKPOINT_RECORDS = auto()
    DONE = auto()


class QChemOutFileParserMixin:
    format_id: ClassVar[str] = "qchemout"
    _assess_segment_calculation_status = True
    _parse_unselected_segment_metadata = True
    _segment_scoped_frame_metadata = BaseFileParser._segment_scoped_frame_metadata | {
        "_path_points"
    }
    _quick_check_file_format = staticmethod(check_qchem_output)

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        return locate_qchem_jobs(file_content)

    @staticmethod
    def _run_input_metadata_phase(
        state: QChemMetadataState, result: ModelParseResult
    ) -> QChemMetadataParsePhase:
        result.update(read_input(state))
        return QChemMetadataParsePhase.MODEL

    @staticmethod
    def _run_model_metadata_phase(
        state: QChemMetadataState, result: ModelParseResult
    ) -> QChemMetadataParsePhase:
        result.update(read_model(state))
        return QChemMetadataParsePhase.REQUESTS

    def _run_requests_metadata_phase(
        self, state: QChemMetadataState, result: ModelParseResult
    ) -> QChemMetadataParsePhase:
        result.update(
            read_requests(
                state, result.fields["model_chemistry"], result.fields.get("multiplicity")
            )
        )
        if cast(_HasFileParseMethod, self).only_extract_structure:
            return QChemMetadataParsePhase.DONE
        tasks = result.fields["task_requests"]
        if state.layout.frames and tasks and tasks[0].task_type in {"irc", "scan"}:
            return QChemMetadataParsePhase.PATH
        return QChemMetadataParsePhase.TIMING_STATUS

    def _run_path_metadata_phase(
        self, state: QChemMetadataState, result: ModelParseResult
    ) -> QChemMetadataParsePhase:
        text, starts = state.path_source()
        result.set(
            "_path_points",
            path_points(
                text,
                starts,
                result.fields["task_requests"][0],
                last_only=cast(_HasFileParseMethod, self).only_last_frame,
            ),
        )
        return QChemMetadataParsePhase.TIMING_STATUS

    @staticmethod
    def _run_status_metadata_phase(
        state: QChemMetadataState, result: ModelParseResult
    ) -> QChemMetadataParsePhase:
        # Never borrow SCF convergence from an earlier geometry after a truncation.
        last = state.first_output if len(state.layout.frames) == 1 else state.reference(-1)
        result.set("status", job_status(last))
        result.update(timing(last))
        return QChemMetadataParsePhase.DONE

    def _parse_segment_metadata_result(self, state: QChemMetadataState) -> ModelParseResult:
        result = ModelParseResult()
        phase = QChemMetadataParsePhase.INPUT
        while phase is not QChemMetadataParsePhase.DONE:
            if phase is QChemMetadataParsePhase.INPUT:
                phase = self._run_input_metadata_phase(state, result)
            elif phase is QChemMetadataParsePhase.MODEL:
                phase = self._run_model_metadata_phase(state, result)
            elif phase is QChemMetadataParsePhase.REQUESTS:
                phase = self._run_requests_metadata_phase(state, result)
            elif phase is QChemMetadataParsePhase.PATH:
                phase = self._run_path_metadata_phase(state, result)
            elif phase is QChemMetadataParsePhase.TIMING_STATUS:
                phase = self._run_status_metadata_phase(state, result)
            else:
                raise AssertionError(f"Unexpected Q-Chem metadata phase {phase!r}")
        return result

    def _parse_located_segment_metadata(
        self,
        source: str,
        layout: LocatedSourceSegment,
        *,
        artifact_metadata: Mapping[str, Any],
    ) -> dict[str, Any]:
        return self._parse_segment_metadata_result(QChemMetadataState(source, layout)).model_data()

    def _postprocess_segment_metadata(
        self,
        segment_metadata: Sequence[Mapping[str, Any]],
        *,
        artifact_metadata: Mapping[str, Any],
    ) -> Sequence[Mapping[str, Any]]:
        # Only an explicit $molecule read links the state of consecutive jobs.
        jobs: list[dict[str, Any]] = []
        for metadata in segment_metadata:
            job = dict(metadata)
            if job.pop("_read_molecule", False) and jobs:
                for key in ("charge", "multiplicity"):
                    if key in jobs[-1]:
                        job[key] = jobs[-1][key]
            jobs.append(job)
        return jobs

    def _postprocess_frame_configuration(
        self,
        frame: QChemFileFrameDisk | QChemFileFrameMemory,
        segment_metadata: Mapping[str, Any],
        *,
        segment_index: int | None,
        segment_frame_index: int,
        segment_frame_count: int,
    ) -> None:
        # Use the original segment index even when only the last frame is kept.
        point = segment_metadata.get("_path_points", {}).get(segment_frame_index)
        if point is None:
            return
        frame.path_point = point
        if frame.energies is None and point.energy is not None:
            observations = []
            if cast(_HasFileParseMethod, self).capture_source_evidence:
                observations.append(
                    EnergyObservation(
                        method=frame.model_chemistry.method or "Q-Chem",
                        quantity_semantics="total_energy",
                        value=point.energy,
                        source_label="IRC Step E" if point.kind == "irc" else "PES scan energy",
                    )
                )
            frame.energies = Energies(electronic_energy=point.energy, observations=observations)

    def _prepare_file_metadata(
        self,
        artifact_metadata: Mapping[str, Any],
        segment_metadata: Sequence[Mapping[str, Any]],
    ) -> dict[str, Any]:
        return {
            **artifact_metadata,
            **segment_metadata[-1],
            **accumulate_calculation_timings(segment_metadata),
        }

    def _update_file_metadata_from_frames(self, chem_file: Any, metadata: dict[str, Any]) -> None:
        cast(Any, super())._update_file_metadata_from_frames(chem_file, metadata)
        if chem_file.frames and chem_file._segment_frame_counts[-1]:
            for key in ("geometry_optimization_status", "temperature", "pressure"):
                if (value := getattr(chem_file.frames[-1], key)) is not None:
                    setattr(chem_file, key, deepcopy(value))


class QChemFchkFileParserMixin:
    format_id: ClassVar[str] = "qchemfchk"
    _quick_check_file_format = staticmethod(check_checkpoint)

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        return locate_fchk_content(file_content)

    @staticmethod
    def _run_header_metadata_phase(text: str, result: ModelParseResult) -> QChemMetadataParsePhase:
        result.update(checkpoint_header(text))
        return QChemMetadataParsePhase.CHECKPOINT_RECORDS

    def _run_records_metadata_phase(
        self, text: str, result: ModelParseResult
    ) -> QChemMetadataParsePhase:
        result.update(
            checkpoint_records(
                text, structure_only=cast(_HasFileParseMethod, self).only_extract_structure
            )
        )
        return QChemMetadataParsePhase.DONE

    def _parse_segment_metadata_result(self, text: str) -> ModelParseResult:
        result = ModelParseResult()
        phase = QChemMetadataParsePhase.CHECKPOINT_HEADER
        while phase is not QChemMetadataParsePhase.DONE:
            if phase is QChemMetadataParsePhase.CHECKPOINT_HEADER:
                phase = self._run_header_metadata_phase(text, result)
            elif phase is QChemMetadataParsePhase.CHECKPOINT_RECORDS:
                phase = self._run_records_metadata_phase(text, result)
            else:
                raise AssertionError(f"Unexpected Q-Chem checkpoint phase {phase!r}")
        return result

    def _parse_segment_metadata(
        self,
        segment_content: str,
        *,
        artifact_metadata: Mapping[str, Any],
    ) -> dict[str, Any]:
        return self._parse_segment_metadata_result(segment_content).model_data()


class _QChemRoles:
    def _source_frame_role(self, frame: Any, *, frame_index: int, frame_count: int) -> str:
        if frame_count == 1 and any(t.task_type == "sp" for t in frame.task_requests):
            return "single_point"
        if frame_index == frame_count - 1:
            return "terminal"
        return "initial" if frame_index == 0 else "intermediate"


class _QChemMemory(
    _QChemRoles,
    BaseFileParserMemory[
        QChemFileMemory,
        QChemFileFrameMemory,
        QChemFileFrameParserMemory,
    ],
):
    _chem_file = QChemFileMemory
    _frame_parser = QChemFileFrameParserMemory


class _QChemDisk(
    _QChemRoles,
    BaseFileParserDisk[
        QChemFileDisk,
        QChemFileFrameDisk,
        QChemFileFrameParserDisk,
    ],
):
    _chem_file = QChemFileDisk
    _frame_parser = QChemFileFrameParserDisk


class QChemOutFileParserMemory(QChemOutFileParserMixin, _QChemMemory): ...


class QChemOutFileParserDisk(QChemOutFileParserMixin, _QChemDisk):
    allowed_formats = (".out", ".log", ".qcout", ".qout", ".qchemout")


class QChemFchkFileParserMemory(QChemFchkFileParserMixin, _QChemMemory): ...


class QChemFchkFileParserDisk(QChemFchkFileParserMixin, _QChemDisk):
    allowed_formats = (".fchk", ".fch", ".fck")

    @classmethod
    def _quick_check_file_prefix(cls, prefix: str) -> None:
        # The distinguishing records can follow a very large MO matrix.
        ensure_fchk_content(prefix, partial=True)


def register(registry: Registry) -> None:
    register_parser_reader(registry, QChemOutFileParserDisk, QChemOutFileParserMemory)
    register_parser_reader(
        registry, QChemFchkFileParserDisk, QChemFchkFileParserMemory, priority=181
    )
