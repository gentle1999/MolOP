"""Native Psithon and PsiAPI text results."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from copy import deepcopy
from enum import Enum, auto
from typing import TYPE_CHECKING, Any, ClassVar, cast

from molop.io.base_models.FileParser import (
    BaseFileParser,
    BaseFileParserDisk,
    BaseFileParserMemory,
    _FileParseState,
    _HasFileParseMethod,
)
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.base_models.source import LocatedSourceSegment
from molop.io.base_models.timing import accumulate_calculation_timings
from molop.io.codecs._shared.reader_helpers import register_parser_reader
from molop.io.logic.psi4.output._shared import job_status, timing
from molop.io.logic.psi4.output.frame_models.Psi4FileFrame import (
    Psi4FileFrameDisk,
    Psi4FileFrameMemory,
)
from molop.io.logic.psi4.output.frame_parsers.Psi4FileFrameParser import (
    Psi4FchkFileFrameParserDisk,
    Psi4FchkFileFrameParserMemory,
    Psi4FileFrameParserDisk,
    Psi4FileFrameParserMemory,
)
from molop.io.logic.psi4.output.locators import check_psi4_output, locate_psi4_jobs
from molop.io.logic.psi4.output.models.Psi4File import Psi4FileDisk, Psi4FileMemory
from molop.io.logic.psi4.output.parsers._checkpoint import PSI4_CHECKPOINT
from molop.io.logic.psi4.output.parsers._irc import irc_points
from molop.io.logic.psi4.output.parsers._metadata import Psi4Metadata, apply_driver_calls
from molop.io.logic.qm.common import QMFrameRoles
from molop.io.logic.qm.parsers.CheckpointFileParser import (
    CheckpointFileParserMixin,
    CheckpointReader,
)


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class Psi4MetadataParsePhase(Enum):
    RUN = auto()
    MODEL = auto()
    REQUESTS = auto()
    PATH = auto()
    STATUS = auto()
    DONE = auto()


class Psi4FileParserMixin:
    format_id: ClassVar[str] = "psi4out"
    _assess_segment_calculation_status = True
    _parse_unselected_segment_metadata = True
    _segment_scoped_frame_metadata = BaseFileParser._segment_scoped_frame_metadata | {
        "_new_run",
        "_path_points",
    }
    _quick_check_file_format = staticmethod(check_psi4_output)

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        return locate_psi4_jobs(file_content)

    @staticmethod
    def _run_setup_metadata_phase(
        state: Psi4Metadata, result: ModelParseResult
    ) -> Psi4MetadataParsePhase:
        result.update(state.read_run())
        return Psi4MetadataParsePhase.MODEL

    def _run_requests_metadata_phase(
        self, state: Psi4Metadata, result: ModelParseResult
    ) -> Psi4MetadataParsePhase:
        result.update(state.requests(result.fields["model_chemistry"]))
        if cast(_HasFileParseMethod, self).only_extract_structure:
            return Psi4MetadataParsePhase.DONE
        if any(t.task_type == "irc" for t in result.fields.get("task_requests", [])):
            return Psi4MetadataParsePhase.PATH
        return Psi4MetadataParsePhase.STATUS

    def _parse_segment_metadata_result(self, state: Psi4Metadata) -> ModelParseResult:
        result = ModelParseResult()
        phase = Psi4MetadataParsePhase.RUN
        while phase is not Psi4MetadataParsePhase.DONE:
            if phase is Psi4MetadataParsePhase.RUN:
                phase = self._run_setup_metadata_phase(state, result)
            elif phase is Psi4MetadataParsePhase.MODEL:
                solvent = state.solvation()
                if solvent:
                    result.set("solvent", solvent)
                result.set("model_chemistry", state.model(solvent))
                phase = Psi4MetadataParsePhase.REQUESTS
            elif phase is Psi4MetadataParsePhase.REQUESTS:
                phase = self._run_requests_metadata_phase(state, result)
            elif phase is Psi4MetadataParsePhase.PATH:
                result.set(
                    "_path_points",
                    irc_points(
                        state.source,
                        state.layout.frames,
                        state.direction,
                        last_only=cast(_HasFileParseMethod, self).only_last_frame,
                    ),
                )
                phase = Psi4MetadataParsePhase.STATUS
            elif phase is Psi4MetadataParsePhase.STATUS:
                result.set("status", job_status(state.last))
                result.update(timing(state.last))
                phase = Psi4MetadataParsePhase.DONE
            else:
                raise AssertionError(f"Unexpected Psi4 metadata phase {phase!r}")
        return result

    def _parse_located_segment_metadata(
        self, state: _FileParseState[Any], layout: LocatedSourceSegment
    ) -> dict[str, Any]:
        # No trajectory concatenation or intermediate-frame parsing for last-only reads.
        first = state.normalized_block(layout.frames[0] if layout.frames else layout.segment)
        last = state.normalized_block(layout.frames[-1]) if len(layout.frames) > 1 else first
        return self._parse_segment_metadata_result(
            Psi4Metadata(first, last, state.parser_text, layout)
        ).model_data()

    def _postprocess_segment_metadata(
        self,
        segment_metadata: Sequence[Mapping[str, Any]],
        *,
        artifact_metadata: Mapping[str, Any],
    ) -> Sequence[Mapping[str, Any]]:
        jobs: list[dict[str, Any]] = []
        start = 0
        for metadata in segment_metadata:
            job = dict(metadata)
            if jobs and job["_new_run"]:
                apply_driver_calls(jobs[start:])
                start = len(jobs)
            elif jobs:
                for key in ("qm_software_version", "resource_request"):
                    if key in jobs[-1]:
                        job.setdefault(key, jobs[-1][key])
            jobs.append(job)
        apply_driver_calls(jobs[start:])
        return jobs

    def _prepare_file_metadata(
        self,
        artifact_metadata: Mapping[str, Any],
        segment_metadata: Sequence[Mapping[str, Any]],
    ) -> dict[str, Any]:
        # Multiple drivers in a single process report cumulative time.
        ends = [
            job
            for index, job in enumerate(segment_metadata)
            if index + 1 == len(segment_metadata) or segment_metadata[index + 1]["_new_run"]
        ]
        fields = {**artifact_metadata, **ends[-1], **accumulate_calculation_timings(ends)}
        fields.pop("_new_run")
        fields.pop("_path_points", None)
        return fields

    def _postprocess_frame_configuration(
        self,
        frame: Psi4FileFrameDisk | Psi4FileFrameMemory,
        segment_metadata: Mapping[str, Any],
        *,
        segment_index: int | None,
        segment_frame_index: int,
        segment_frame_count: int,
    ) -> None:
        point = segment_metadata.get("_path_points", {}).get(segment_frame_index)
        if point is None:
            return
        energy = frame.energies.electronic_energy if frame.energies else None
        if energy is None or abs(energy.m_as("hartree") - point.energy.m_as("hartree")) <= 5.1e-9:
            frame.path_point = point

    def _update_file_metadata_from_frames(self, chem_file: Any, metadata: dict[str, Any]) -> None:
        if chem_file.frames and chem_file._segment_frame_counts[-1]:
            for key in ("geometry_optimization_status", "temperature", "pressure"):
                if (value := getattr(chem_file.frames[-1], key)) is not None:
                    setattr(chem_file, key, deepcopy(value))


class _Psi4Checkpoint(CheckpointFileParserMixin):
    format_id: ClassVar[str] = PSI4_CHECKPOINT.format_id
    checkpoint: ClassVar[CheckpointReader] = PSI4_CHECKPOINT


class _Psi4Memory(
    QMFrameRoles,
    BaseFileParserMemory[Psi4FileMemory, Psi4FileFrameMemory, Psi4FileFrameParserMemory],
):
    _chem_file = Psi4FileMemory
    _frame_parser = Psi4FileFrameParserMemory


class _Psi4Disk(
    QMFrameRoles,
    BaseFileParserDisk[Psi4FileDisk, Psi4FileFrameDisk, Psi4FileFrameParserDisk],
):
    _chem_file = Psi4FileDisk
    _frame_parser = Psi4FileFrameParserDisk


class Psi4FileParserMemory(Psi4FileParserMixin, _Psi4Memory): ...


class Psi4FileParserDisk(Psi4FileParserMixin, _Psi4Disk):
    allowed_formats = (".out", ".log", ".dat", ".psi4out")


class Psi4FchkFileParserMemory(_Psi4Checkpoint, _Psi4Memory):
    _frame_parser = Psi4FchkFileFrameParserMemory


class Psi4FchkFileParserDisk(_Psi4Checkpoint, _Psi4Disk):
    _frame_parser = Psi4FchkFileFrameParserDisk


def register(registry: Registry) -> None:
    register_parser_reader(registry, Psi4FileParserDisk, Psi4FileParserMemory)
    register_parser_reader(registry, Psi4FchkFileParserDisk, Psi4FchkFileParserMemory, priority=182)
