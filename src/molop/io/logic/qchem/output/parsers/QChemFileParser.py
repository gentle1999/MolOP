"""Q-Chem outputs and formatted checkpoints use the same result model."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from copy import deepcopy
from typing import TYPE_CHECKING, Any, ClassVar, cast

from molop.io.base_models.FileParser import (
    BaseFileParserDisk,
    BaseFileParserMemory,
    _HasFileParseMethod,
)
from molop.io.base_models.source import LocatedSourceSegment
from molop.io.base_models.timing import accumulate_calculation_timings
from molop.io.codecs._shared.reader_helpers import register_parser_reader
from molop.io.logic.gaussian.fchk.output.locators import locate_fchk_content
from molop.io.logic.gaussian.fchk.output.parsers._fchk_records import ensure_fchk_content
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
from molop.io.logic.qchem.output.parsers._checkpoint import check_checkpoint, checkpoint_metadata
from molop.io.logic.qchem.output.parsers._metadata import output_metadata


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class QChemOutFileParserMixin:
    format_id: ClassVar[str] = "qchemout"
    _assess_segment_calculation_status = True
    _parse_unselected_segment_metadata = True
    _quick_check_file_format = staticmethod(check_qchem_output)

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        return locate_qchem_jobs(file_content)

    def _parse_segment_metadata(
        self,
        segment_content: str,
        *,
        artifact_metadata: Mapping[str, Any],
    ) -> dict[str, Any]:
        return output_metadata(
            segment_content,
            structure_only=cast(_HasFileParseMethod, self).only_extract_structure,
        )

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

    def _parse_segment_metadata(
        self,
        segment_content: str,
        *,
        artifact_metadata: Mapping[str, Any],
    ) -> dict[str, Any]:
        return checkpoint_metadata(
            segment_content,
            structure_only=cast(_HasFileParseMethod, self).only_extract_structure,
        )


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
    allowed_formats = (".out", ".log", ".qcout", ".qchemout")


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
