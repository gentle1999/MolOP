from __future__ import annotations

from collections.abc import Mapping, Sequence
from copy import deepcopy
from enum import Enum, auto
from typing import TYPE_CHECKING, Any, ClassVar, cast

from molop.io.base_models.FileParser import (
    BaseFileParserDisk,
    BaseFileParserMemory,
    _HasFileParseMethod,
)
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.base_models.source import LocatedSourceSegment
from molop.io.base_models.timing import accumulate_calculation_timings
from molop.io.codecs._shared.reader_helpers import register_parser_reader
from molop.io.logic.xtb.output.frame_models.XTBOutputFileFrame import (
    XTBOutputFileFrameDisk,
    XTBOutputFileFrameMemory,
)
from molop.io.logic.xtb.output.frame_parsers.XTBOutputFileFrameParser import (
    XTBOutputFileFrameParserDisk,
    XTBOutputFileFrameParserMemory,
)
from molop.io.logic.xtb.output.locators import locate_xtb_runs
from molop.io.logic.xtb.output.models.XTBOutputFile import (
    XTBOutputFileDisk,
    XTBOutputFileMemory,
)
from molop.io.logic.xtb.output.parsers._gxtb_extractors import (
    ensure_gxtb_content,
    extract_gxtb_metadata,
    extract_gxtb_status,
    locate_gxtb_runs,
)
from molop.io.logic.xtb.output.parsers._xtb_auxiliary import auxiliary_kind, auxiliary_metadata
from molop.io.logic.xtb.output.parsers._xtb_output_extractors import (
    ensure_xtb_output_content,
    extract_xtb_metadata,
    extract_xtb_status,
    extract_xtb_timings,
    split_xtb_vertical_sections,
)


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class XTBMetadataParsePhase(Enum):
    SETUP = auto()
    STANDALONE = auto()
    AUXILIARY = auto()
    STATUS = auto()
    DONE = auto()


class XTBOutputFileParserMixin:
    _initial_metadata_phase: ClassVar[XTBMetadataParsePhase] = XTBMetadataParsePhase.SETUP
    format_id: ClassVar[str] = "xtbout"
    _assess_segment_calculation_status = True
    _geometry_optional = True

    def _postprocess_segment_metadata(
        self, segment_metadata: Sequence[Mapping[str, Any]], *, artifact_metadata: Mapping[str, Any]
    ) -> Sequence[Mapping[str, Any]]:
        options = cast(Any, self).parse_options
        if (
            options
            and options.sidecars
            and self.format_id != "xtbaux"
            and len(segment_metadata) > 1
        ):
            raise ValueError(
                "xTB sidecars require one selected run. Use only_last_frame=True for a concatenated log."
            )
        return segment_metadata

    @classmethod
    def _quick_check_file_format(cls, file_content: str) -> None:
        ensure_xtb_output_content(file_content)

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        return locate_xtb_runs(file_content)

    def _parse_artifact_metadata(self, file_content: str) -> dict[str, Any]:
        # Each located run has its own version record.
        return {"qm_software": "xTB"}

    @staticmethod
    def _run_setup_metadata_phase(text: str, result: ModelParseResult) -> XTBMetadataParsePhase:
        # Only the reference SCF describes the requested charge, temperature
        # and spin. The frame reuses exactly these boundaries for vertical ions.
        reference, ions = split_xtb_vertical_sections(text)
        result.update(extract_xtb_metadata(text, reference=reference))
        # Preserve the source multiplicity even when the caller overrides it.
        records: dict[str, Any] = {"multiplicity": result.fields["multiplicity"]}
        if ions:
            records["vertical"] = (reference, ions)
        result.set("_source_records", records)
        return XTBMetadataParsePhase.STATUS

    def _run_status_metadata_phase(
        self, text: str, result: ModelParseResult
    ) -> XTBMetadataParsePhase:
        if self.format_id == "gxtbout":
            records = extract_gxtb_status(text)
        else:
            records = {"status": extract_xtb_status(text), **extract_xtb_timings(text)}
        result.update(records)
        result.fields.setdefault("_source_records", {})["status_fields"] = records
        return XTBMetadataParsePhase.DONE

    def _parse_segment_metadata_result(self, text: str) -> ModelParseResult:
        result = ModelParseResult()
        phase = self._initial_metadata_phase
        while phase is not XTBMetadataParsePhase.DONE:
            if phase is XTBMetadataParsePhase.SETUP:
                phase = self._run_setup_metadata_phase(text, result)
            elif phase is XTBMetadataParsePhase.STANDALONE:
                result.update(extract_gxtb_metadata(text))
                phase = XTBMetadataParsePhase.STATUS
            elif phase is XTBMetadataParsePhase.AUXILIARY:
                kind = auxiliary_kind(text, cast(_HasFileParseMethod, self)._file_path)
                result.update(auxiliary_metadata(kind, text))
                phase = XTBMetadataParsePhase.DONE
            elif phase is XTBMetadataParsePhase.STATUS:
                phase = self._run_status_metadata_phase(text, result)
            else:
                raise AssertionError(f"Unexpected xTB metadata phase: {phase!r}")
        return result

    def _parse_segment_metadata(
        self,
        segment_content: str,
        *,
        artifact_metadata: Mapping[str, Any],
    ) -> dict[str, Any]:
        return self._parse_segment_metadata_result(segment_content).model_data()

    def _prepare_file_metadata(
        self,
        artifact_metadata: Mapping[str, Any],
        segment_metadata: Sequence[Mapping[str, Any]],
    ) -> dict[str, Any]:
        metadata = dict(artifact_metadata)
        if segment_metadata:
            metadata.update(segment_metadata[0])
        metadata.pop("_source_records", None)
        metadata.update(accumulate_calculation_timings(segment_metadata))
        if segment_metadata:
            last = segment_metadata[-1]
            for field in ("status", "qm_software_version"):
                if last.get(field) is not None:
                    metadata[field] = last[field]
        return metadata

    def _source_frame_role(
        self,
        frame: Any,
        *,
        frame_index: int,
        frame_count: int,
    ) -> str:
        _ = frame_index, frame_count
        task_types = {task.task_type for task in frame.task_requests if task.enabled}
        if task_types == {"sp"}:
            return "single_point"
        return "terminal"

    def _update_file_metadata_from_frames(self, chem_file: Any, metadata: dict[str, Any]) -> None:
        base_parser = cast(Any, super())
        base_parser._update_file_metadata_from_frames(chem_file, metadata)
        frames = list(getattr(chem_file, "frames", ()))
        if not frames:
            return
        first_frame = frames[0]
        last_frame = frames[-1]
        for field in ("solvent", "temperature", "electron_temperature"):
            if getattr(chem_file, field, None) is None:
                value = getattr(first_frame, field, None)
                if value is not None:
                    setattr(chem_file, field, deepcopy(value))
        for field in (
            "status",
            "qm_software_version",
            "geometry_optimization_status",
            "gradient_norm",
            "gradient_norm_threshold",
            "final_gradient_norm",
        ):
            value = getattr(last_frame, field, None)
            if value is not None:
                setattr(chem_file, field, deepcopy(value))


class XTBOutputFileParserMemory(
    XTBOutputFileParserMixin,
    BaseFileParserMemory[
        XTBOutputFileMemory,
        XTBOutputFileFrameMemory,
        XTBOutputFileFrameParserMemory,
    ],
):
    _chem_file = XTBOutputFileMemory
    _frame_parser = XTBOutputFileFrameParserMemory


class XTBOutputFileParserDisk(
    XTBOutputFileParserMixin,
    BaseFileParserDisk[
        XTBOutputFileDisk,
        XTBOutputFileFrameDisk,
        XTBOutputFileFrameParserDisk,
    ],
):
    allowed_formats = (".out", ".log", ".xtbout", ".gxtbout")
    _chem_file = XTBOutputFileDisk
    _frame_parser = XTBOutputFileFrameParserDisk


class GXTBOutputFileParserMixin(XTBOutputFileParserMixin):
    """Standalone development versions. The xtb --gxtb interface uses xtbout."""

    format_id: ClassVar[str] = "gxtbout"
    _initial_metadata_phase = XTBMetadataParsePhase.STANDALONE

    @classmethod
    def _quick_check_file_format(cls, file_content: str) -> None:
        ensure_gxtb_content(file_content)

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        return locate_gxtb_runs(file_content)

    def _parse_artifact_metadata(self, file_content: str) -> dict[str, Any]:
        return {"qm_software": "g-xTB"}


class GXTBOutputFileParserMemory(GXTBOutputFileParserMixin, XTBOutputFileParserMemory): ...


class GXTBOutputFileParserDisk(GXTBOutputFileParserMixin, XTBOutputFileParserDisk):
    allowed_formats = (".out", ".log", ".gxtbout", ".gxtb")


def register(registry: Registry) -> None:
    register_parser_reader(registry, XTBOutputFileParserDisk, XTBOutputFileParserMemory)
    register_parser_reader(registry, GXTBOutputFileParserDisk, GXTBOutputFileParserMemory)


__all__ = [
    "XTBOutputFileParserDisk",
    "XTBOutputFileParserMemory",
    "GXTBOutputFileParserDisk",
    "GXTBOutputFileParserMemory",
]
