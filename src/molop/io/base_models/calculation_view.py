"""Read-only calculation views over already parsed files and their companions."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any, Generic, TypeVar

from molop.io.base_models.ChemFileFrame import BaseChemFileFrame, BaseQMInputFrame
from molop.io.base_models.source import CalculationSource, PrimarySource, SourceSegmentEvidence


if TYPE_CHECKING:
    from molop.io.base_models.ChemFile import BaseChemFile


FrameT = TypeVar("FrameT", bound=BaseChemFileFrame)


@dataclass(frozen=True, slots=True)
class CalculationStage(Generic[FrameT]):
    """A located source segment. Only retained frames are available for inspection."""

    index: int
    frame_count: int
    frames: tuple[FrameT, ...]
    evidence: SourceSegmentEvidence | None

    @property
    def input(self) -> BaseQMInputFrame | None:
        """Expose requests through the original frame's common QM input interface."""
        if not self.frames or not isinstance(first := self.frames[0], BaseQMInputFrame):
            return None
        if not (
            first.keywords
            or first.model_chemistry.model_fields_set
            or first.task_requests
            or first.resource_request.model_fields_set
            or first.excited_state_requests
            or first.multireference_requests
        ):
            return None
        return first

    @property
    def results(self) -> FrameT | None:
        return self.frames[-1] if self.frames else None


def _has_value(value: Any, field: str) -> bool:
    """Look up scientific data without evaluating lazy topology properties."""
    for name in field.split("."):
        if isinstance(value, Mapping):
            value = value.get(name)
        elif name in getattr(type(value), "model_fields", {}) or (
            name == "total_energy" and hasattr(type(value), "total_energy")
        ):
            value = getattr(value, name)
        else:
            return False
    if (
        value is None
        or getattr(value, "size", 1) == 0
        or getattr(value, "model_fields_set", None) == set()
    ):
        return False
    return not isinstance(value, (list, tuple, dict, str)) or bool(value)


@dataclass(frozen=True, slots=True, eq=False)
class Calculation(Generic[FrameT]):
    """One primary artifact and the data actually used to enrich it.

    Access never reopens a source, guesses siblings or copies numerical arrays.
    """

    primary: BaseChemFile[FrameT]

    @property
    def frames(self) -> tuple[FrameT, ...]:
        return tuple(self.primary.frames)

    @property
    def stages(self) -> tuple[CalculationStage[FrameT], ...]:
        evidence = {s.segment_index: s for s in self.primary.source_segments}
        counts = dict(enumerate(self.primary._segment_frame_counts))
        counts.update({i: s.frame_count for i, s in evidence.items()})
        grouped: dict[int, list[FrameT]] = {idx: [] for idx in counts}
        for frame in self.primary.frames:
            idx = frame.segment_index
            if idx is None:
                idx = frame._source_segment_index or 0
            grouped.setdefault(idx, []).append(frame)
        return tuple(
            CalculationStage(i, counts.get(i, len(items)), tuple(items), evidence.get(i))
            for i, items in sorted(grouped.items())
        )

    @property
    def input(self) -> BaseQMInputFrame | None:
        """Requests of the first stage, when retained."""
        stages = self.stages
        return stages[0].input if stages else None

    @property
    def results(self) -> FrameT | None:
        """Last frame of the final stage, never a frame borrowed from an earlier job."""
        stages = self.stages
        return stages[-1].results if stages else None

    def _primary_source(self) -> PrimarySource:
        return PrimarySource(
            kind=self.primary.source_format or "unknown",
            path=getattr(self.primary, "file_path", None),
            size_bytes=self.primary.file_size,
            sha256=self.primary.artifact_sha256,
        )

    @property
    def sources(self) -> tuple[CalculationSource, ...]:
        companions = dict.fromkeys(
            source
            for frame in self.primary.frames
            for source in getattr(frame, "sidecar_sources", ())
        )
        return (self._primary_source(), *companions)

    def sources_for(self, field: str, *, frame: int | None = None) -> tuple[CalculationSource, ...]:
        """Find contributors to a field or subfield, excluding consistency checks."""
        selected = self.results if frame is None else self.primary[frame]
        if selected is None or not _has_value(selected, field):
            return ()
        contributors: list[CalculationSource] = [self._primary_source()]
        for source in getattr(selected, "sidecar_sources", ()):
            if any(field == k or field.startswith(k + ".") for k in source.provided_fields):
                contributors = [source]
            elif any(field == k or field.startswith(k + ".") for k in source.merged_fields) or any(
                k.startswith(field + ".") for k in (*source.provided_fields, *source.merged_fields)
            ):
                contributors.append(source)
        return tuple(contributors)
