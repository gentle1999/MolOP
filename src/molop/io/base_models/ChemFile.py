"""
Author: TMJ
Date: 2025-07-28 18:44:12
LastEditors: TMJ
LastEditTime: 2026-03-23 19:03:23
Description: 请填写简介
"""

import importlib
import os
import weakref
from collections.abc import Iterator, Sequence
from contextlib import suppress
from copy import deepcopy
from math import isfinite
from pathlib import Path
from typing import Any, ClassVar, Generic, Literal, Protocol, TypeVar, cast, overload

import pandas as pd
from molgr import ReconstructionBatchResult
from pint._typing import UnitLike
from pint.facets.plain import PlainQuantity
from pydantic import ConfigDict, Field, PrivateAttr
from typing_extensions import Self

from molop.config import molopconfig, moloplogger
from molop.io._output_paths import check_model_output_paths
from molop.io.base_models._format_transform import FormatTransformMixin
from molop.io.base_models.Bases import BaseDataClassWithUnit
from molop.io.base_models.calculation_view import Calculation
from molop.io.base_models.ChemFileFrame import (
    BaseCalcFrame,
    BaseChemFileFrame,
    BaseCoordsFrame,
    BaseQMInputFrame,
    VibrationSamplingMethod,
    _backfill_common_qm_containers_from_legacy,
    _project_common_qm_fields,
)
from molop.io.base_models.DataClasses import (
    Comment,
    CommentContainer,
    ElectronicStates,
    ExcitedStateRequest,
    GeometryOptimizationStatus,
    ImplicitSolvation,
    MultireferenceRequest,
    MultireferenceResult,
    QMModelChemistry,
    QMResourceRequest,
    QMTaskRequest,
    Status,
)
from molop.io.base_models.Molecule import reconstruct_topologies_batch
from molop.io.base_models.source import (
    ParseCompleteness,
    ParseDiagnostic,
    ParserProvenance,
    SourceSegmentEvidence,
)
from molop.io.base_models.summary import SummaryDict, build_summary_df, summary_column, summary_item
from molop.io.base_models.timing import WallTimeAliasMixin, resolve_wall_time
from molop.io.frame_selection import (
    FrameSelector,
    integer_indices,
    normalize_frame_selector,
)
from molop.structure.ts_export import (
    DEFAULT_ENDPOINT_FORMAT,
    EndpointFormat,
    endpoint_paths,
    validate_endpoint_export,
)
from molop.unit import atom_ureg
from molop.utils.progressbar import is_loky_worker
from molop.utils.types import Integer
from molop.visualization.animation import AnimationFormat, render_molecule_animation


FrameT = TypeVar("FrameT", bound=BaseChemFileFrame)
CoordsFrameT = TypeVar("CoordsFrameT", bound=BaseCoordsFrame)
CalcFrameT = TypeVar("CalcFrameT", bound=BaseCalcFrame)
QMInputFrameT = TypeVar("QMInputFrameT", bound=BaseQMInputFrame)


class _ProjectableQMFields(Protocol):
    def project_common_qm_fields(self) -> None: ...


class BaseChemFile(FormatTransformMixin, BaseDataClassWithUnit, Sequence[FrameT], Generic[FrameT]):
    model_config = ConfigDict(defer_build=True)

    # Pydantic copies an empty private default per file, without inspecting
    # the signature of the list constructor for every parsed document.
    _frames_: list[FrameT] = PrivateAttr(default=[])
    _source_size_bytes: int | None = PrivateAttr(default=None)
    _segment_frame_counts: tuple[int, ...] = PrivateAttr(default=())

    @property
    def calculation(self) -> Calculation[FrameT]:
        """View the input, stages, results and checked companions of this file."""
        return Calculation(self)

    file_content: str = Field(default="", description="File content.", repr=False, exclude=True)
    comments: CommentContainer = Field(
        default_factory=CommentContainer,
        description="File-level comments and annotations",
    )
    schema_version: Literal["molop-calculation-export-v1"] = Field(
        default="molop-calculation-export-v1",
        frozen=True,
        description="Version of the public calculation-export field semantics",
    )
    parser_provenance: ParserProvenance | None = Field(
        default=None,
        description="Parser versions and effective configuration captured for this parse",
        exclude_if=lambda value: value is None,
    )
    source_format: str | None = Field(
        default=None,
        min_length=1,
        description="Canonical parser format identifier for the source artifact",
        exclude_if=lambda value: value is None,
    )
    charge: Integer = Field(default=0, description="charge")
    multiplicity: Integer = Field(default=1, ge=1, description="multiplicity")
    artifact_sha256: str | None = Field(
        default=None,
        pattern=r"^[0-9a-f]{64}$",
        description="SHA-256 digest of the parsed source artifact",
        exclude_if=lambda value: value is None,
    )
    artifact_size_bytes: int | None = Field(
        default=None,
        ge=0,
        description="Size of the parsed source artifact in bytes",
        exclude_if=lambda value: value is None,
    )
    source_encoding: str | None = Field(
        default=None,
        description="Encoding used to decode the source artifact",
        exclude_if=lambda value: value is None,
    )
    source_segments: list[SourceSegmentEvidence] = Field(
        default_factory=list,
        description="Typed source identity and segment-scoped calculation evidence",
        exclude_if=lambda value: len(value) == 0,
    )
    source_complete: bool | None = Field(
        default=None,
        description=(
            "Whether every locator-provided source frame is retained. This is source coverage, "
            "not scientific parse completeness."
        ),
        exclude_if=lambda value: value is None,
    )
    source_diagnostics: list[ParseDiagnostic] = Field(
        default_factory=list,
        description="Structured diagnostics captured by the normal parser lifecycle",
        exclude_if=lambda value: len(value) == 0,
    )
    parse_completeness: ParseCompleteness = Field(
        default=ParseCompleteness.NOT_ASSESSED,
        description="Completeness of the requested scientific parsing work",
        exclude_if=lambda value: value is ParseCompleteness.NOT_ASSESSED,
    )

    @property
    def file_size(self) -> int:
        """Original input size in bytes, independent of text retention."""
        if self._source_size_bytes is not None:
            return self._source_size_bytes
        if self.artifact_size_bytes is not None:
            return self.artifact_size_bytes
        return len(self.file_content.encode(self.source_encoding or "utf-8", "surrogateescape"))

    def _format_file_size(self) -> str:
        """
        Format file size with adaptive units.

        Returns:
            str: Formatted file size with appropriate unit (B, KB, MB, GB, etc.)
        """
        size = float(self.file_size)
        for unit in ["B", "KB", "MB", "GB", "TB"]:
            if size < 1024.0:
                return f"{size:.2f} {unit}"
            size /= 1024.0
        return f"{size:.2f} PB"

    def __repr__(self) -> str:
        return f"frames={len(self)}, {super().__repr__()}"

    def __setstate__(self, state: dict[str, Any]) -> None:
        """Restore navigation links after frame serialization."""

        super().__setstate__(state)
        self._restore_frame_links()

    def __deepcopy__(self, memo: dict[int, Any] | None = None) -> Self:
        copied = super().__deepcopy__(memo)
        copied._restore_frame_links()
        return copied

    @staticmethod
    def _release_frame_links(first: weakref.ReferenceType[BaseChemFileFrame]) -> None:
        """Break cycles once the worker's copy of a trajectory has gone out of scope."""
        frame = first()
        while frame is not None:
            successor = frame._next_frame
            frame._prev_frame = frame._next_frame = None
            frame = successor

    def _restore_frame_links(self) -> None:
        for index, frame in enumerate(self._frames_):
            frame._attached_to_file = True
            frame._prev_frame = self._frames_[index - 1] if index > 0 else None
            frame._next_frame = self._frames_[index + 1] if index + 1 < len(self._frames_) else None

    @overload
    def __getitem__(self, frame: int) -> FrameT: ...
    @overload
    def __getitem__(self, frame: slice) -> list[FrameT]: ...
    @overload
    def __getitem__(self, frame: Sequence[int]) -> list[FrameT]: ...
    def __getitem__(self, frame: int | slice | Sequence[int]) -> FrameT | list[FrameT]:
        if isinstance(frame, slice):
            return self._frames_[frame]
        selected = integer_indices(frame)
        if isinstance(selected, int):
            return self._frames_[selected]
        return [self._frames_[i] for i in selected]

    def __iter__(self) -> Iterator[FrameT]:  # type: ignore[override]
        return iter(self._frames_)

    def __len__(self) -> int:
        return len(self._frames_)

    def iter_comments(
        self,
        scope: Literal["file", "frame", "all"] = "all",
    ) -> Iterator[Comment]:
        """Iterate comments through one cross-format file-level interface.

        ``file`` returns only comments attached to the file container,
        ``frame`` returns comments attached to frames in frame order, and
        ``all`` yields file-level comments followed by frame-level comments.
        """

        if scope not in {"file", "frame", "all"}:
            raise ValueError("scope must be 'file', 'frame', or 'all'")
        if scope in {"file", "all"}:
            yield from self.comments
        if scope in {"frame", "all"}:
            for frame in self._frames_:
                yield from frame.comments

    def append(
        self,
        frame: FrameT,
    ):
        """
        Append a frame to the list of frames.

        Parameters:
            frame (chem_file_frame): A new frame is attached directly. An existing
                file member is copied to preserve its index and navigation links.
        """
        attached = self._attach_frame(frame)
        if len(self) == 1:
            if "charge" not in self.model_fields_set:
                self.charge = attached.charge
            if "multiplicity" not in self.model_fields_set:
                self.multiplicity = attached.multiplicity
        self._sync_file_metadata_from_frame(attached)

    def _attach_frame(self, frame: FrameT) -> FrameT:
        """Link one frame without projecting the file's final metadata yet."""
        if frame._attached_to_file:
            frame = frame.model_copy(deep=True)
        frame._attached_to_file = True
        frame.frame_id = len(self._frames_)
        if frame.frame_id > 0:
            self._frames_[frame.frame_id - 1]._next_frame = frame
            frame._prev_frame = self._frames_[frame.frame_id - 1]
        self._frames_.append(frame)
        return frame

    def _sync_file_metadata_from_frame(self, frame: FrameT) -> None:
        for field in (
            "qm_software",
            "qm_software_version",
            "keywords",
            "options",
            "method",
            "basis_set",
            "functional",
            "model_chemistry",
            "task_requests",
            "excited_state_requests",
            "multireference_requests",
            "resources_raw",
            "request_num_cpu",
            "request_memory",
            "resource_request",
            "electronic_states",
            "multireference_result",
        ):
            if hasattr(self, field) and hasattr(frame, field):
                setattr(self, field, deepcopy(getattr(frame, field)))
        if hasattr(self, "project_common_qm_fields"):
            cast(_ProjectableQMFields, self).project_common_qm_fields()

    @property
    def frames(
        self,
    ) -> list[FrameT]:
        """
        Get the list of parsed frames.

        Returns:
            List[chem_file_frame]: The list of parsed frames.
        """
        return self._frames_

    def _prewarm_topologies(
        self,
        *,
        frame: FrameSelector = "all",
        backend: Literal["cpp", "python"] | None = None,
        make_dative_bonds: bool | None = None,
        make_stereochemistry: bool | None = None,
        max_workers: int | None = None,
        queue_size: int = 16,
        ordered: bool = False,
        raise_on_error: bool = False,
    ) -> list[ReconstructionBatchResult]:
        """Prewarm eligible frames with MolGR's native batch scheduler."""

        frame_ids = normalize_frame_selector(
            frame, len(self), parameter_name="frame", validate_range=True
        )
        return reconstruct_topologies_batch(
            (self.frames[frame_id] for frame_id in frame_ids),
            backend=backend,
            make_dative_bonds=make_dative_bonds,
            make_stereochemistry=make_stereochemistry,
            max_workers=max_workers,
            queue_size=queue_size,
            ordered=ordered,
            raise_on_error=raise_on_error,
            retain_results=False,
        )

    def to_summary_dict(self, **kwargs) -> SummaryDict:
        return {
            summary_column("General", "NumberOfFrames"): len(self),
            summary_column("General", "FileSize"): self._format_file_size(),
        }

    def draw_animation(
        self,
        *,
        image_format: AnimationFormat = "gif",
        file_path: os.PathLike[str] | str | None = None,
        duration: int | Sequence[int] = 200,
        loop: int = 0,
        legends: Sequence[str | None] | None = None,
        **kwargs: Any,
    ) -> Any:
        """Render every file frame as an animated GIF or SVG.

        This is suitable for optimization, IRC, scan, and other multi-frame
        coordinate trajectories. Frames without a usable RDKit graph are
        omitted; rendering raises only when no retained frame is drawable.
        """

        if file_path is not None:
            check_model_output_paths(self, [file_path])
        if molopconfig.prewarm_topologies:
            self._prewarm_topologies()
        frame_legends = legends
        if frame_legends is None:
            frame_legends = [self._animation_frame_legend(frame) for frame in self.frames]
        return render_molecule_animation(
            self.frames,
            image_format=image_format,
            file_path=file_path,
            duration=duration,
            loop=loop,
            legends=frame_legends,
            **kwargs,
        )

    @staticmethod
    def _animation_frame_legend(frame: BaseChemFileFrame) -> str:
        parts = [f"Frame {frame.frame_id}"]
        if frame.is_TS:
            parts.append("TS")
        energies = getattr(frame, "energies", None)
        total_energy = getattr(energies, "total_energy", None)
        if total_energy is not None:
            with suppress(AttributeError, TypeError, ValueError):
                parts.append(f"E = {float(total_energy.m_as('hartree')):.6f} hartree")
        return " | ".join(parts)

    def to_summary_df(
        self,
        brief: bool = True,
        *,
        frame: FrameSelector = -1,
        flatten_columns: bool = False,
        on_missing_frame: Literal["skip", "error"] = "skip",
        **kwargs,
    ) -> pd.DataFrame:
        if on_missing_frame not in ["skip", "error"]:
            raise ValueError(f"Invalid on_missing_frame: {on_missing_frame}")
        try:
            frame_ids = normalize_frame_selector(
                frame,
                len(self),
                parameter_name="frame",
                validate_range=on_missing_frame == "error",
            )
        except IndexError as exc:
            raise IndexError(
                f"{exc} for {getattr(self, 'file_path', '<memory>')} with {len(self)} frames"
            ) from exc
        if on_missing_frame == "skip":
            frame_ids = [fid for fid in frame_ids if 0 <= fid < len(self)]
        if molopconfig.prewarm_topologies and not is_loky_worker():
            self._prewarm_topologies(frame=frame_ids)
        return build_summary_df(
            (self._frames_[fid].to_summary_series(brief=brief, **kwargs) for fid in frame_ids),
            flatten_columns=flatten_columns,
        )

    def release_file_content(self) -> None:
        self._source_size_bytes = self.file_size
        self.file_content = ""
        for frame in self._frames_:
            if frame.frame_content:
                frame.release_frame_content()

    def log_with_file_info(self, content: str, level: str = "info"):
        filename = getattr(self, "filename", None)
        if filename:
            getattr(moloplogger, level)(f"{filename}: {content}")
        else:
            getattr(moloplogger, level)(content)


ChemFile = TypeVar("ChemFile", bound="BaseChemFile")


class BaseCoordsFile(BaseChemFile[CoordsFrameT], Generic[CoordsFrameT]): ...


class BaseQMInputFile(BaseCoordsFile[QMInputFrameT], Generic[QMInputFrameT]):
    """File type for QM *input* files (coords + lightweight input metadata).

    Sits between `BaseCoordsFile` and `BaseCalcFile`.

    Raw directives accompany the structured CPU and memory request.
    """

    # QM software
    qm_software: str = Field(
        default="",
        description="QM software used for this input (e.g., gaussian/orca)",
    )
    qm_software_version: str = Field(
        default="",
        description="QM software version (if known)",
    )

    # QM input parameters
    keywords: str = Field(
        default="",
        description="Input keywords / route section (raw or normalized)",
    )
    method: str = Field(
        default="",
        description="QM method (best-effort, may be empty for raw-only inputs)",
    )
    basis_set: str = Field(
        default="",
        description="Basis set (best-effort, may be empty for raw-only inputs)",
    )
    functional: str = Field(
        default="",
        description="Functional (best-effort, may be empty for raw-only inputs)",
    )
    model_chemistry: QMModelChemistry = Field(
        default_factory=QMModelChemistry,
        description="Structured model chemistry information",
    )
    task_requests: list[QMTaskRequest] = Field(
        default_factory=list,
        description="Structured calculation task requests",
    )
    excited_state_requests: list[ExcitedStateRequest] = Field(
        default_factory=list,
        description="Structured excited-state task requests",
    )
    multireference_requests: list[MultireferenceRequest] = Field(
        default_factory=list,
        description="Structured multi-reference task requests",
    )

    # Resources
    resources_raw: str = Field(
        default="",
        description="Raw resource directives from the input (preservation-only)",
    )
    request_num_cpu: int | None = Field(
        default=None,
        description="Number of CPUs requested for the QM calculation",
    )
    request_memory: PlainQuantity | None = Field(
        default=None,
        description="Total memory requested for the job, projected from resource_request.memory",
    )
    resource_request: QMResourceRequest = Field(
        default_factory=QMResourceRequest,
        description="Structured resource request",
    )

    def backfill_common_qm_containers_from_legacy(self) -> None:
        """Fill structured QM containers from legacy flat fields when they are empty."""
        _backfill_common_qm_containers_from_legacy(self)

    def project_common_qm_fields(self) -> None:
        """Project authoritative structured QM containers onto legacy flat fields."""
        _project_common_qm_fields(self)

    def refresh_common_qm_containers(self) -> None:
        """Backfill empty structured values and restore their projection."""
        self.backfill_common_qm_containers_from_legacy()
        self.project_common_qm_fields()


def _optimization_key(
    frame: BaseCalcFrame,
) -> tuple[bool, bool, int, int, tuple[float, ...], tuple[float, ...]]:
    # Status comparison is a partial order. Sorting needs a consistent key
    # even when one force improves and a displacement gets worse.
    status = cast(GeometryOptimizationStatus, frame.geometry_optimization_status)
    ratios: list[float] = []
    magnitudes: list[float] = []
    for metric in status.optimization_metrics:
        value = getattr(status, metric)
        unit = status.default_units[metric]
        magnitude = abs(float(value.m_as(unit))) if value is not None else float("inf")
        magnitudes.append(magnitude if isfinite(magnitude) else float("inf"))
        threshold = getattr(status, metric + "_threshold")
        if threshold is None or not isfinite(magnitude):
            continue
        limit = float(threshold.m_as(unit)) * status.convergence_multiplier
        if limit > 0 and isfinite(limit):
            ratios.append(magnitude / limit)
    return (
        status.geometry_optimized is not True,
        # An explicitly converged final geometry can omit the metric table.
        not ratios and status.geometry_optimized is not True,
        status.not_converged_num(),
        -len(ratios),
        tuple(sorted(ratios, reverse=True)),
        tuple(magnitudes),
    )


class BaseCalcFile(WallTimeAliasMixin, BaseQMInputFile[CalcFrameT], Generic[CalcFrameT]):
    @property
    def path_frames(self) -> tuple[CalcFrameT, ...]:
        """Frames with an IRC or scan point, in source order across retained jobs."""
        return tuple(frame for frame in self.frames if frame.path_point is not None)

    default_units: ClassVar[dict[str, UnitLike]] = {
        "temperature": atom_ureg.K,
        "electron_temperature": atom_ureg.K,
        "running_time": atom_ureg.second,
        "cpu_time": atom_ureg.second,
        "wall_time": atom_ureg.second,
    }
    # Note: QM input metadata (keywords/method/basis_set/functional/resources_raw)
    # lives on BaseQMInputFile.
    # solvation
    solvent: ImplicitSolvation | None = Field(
        default=None,
        description="Solvent used in the QM calculation",
    )
    # physical settings
    temperature: PlainQuantity | None = Field(
        default=None,
        description="Temperature used in the QM calculation, unit is `K`",
    )
    pressure: PlainQuantity | None = Field(
        default=None,
        description="Pressure used in the QM calculation, unit is `atm`",
    )
    running_time: PlainQuantity | None = Field(
        default=None,
        description="Wall-clock duration, alias of wall_time, unit is `second`",
    )
    cpu_time: PlainQuantity | None = Field(
        default=None,
        description="CPU duration of the QM calculation, unit is `second`",
        exclude_if=lambda value: value is None,
    )
    cpu_time_source: Literal["observed", "estimated"] | None = Field(
        default=None,
        description="Whether CPU duration is observed or estimated",
        exclude_if=lambda value: value is None,
    )
    cpu_time_num_processes: int | None = Field(
        default=None,
        ge=1,
        description="Process count used to estimate CPU duration, when uniform",
        exclude_if=lambda value: value is None,
    )
    wall_time: PlainQuantity | None = Field(
        default=None,
        description="Wall-clock duration of the QM calculation, unit is `second`",
        exclude_if=lambda value: value is None,
    )

    def model_post_init(self, __context: Any) -> None:
        super().model_post_init(__context)
        self.wall_time = resolve_wall_time(self.running_time, self.wall_time)

    electronic_states: ElectronicStates | None = Field(
        default=None,
        description="Electronic-state resolved properties",
    )
    multireference_result: MultireferenceResult | None = Field(
        default=None,
        description="Multi-reference calculation results",
    )

    status: Status = Field(default=Status(), description="Status of the last frame")
    geometry_optimization_status: GeometryOptimizationStatus | None = Field(
        default=None,
        description="Geometry optimization status of the last frame",
    )

    def append(self, frame: CalcFrameT) -> None:
        """Keep the first available conditions and the latest observed status."""
        super().append(frame)
        attached = self.frames[-1]
        for field in ("solvent", "temperature", "pressure"):
            value = getattr(attached, field)
            if getattr(self, field) is None and value is not None:
                setattr(self, field, deepcopy(value))
        # A segment can terminate after its last geometry. Keep explicitly
        # supplied file status authoritative, even across multiple appends.
        for field in ("status", "geometry_optimization_status"):
            value = getattr(attached, field)
            if value is not None and field not in self.model_fields_set:
                setattr(self, field, deepcopy(value))
                self.model_fields_set.discard(field)

    def _ts_output_paths(
        self, output_dir: os.PathLike[str] | str, format: EndpointFormat
    ) -> Iterator[Path]:
        for frame in self.frames:
            if frame.is_TS:
                yield from endpoint_paths(output_dir, frame._ts_endpoint_prefix(), format)

    def save_pre_post_ts(
        self,
        output_dir: os.PathLike[str] | str,
        *,
        format: EndpointFormat = DEFAULT_ENDPOINT_FORMAT,
        min_ratio: float = 0.6,
        max_ratio: float = 1.4,
        steps: int = 8,
        sampling_method: VibrationSamplingMethod = "harmonic_potential",
    ) -> dict[int, tuple[Path, Path]]:
        """Export endpoint candidates for every transition-state frame in this file.

        Each result is keyed by its original frame ID. Files without transition-state
        frames return an empty mapping. Endpoint inference samples ``steps`` amplitudes
        on each side from ``min_ratio`` through ``max_ratio`` according to
        ``sampling_method``. Defaults are ``min_ratio=0.6``, ``max_ratio=1.4``,
        ``steps=8``, and ``sampling_method="harmonic_potential"``.
        """

        validate_endpoint_export(format, min_ratio, max_ratio, steps, sampling_method)
        check_model_output_paths(self, self._ts_output_paths(output_dir, format))
        return {
            frame.frame_id: frame.save_pre_post_ts(
                output_dir,
                format=format,
                min_ratio=min_ratio,
                max_ratio=max_ratio,
                steps=steps,
                sampling_method=sampling_method,
            )
            for frame in self.frames
            if frame.is_TS
        }

    def _optimization_frames(self) -> Iterator[BaseCalcFrame]:
        return (frame for frame in self.frames if frame.geometry_optimization_status is not None)

    @property
    def sort_by_optimization(self) -> Sequence[BaseCalcFrame]:
        """Rank frames by convergence, failed checks, and worst relative residuals.

        Frames without optimization status are excluded. Equal keys keep source order.
        """
        return sorted(self._optimization_frames(), key=_optimization_key)

    @property
    def closest_optimized_frame(self) -> BaseCalcFrame:
        """Return the first frame of ``sort_by_optimization`` in linear time."""
        closest = min(self._optimization_frames(), key=_optimization_key, default=None)
        if closest is None:
            raise ValueError("No frames with optimization status found.")
        return closest

    @property
    def is_error(self) -> bool | None:
        """Return the job outcome, leaving an unobserved termination unknown."""
        if self.status.scf_converged is False:
            return True
        terminated = self.status.normal_terminated
        return None if terminated is None else not terminated

    def draw_energy_curve(self, unit: str = "hartree"):
        """
        Draw the energy curve of the QM calculation.

        Parameters:
            unit (str, optional): Energy per molecule (e.g. "hartree", "eV") or
                per mole (e.g. "kcal/mol", "kJ/mol"). Defaults to "hartree".

        Returns:
            matplotlib.axes.Axes: The axes of the energy curve plot.
        """
        try:
            sns = cast(Any, importlib.import_module("seaborn"))
        except ImportError as e:
            raise ImportError(
                "Seaborn is required for drawing energy curve. Please install it first by `pip install seaborn`."
            ) from e
        target = atom_ureg.Unit(unit)
        molar = target.dimensionality == (atom_ureg.hartree / atom_ureg.mole).dimensionality
        energies: dict[int, float] = {}
        for frame in self.frames:
            energy = frame.energies.total_energy if frame.energies is not None else None
            if energy is None:
                continue
            if molar:
                energy = energy / atom_ureg.particle
            value = float(energy.m_as(target))
            if isfinite(value):
                energies[frame.frame_id] = value
        if len(energies) == 0:
            raise ValueError("No valid energy data found.")
        temp_df = pd.DataFrame(
            {
                "frame_id": list(energies.keys()),
                f"total_energy ({unit})": list(energies.values()),
            }
        )
        return sns.lineplot(x="frame_id", y=f"total_energy ({unit})", data=temp_df)

    def to_summary_dict(self, **kwargs) -> SummaryDict:
        brief_dict = super().to_summary_dict(**kwargs) | {
            summary_column("Calc Parameter", "Software"): self.qm_software,
            summary_column("Calc Parameter", "Version"): self.qm_software_version,
            summary_column("Calc Parameter", "Method"): self.method,
            summary_column("Calc Parameter", "BasisSet"): self.basis_set,
            summary_column("Calc Parameter", "Functional"): self.functional,
            summary_column("Calc Parameter", "Keywords"): self.keywords,
            summary_column("Environment", "SolventModel"): (
                self.solvent.solvent_model if self.solvent else None
            ),
            summary_column("Status", "IsError"): self.is_error,
        }
        if self.temperature is not None:
            item = summary_item("Environment", "Temperature", self.temperature)
            if item is not None:
                column, value = item
                brief_dict[column] = value
        if self.pressure is not None:
            item = summary_item("Environment", "Pressure", self.pressure)
            if item is not None:
                column, value = item
                brief_dict[column] = value
        if self.running_time is not None:
            item = summary_item("Status", "RuningTime", self.running_time)
            if item is not None:
                column, value = item
                brief_dict[column] = value
        for field, label in (
            ("cpu_time", "CPUTime"),
            ("wall_time", "WallTime"),
            ("cpu_time_source", "CPUTimeSource"),
            ("cpu_time_num_processes", "CPUTimeNumProcesses"),
        ):
            if (duration := getattr(self, field)) is not None:
                item = summary_item("Status", label, duration)
                if item is not None:
                    column, value = item
                    brief_dict[column] = value
        return brief_dict
