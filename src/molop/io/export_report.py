"""Structured, opt-in outcomes shared by export checks and real conversions."""

from __future__ import annotations

import warnings
import weakref
from collections.abc import Callable, Iterator, Mapping, Sequence
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import asdict, dataclass, field
from typing import Any, Generic, Literal, TypeVar

from typing_extensions import Self

from molop.io.codec_exceptions import (
    MissingExportData,
    MissingOptionalDependencyError,
    UnsupportedFormatError,
)
from molop.io.codec_types import ConversionWarning, ExportValue
from molop.io.codecs._export.prepared import PreparedBatch
from molop.io.codecs._export.refresh import ExportSelection
from molop.io.codecs._shared.export_diagnostics import (
    ExportCheck,
    ExportProfile,
    FrameMode,
    StoredFields,
)
from molop.io.codecs.writer_requirements import WriterMode


@dataclass(slots=True)
class WriterDiagnostics:
    reporting: bool = False
    needs_graph: bool = False
    profile: ExportProfile | None = None
    warnings: list[ConversionWarning] = field(default_factory=list)
    unreported: list[ConversionWarning] = field(default_factory=list)
    declared: tuple[WriterMode, ...] = ()
    modes: list[WriterMode] = field(default_factory=list)
    _record: WriterDiagnostics | None = field(default=None, repr=False)
    frame_modes: list[FrameMode] = field(default_factory=list)

    def profile_warnings(
        self,
        frames: Sequence[Any],
        indices: Sequence[int],
        options: dict[str, Any],
        metadata: tuple[ExportCheck, ...],
    ) -> tuple[ConversionWarning, ...]:
        """Honor the selected branch without changing legacy profile signatures."""
        assert self.profile is not None
        if self.frame_modes and type(self.profile) is ExportProfile:
            modes = self.frame_modes
            if len(modes) != len(frames):
                # Split exports prepare each absolute index once. Expand in
                # selection order, even for lazy sequences returning new objects.
                distinct = dict.fromkeys(indices)
                if len(modes) != len(distinct):
                    return self.profile.warnings(frames, options, metadata)
                selected = dict(zip(distinct, modes, strict=True))
                modes = [selected[i] for i in indices]
            return self.profile.warnings(frames, options, metadata, frame_modes=modes)
        return self.profile.warnings(frames, options, metadata)

    def replay(self) -> None:
        """Reapply one record's contributions in the current file's selection order."""
        for mode in self.modes:
            record_writer_mode(mode)
        if self.frame_modes and (current := _diagnostics.get()) is not None:
            current.frame_modes.extend(self.frame_modes)
        for note in self.warnings:
            warn_on_export(note, only_unreported=note in self.unreported)


_diagnostics: ContextVar[WriterDiagnostics | None] = ContextVar("writer_diagnostics", default=None)


def current_diagnostics() -> WriterDiagnostics | None:
    """Identify the current writer scope without installing one for unrelated callers."""
    return _diagnostics.get()


@contextmanager
def collect_writer_diagnostics(
    *, reuse: bool = False, reporting: bool = False
) -> Iterator[WriterDiagnostics]:
    """Keep render-time diagnostics local to this call, including nested exports."""
    if reuse and (active := _diagnostics.get()) is not None:
        yield active
        return
    current = WriterDiagnostics(reporting=reporting)
    token = _diagnostics.set(current)
    try:
        yield current
    finally:
        _diagnostics.reset(token)


@contextmanager
def record_diagnostics() -> Iterator[WriterDiagnostics]:
    """Observe one record before file-level de-duplication, including shared modes."""
    active = _diagnostics.get()
    record = WriterDiagnostics()
    if active is None:
        yield record
        return
    previous = active._record
    active._record = record
    try:
        yield record
    finally:
        active._record = previous


def declare_writer_modes(
    modes: tuple[WriterMode, ...],
    *,
    profile: ExportProfile | None = None,
    needs_graph: bool = False,
) -> None:
    """Limit diagnostics to the selected writer, including calls to shared helpers."""
    if (current := _diagnostics.get()) is not None:
        # A preferred graph codec can fail and be replaced by a coordinate
        # writer. Only the writer that produced the result belongs in the report.
        current.modes.clear()
        current.frame_modes.clear()
        current.warnings.clear()
        current.unreported.clear()
        current.profile = profile
        current.needs_graph = needs_graph
        current.declared = modes
        if len(modes) == 1:
            record_writer_mode(modes[0])


def record_writer_mode(
    mode: WriterMode, *, per_frame: bool = False, fields: tuple[str, ...] = ()
) -> None:
    """Keep distinct modes in selection order without re-reading any frame attributes."""
    current = _diagnostics.get()
    if current is not None and mode in current.declared:
        if per_frame:
            selection = FrameMode(mode.name, fields)
            current.frame_modes.append(selection)
            if current._record is not None:
                current._record.frame_modes.append(selection)
        if current._record is not None and mode not in current._record.modes:
            current._record.modes.append(mode)
        if mode not in current.modes:
            current.modes.append(mode)


def warn_on_export(note: ConversionWarning, *, only_unreported: bool = False) -> None:
    """Report what the writer actually emitted without materializing the graph twice."""
    if (current := _diagnostics.get()) is not None:
        if (record := current._record) is not None and not any(
            previous.code == note.code for previous in record.warnings
        ):
            record.warnings.append(note)
            if only_unreported:
                record.unreported.append(note)
        if any(previous.code == note.code for previous in current.warnings):
            return
        current.warnings.append(note)
        if only_unreported and current.reporting:
            current.unreported.append(note)
            return
    warnings.warn(note.message, RuntimeWarning, stacklevel=4)


@dataclass(frozen=True, slots=True)
class ExportFailure:
    code: str
    message: str
    missing: tuple[str, ...] = ()
    hint: str | None = None
    exception_type: str | None = None


class CachedWriterFailure(Exception):
    """Replay a writer's diagnostics without retaining an exception and its frames."""

    def __init__(self, failure: ExportFailure):
        super().__init__(failure.message)
        self.failure = failure


_Plan = TypeVar("_Plan")


class _CheckedResult(Generic[_Plan]):
    """Keep a local preparation out of dataclass fields, copies and serialized reports."""

    __slots__ = ("_snapshot", "_owner")
    _snapshot: _Plan | None
    _owner: Callable[[], object | None]

    def _bind_check(self, source: object, plan: _Plan | None) -> Self:
        """Finish constructing a fresh check without changing public dataclass signatures."""
        # Frozen, slotted dataclasses pickle and replace only their public fields.
        # A copy of the metadata must never carry a write plan to a different owner.
        try:
            owner: Callable[[], object | None] = weakref.ref(source)
        except TypeError:
            # Some duck-typed sources (e.g. SimpleNamespace) have no weakref slot.
            def owner() -> object | None:
                return source

        object.__setattr__(self, "_snapshot", plan)
        object.__setattr__(self, "_owner", owner)
        return self

    @property
    def _prepared(self) -> _Plan | None:
        return getattr(self, "_snapshot", None)

    def _belongs_to(self, source: object) -> bool:
        return hasattr(self, "_owner") and self._owner() is source


@dataclass(frozen=True, slots=True)
class ExportOutcome(_CheckedResult[ExportSelection]):
    """The selected frames of one input form a single export operation."""

    format: str
    file_path: str | None
    status: Literal["ready", "rendered", "written", "failed"]
    frame_indices: tuple[int, ...] = ()
    output_paths: tuple[str, ...] = ()
    warnings: tuple[ConversionWarning, ...] = ()
    failure: ExportFailure | None = None
    value: ExportValue | None = field(default=None, repr=False)
    writer_requirements: tuple[WriterMode, ...] = field(default=(), repr=False)

    @property
    def writer_modes(self) -> tuple[str, ...]:
        """Matrix row IDs selected by this writer, empty if selection never ran."""
        return tuple(mode.name for mode in self.writer_requirements)

    @property
    def ok(self) -> bool:
        return self.failure is None

    @property
    def missing(self) -> tuple[str, ...]:
        return self.failure.missing if self.failure else ()

    def to_dict(self) -> dict[str, Any]:
        """Return metadata without copying or serializing the rendered payload."""
        return {
            "format": self.format,
            "file_path": self.file_path,
            "status": self.status,
            "frame_indices": self.frame_indices,
            "writer_modes": self.writer_modes,
            "output_paths": self.output_paths,
            "warnings": [asdict(item) for item in self.warnings],
            "failure": asdict(self.failure) if self.failure else None,
        }


@dataclass(frozen=True, slots=True)
class ExportReport(_CheckedResult[PreparedBatch]):
    """One outcome per input file, in batch order."""

    outcomes: tuple[ExportOutcome, ...]

    @property
    def ok(self) -> bool:
        return all(o.ok for o in self.outcomes)

    @property
    def failures(self) -> tuple[ExportOutcome, ...]:
        return tuple(o for o in self.outcomes if not o.ok)

    @property
    def succeeded(self) -> tuple[ExportOutcome, ...]:
        return tuple(o for o in self.outcomes if o.ok)

    @property
    def outputs(self) -> dict[str, ExportValue]:
        """Rendered content for successful conversions. Checks expose only diagnostics."""
        return {
            o.file_path: o.value
            for o in self.outcomes
            if o.file_path is not None and o.value is not None and o.ok
        }

    def to_dict(self) -> dict[str, Any]:
        return {
            "summary": {
                "total": len(self.outcomes),
                "succeeded": len(self.succeeded),
                "failed": len(self.failures),
            },
            "outcomes": [o.to_dict() for o in self.outcomes],
        }


def source_geometry_hint(
    original: Any, *, observed: dict[int, str | None] | None = None, position: int = 0
) -> str | None:
    """Read the optional parser's own geometry advice without evaluating properties."""
    explain = getattr(type(original), "missing_geometry_hint", None)
    if not callable(explain):
        return None
    detail = explain(StoredFields(original))
    hint = detail if isinstance(detail, str) and detail else None
    if observed is not None:
        observed[position] = hint
    return hint


@dataclass(frozen=True, slots=True)
class GeometryHint:
    """Track only the advice contributed by a consulted frame, including no advice."""

    graph: bool
    cell_hint: str | None
    text: str | None

    def changed(self, frame: object) -> bool:
        return _source_geometry_hint(frame, self.graph, self.cell_hint) != self.text


def _source_geometry_hint(original: Any, graph: bool, cell_hint: str | None) -> str | None:
    """Use the same stored inputs for a failure and for subsequent cache checks."""
    frame = StoredFields(original)
    status = getattr(frame, "topology_reconstruction_status", None)
    if not isinstance(status, str):
        status = None
    if graph and status in {"provided", "succeeded"}:
        return None
    if not graph and not callable(getattr(type(original), "missing_geometry_hint", None)):
        return None
    atoms = getattr(frame, "atoms", None)
    if atoms is None:
        atoms = getattr(frame, "atom_symbols", None)
    coords = getattr(frame, "coords", None)
    try:
        complete = atoms is not None and coords is not None and len(atoms) == len(coords) > 0
    except (TypeError, ValueError, OverflowError):
        # A malformed column must not obscure the original writer error.
        complete = False
    if not complete:
        if detail := source_geometry_hint(original):
            return f"{detail} {cell_hint}" if cell_hint else detail
        if graph:
            return "Supply a graph or a frame with atoms and matching coordinates."
    if not graph or status not in {"failed", "suspicious_fallback"}:
        return None
    diagnostics = getattr(frame, "topology_reconstruction_diagnostics", None)
    if isinstance(diagnostics, Mapping):
        code = diagnostics.get("code")
        if isinstance(code, str) and code == "INVALID_ELECTRONIC_TARGET":
            message = diagnostics.get("message")
            detail = message if isinstance(message, str) else ""
            return f"Check the source charge and spin multiplicity. {detail}".strip()
    cell = getattr(frame, "cell", None)
    axes = getattr(StoredFields(cell), "pbc", getattr(frame, "pbc", None))
    try:
        periodic = cell is not None and axes is not None and any(axes)
    except (TypeError, ValueError):
        # The failed graph may come from a frame with unusable axes.
        return None
    if periodic:
        return (
            "Could not recover a finite molecular graph from this periodic structure. "
            "Select a complete molecule with bonds or use a periodic format."
        )
    return None


def _missing_hint(
    exc: MissingExportData,
    frames: Sequence[Any],
    observed: dict[int, GeometryHint] | None = None,
) -> str | None:
    """Only frames through the first applicable hint can change the diagnosis."""
    graph = "graph" in exc.fields
    if not graph and "coords" not in exc.fields:
        return exc.hint
    cell_hint = exc.hint if "cell" in exc.fields else None
    for position, original in enumerate(frames):
        text = _source_geometry_hint(original, graph, cell_hint)
        if observed is not None:
            observed[position] = GeometryHint(graph, cell_hint, text)
        if text is not None:
            return text
    return exc.hint


def export_failure(
    exc: Exception,
    *,
    frames: Sequence[Any] = (),
    geometry_hints: dict[int, GeometryHint] | None = None,
) -> ExportFailure:
    """Record the original failure without keeping an exception or traceback alive."""
    if isinstance(exc, CachedWriterFailure):
        return exc.failure
    name = type(exc).__name__
    if isinstance(exc, MissingExportData):
        hint = _missing_hint(exc, frames, geometry_hints)
        return ExportFailure("missing_data", str(exc), exc.fields, hint, name)
    if isinstance(exc, UnsupportedFormatError):
        code = "unsupported_format"
    elif isinstance(exc, MissingOptionalDependencyError):
        code = "missing_dependency"
    elif isinstance(exc, FileExistsError):
        code = "output_conflict"
    elif isinstance(exc, OSError):
        code = "output_error"
    elif isinstance(exc, IndexError):
        code = "invalid_frame"
    else:
        code = "writer_error"
    return ExportFailure(code, str(exc), exception_type=name)


def export_warnings(
    target: str, frames: Sequence[Any], options: dict[str, Any]
) -> tuple[ConversionWarning, ...]:
    """Inspect a registered writer outside a render, without reading lazy frame properties."""
    from molop.io.codec_registry import default_registry

    try:
        writer = default_registry.resolve_writer(target)
    except (UnsupportedFormatError, MissingOptionalDependencyError):
        return ()
    profile: ExportProfile | None = getattr(writer, "export_profile", None)
    return profile.warnings(frames, options, default_registry.export_metadata) if profile else ()
