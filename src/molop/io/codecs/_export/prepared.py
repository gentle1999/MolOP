"""Execute plans for direct exports and retain reusable results for explicit checks."""

from __future__ import annotations

import os
import warnings
from collections.abc import Callable, Iterable, Iterator
from contextlib import contextmanager
from contextvars import ContextVar
from copy import deepcopy
from dataclasses import dataclass, field, replace
from functools import wraps
from pathlib import Path
from threading import RLock
from typing import TYPE_CHECKING, Any, NoReturn, TypeVar, cast

import numpy as np
from joblib.parallel import get_active_backend

from molop.config import molopconfig
from molop.io._output_paths import PreparedPaths, check_prepared_paths, write_rendered_files
from molop.io.codec_exceptions import (
    ConversionError,
    MissingExportData,
    MissingOptionalDependencyError,
    UnsupportedFormatError,
)
from molop.utils._worker_memory import WorkerCall
from molop.utils.progressbar import (
    NativeReconstructionConcurrencyError,
    is_loky_worker,
    parallel_map,
)

from ...codec_types import (
    ConversionWarning,
    ExportValue,
    FileBundle,
    WriterDomain,
    WriterPlan,
    boolean_option,
)


if TYPE_CHECKING:
    from molop.io.codecs._export.records import ExportRecord, RenderedRecord
    from molop.io.codecs._export.refresh import ExportDependencies, ExportSelection
    from molop.io.codecs._shared.export_diagnostics import ExportProfile
    from molop.io.codecs.writer_requirements import WriterMode
    from molop.io.export_report import ExportFailure, ExportOutcome


_Output = TypeVar("_Output", bound=ExportValue)
_Method = TypeVar("_Method", bound=Callable[..., object])


def accepts_check(result_type: type, reuse: Callable[..., object]) -> Callable[[_Method], _Method]:
    """Dispatch before Python fills in the defaults of the string-based API.

    An explicit frame=-1 or embed_in_one_file=True would otherwise silently
    look like an omitted argument when reusing a different selection.
    """

    def decorate(method: _Method) -> _Method:
        @wraps(method)
        def dispatch(self: object, format: object, *args: Any, **kwargs: Any) -> object:
            if isinstance(format, result_type):
                return reuse(self, format, *args, **kwargs)
            return method(self, format, *args, **kwargs)

        return cast(_Method, dispatch)

    return decorate


@dataclass(frozen=True, slots=True)
class BatchPreparation:
    """Select a reusable plan, CLI diagnostics or a one-shot batch conversion."""

    retain: bool = True
    immediate: bool = False
    reporting: bool = True
    process_workers: bool = False

    @property
    def reusable(self) -> bool:
        return self.retain and not self.immediate


_LOCAL_EXPORT = BatchPreparation()
_DIRECT_EXPORT = BatchPreparation(immediate=True)


@dataclass(slots=True)
class _WriterInputs:
    settings: BatchPreparation
    dependencies: ExportDependencies | None = None
    in_process: bool = False


_writer_preparation: ContextVar[_WriterInputs | None] = ContextVar(
    "writer_preparation", default=None
)


@contextmanager
def writer_preparation(
    settings: BatchPreparation = _LOCAL_EXPORT, dependencies: ExportDependencies | None = None
) -> Iterator[_WriterInputs]:
    """Keep input ownership decisions local to this selection, including nested checks."""
    inputs = _WriterInputs(settings, dependencies)
    token = _writer_preparation.set(inputs)
    try:
        yield inputs
    finally:
        _writer_preparation.reset(token)


def observe_writer_dependencies(
    modes: tuple[WriterMode, ...], profile: ExportProfile | None
) -> None:
    """Observe the input declarations of each writer reached by this request."""
    inputs = _writer_preparation.get()
    if inputs is not None and inputs.dependencies is not None:
        inputs.dependencies.observe(modes, profile)


def resolve_input_path(path: Path) -> Path:
    """Use the original working directory when a writer reopens a relative input."""
    inputs = _writer_preparation.get()
    if path.is_absolute() or inputs is None or inputs.dependencies is None:
        return path
    dependencies = inputs.dependencies
    if dependencies.input_base is None:
        dependencies.input_base = Path.cwd()
    return dependencies.input_base / path


def matches_checked_input(path: Path, stamp: tuple[int, ...]) -> bool:
    """An unrelated frame edit must not silently rebind an external dataset."""
    inputs = _writer_preparation.get()
    if inputs is None or inputs.dependencies is None:
        return True
    return inputs.dependencies.input_stamps.setdefault(path, stamp) == stamp


def require_in_process() -> None:
    """Keep the current selection in this process if any record requires it."""
    inputs = _writer_preparation.get()
    if inputs is not None:
        inputs.in_process = True


@contextmanager
def record_inputs() -> Iterator[_WriterInputs]:
    """Track which individual record needs local execution when plans are combined."""
    parent = _writer_preparation.get()
    with writer_preparation(
        parent.settings if parent else _LOCAL_EXPORT, parent.dependencies if parent else None
    ) as inputs:
        yield inputs
    if inputs.in_process:
        require_in_process()


def note_array_view(value: object) -> None:
    """Keep mapped views local when reopening their file could change the data.

    Joblib transmits a memory map by filename, lowest byte offset and the
    backing array's order. A reversed slice starts above that offset, a
    transpose may need a different order, and private edits live only here.
    """
    inputs = _writer_preparation.get()
    if inputs is None or inputs.in_process or not isinstance(value, np.ndarray):
        return
    base = value
    while isinstance(base.base, np.ndarray):
        base = base.base
    if not isinstance(base, np.memmap):
        return
    order = "F" if base.ndim > 1 and base.flags.f_contiguous else "C"
    if (
        base.mode == "c"
        or not base.filename
        or any(stride < 0 for stride in value.strides)
        or (value.flags.forc and not value.flags[order])
    ):
        inputs.in_process = True


def immediately_rendering() -> bool:
    inputs = _writer_preparation.get()
    return inputs is not None and inputs.settings.immediate


def sending_to_worker() -> bool:
    """A one-shot process task should carry selected fields, never a full live frame."""
    inputs = _writer_preparation.get()
    return inputs is not None and inputs.settings.process_workers


def uses_process_workers(n_jobs: int) -> bool:
    return n_jobs > 1 and not getattr(get_active_backend()[0], "uses_threads", False)


_batch_preparation: ContextVar[BatchPreparation] = ContextVar(
    "batch_preparation", default=_LOCAL_EXPORT
)


@contextmanager
def batch_export_context(
    *, retain: bool, immediate: bool = False, reporting: bool = True, process_workers: bool = False
) -> Iterator[None]:
    """Scope batch preparation to the current operation, including serial workers."""
    token = _batch_preparation.set(BatchPreparation(retain, immediate, reporting, process_workers))
    try:
        yield
    finally:
        _batch_preparation.reset(token)


def take_batch_preparation() -> BatchPreparation:
    """Pass the context to one operation. Nested exports inside a plugin start afresh."""
    current = _batch_preparation.get()
    if current is not _LOCAL_EXPORT:
        _batch_preparation.set(_LOCAL_EXPORT)
    return current


def prepare_disk_payload(data: str | bytes) -> str | bytes:
    """Share ASCII text with the report and validate other encodings before staging."""
    # Exact ASCII strings cannot fail UTF-8 encoding. String subclasses and
    # unpaired surrogates must still report errors against the individual input.
    if isinstance(data, bytes) or (type(data) is str and data.isascii()):
        return data
    return data.encode("utf-8")


def _pending_graphs(works: Iterable[WriterPlan[ExportValue]]) -> list[Any]:
    """Exclude existing diagnostics and empty geometries after all guards have run."""
    return [
        frame
        for work in works
        for frame in work.resolved_graphs()
        if frame.topology_reconstruction_status is None and frame.atoms and len(frame.coords)
    ]


def _prewarm(frames: list[Any], n_jobs: int | None = None) -> bool:
    """Prewarm only the geometry actually chosen by the writer."""
    if not frames or not molopconfig.prewarm_topologies or is_loky_worker():
        return False
    from molop.io.base_models.Molecule import reconstruct_topologies_batch

    reconstruct_topologies_batch(
        frames,
        max_workers=molopconfig.set_molgr_n_jobs(n_jobs) if n_jobs is not None else None,
        retain_results=False,
    )
    return True


def render_immediately(work: WriterPlan[_Output], domain: WriterDomain) -> _Output:
    """Execute an unretained plan without wrapping errors or caching the output."""
    for guard in work.before_graph:
        guard()
    if domain == "file":
        _prewarm(_pending_graphs((work,)))
    return work.render()


def validate_output(value: ExportValue, *, expected: int, needs_graph: bool) -> None:
    """Only a completed render can establish its record count and nonempty content."""
    records = value if isinstance(value, list) else [value]
    if not records or not all(
        isinstance(b, FileBundle) or (isinstance(b, str) and b and not b.isspace()) for b in records
    ):
        if needs_graph:
            raise MissingExportData(
                "A molecular graph could not be recovered for the selected frames.",
                "graph",
                hint="Inspect topology_reconstruction_diagnostics or supply a structure with bonds.",
            )
        raise ValueError("Writer returned empty output")
    if len(records) != expected:
        raise ValueError(f"Expected {expected} outputs, got {len(records)}")


@dataclass(frozen=True, slots=True, repr=False)
class _Rendered:
    value: ExportValue | None = None
    failure: ExportFailure | None = None
    warnings: tuple[ConversionWarning, ...] = ()
    unreported: tuple[ConversionWarning, ...] = ()
    modes: tuple[WriterMode, ...] = ()
    try_fallback: bool = False
    parts: tuple[RenderedRecord[Any] | None, ...] = ()


@dataclass(frozen=True, slots=True, repr=False)
class _RenderTask:
    """The worker receives just the bound writer and its selected inputs."""

    work: WriterPlan[ExportValue]
    domain: WriterDomain
    expected: int | None
    needs_graph: bool
    declared: tuple[WriterMode, ...]
    modes: tuple[WriterMode, ...]
    warnings: tuple[ConversionWarning, ...]
    records: tuple[ExportRecord[Any, Any], ...] = ()

    def failed(self, exc: Exception) -> _Rendered:
        from molop.io.export_report import export_failure

        try_fallback = isinstance(exc, ConversionError)
        frames = tuple(self.work.resolved_graphs())
        if not isinstance(exc, (OSError, TypeError, MissingExportData)) and any(
            getattr(frame, "topology_reconstruction_status", None)
            in {"failed", "suspicious_fallback"}
            for frame in frames
        ):
            exc = MissingExportData(
                str(exc), "graph", hint="Inspect topology_reconstruction_diagnostics."
            )
        return _Rendered(
            failure=export_failure(exc, frames=frames),
            try_fallback=try_fallback,
            parts=tuple(record.result for record in self.records),
        )


def _render(task: _RenderTask) -> _Rendered:
    from molop.io.export_report import collect_writer_diagnostics

    try:
        with collect_writer_diagnostics(reporting=True) as diagnostics:
            diagnostics.declared = task.declared
            diagnostics.needs_graph = task.needs_graph
            diagnostics.modes.extend(task.modes)
            diagnostics.warnings.extend(task.warnings)
            value = task.work.render()
            if task.domain == "frame" and not isinstance(value, (str, FileBundle)):
                raise TypeError("Frame format transform expected str or FileBundle output")
            # Direct split output in memory keeps the legacy empty record
            # for an unrecoverable graph. Reports and disk writes reject it.
            if task.expected is not None:
                validate_output(
                    value,
                    expected=task.expected,
                    needs_graph=task.needs_graph,
                )
            return _Rendered(
                value=value,
                warnings=tuple(diagnostics.warnings),
                unreported=tuple(diagnostics.unreported),
                modes=tuple(diagnostics.modes),
                parts=tuple(record.result for record in task.records),
            )
    except NativeReconstructionConcurrencyError:
        raise
    except Exception as exc:
        return task.failed(exc)


@dataclass(slots=True, repr=False)
class PreparedExport:
    """Borrow selected inputs until execution, then retain only the output or failure."""

    domain: WriterDomain
    destination: PreparedPaths | None
    _task: _RenderTask | None
    _unreported: tuple[ConversionWarning, ...]
    _reusable: bool = True
    _result: _Rendered | None = None
    _files: tuple[tuple[str, str | bytes], ...] = ()
    _split: bool = False
    fallback: ExportOutcome | None = None
    _selected: ExportOutcome | None = None

    @classmethod
    def capture(
        cls,
        domain: WriterDomain,
        work: WriterPlan[ExportValue],
        destination: PreparedPaths | None,
        *,
        expected: int | None,
        needs_graph: bool,
        declared: tuple[WriterMode, ...],
        modes: tuple[WriterMode, ...],
        warnings: tuple[ConversionWarning, ...],
        unreported: list[ConversionWarning],
        reusable: bool = True,
        records: tuple[ExportRecord[Any, Any], ...] = (),
    ) -> PreparedExport:
        task = _RenderTask(work, domain, expected, needs_graph, declared, modes, warnings, records)
        return cls(domain, destination, task, tuple(unreported), reusable)

    def finish(self, result: _Rendered) -> None:
        """Bind outputs and retain a single immutable payload for each text file."""
        try:
            if result.parts and self._task is not None:
                for record, part in zip(self._task.records, result.parts, strict=True):
                    if part is not None and record.result is None:
                        record.remember(part)
                result = replace(result, parts=())
            value = result.value
            if value is not None:
                records = value if isinstance(value, list) else [value]
                self._split = isinstance(value, list)
                if self.destination is not None:
                    self.destination = self.destination.bind_records(records)
                    self._files = tuple(
                        (path, prepare_disk_payload(data))
                        for path, data in self.destination.files(records)
                    )
                if self._reusable:
                    # A one-shot batch hands its original records back to the caller.
                    # A reusable check keeps a private copy or just the disk payload.
                    if self._files and isinstance(records[0], str):
                        result = replace(result, value=None)
                    elif not isinstance(value, str):
                        result = replace(result, value=deepcopy(value))
            self._result = result
        except Exception as exc:
            from molop.io.export_report import export_failure

            self._result = _Rendered(failure=export_failure(exc))
        self._task = None

    def select_fallback(self) -> bool:
        """Use only the prepared fallback when a preferred graph plugin declines."""
        fallback = self.fallback
        self.fallback = None
        if fallback is None or self._result is None or not self._result.try_fallback:
            return False
        # Keep just the fallback's metadata. A later failure must also name
        # that writer and its destination, without retaining the second plan.
        self._selected = replace(fallback)
        alternate = fallback._prepared.work if fallback._prepared is not None else None
        if alternate is None:
            self._result = _Rendered(failure=fallback.failure)
            return False
        self._task = alternate._task
        self._unreported = alternate._unreported
        self.destination = alternate.destination
        self._result = None
        return True

    def selected(self, checked: ExportOutcome) -> ExportOutcome:
        """Keep the attempted writer and any render failure across later disk errors."""
        checked = self._selected if self._selected is not None else checked
        if self._result is not None and self._result.failure is not None:
            return replace(checked, status="failed", failure=self._result.failure, warnings=())
        return checked

    def outcome(self, checked: ExportOutcome, disk: bool) -> ExportOutcome:
        """Return an independent copy of mutable records and the diagnostics for this run."""
        result = self._result
        if result is None:
            raise RuntimeError("The export plan has not been executed")
        checked = self.selected(checked)
        if result.failure is not None:
            return checked
        if result.value is not None:
            value = result.value
            if self._reusable and not isinstance(value, str):
                value = deepcopy(value)
        else:
            texts = [
                data if isinstance(data, str) else data.decode("utf-8") for _, data in self._files
            ]
            value = texts if self._split else texts[0]
        return replace(
            checked,
            status="written" if disk else "rendered",
            output_paths=self.destination.paths if disk and self.destination is not None else (),
            warnings=result.warnings,
            writer_requirements=result.modes,
            value=value,
        )

    def files(self) -> tuple[tuple[str, str | bytes], ...]:
        return self._files

    def warn_unreported(self) -> None:
        """Replay only warnings suppressed when the writer was collecting a report."""
        notes = self._unreported + (self._result.unreported if self._result is not None else ())
        for note in {note.code: note for note in notes}.values():
            warnings.warn(note.message, RuntimeWarning, stacklevel=4)


def execute_plans(plans: list[PreparedExport], *, n_jobs: int | None = None) -> None:
    """Execute unfinished plans under the owning operation's lock, in input order."""
    _execute_pending(plans, n_jobs)
    fallback = [plan for plan in plans if plan.select_fallback()]
    if fallback:
        _execute_pending(fallback, n_jobs)


def _execute_pending(plans: list[PreparedExport], n_jobs: int | None) -> None:
    pending: list[PreparedExport] = []
    tasks: list[_RenderTask] = []
    for plan in plans:
        task = plan._task
        if task is None:
            continue
        try:
            for guard in task.work.before_graph:
                guard()
        except NativeReconstructionConcurrencyError:
            raise
        except Exception as exc:
            plan.finish(task.failed(exc))
            continue
        pending.append(plan)
        tasks.append(task)
    if not tasks:
        return
    frames = _pending_graphs(task.work for task in tasks if task.domain == "file")
    warmed = _prewarm(frames, n_jobs)
    resolve = molopconfig.set_molgr_n_jobs if frames else molopconfig.set_n_jobs
    jobs = 1 if n_jobs is None else resolve(n_jobs, task_count=len(tasks))
    # Native reconstruction is serialized within each process. Parallel
    # workers may infer independently, but a thread pool shares the native guard.
    shared = bool(frames) and not warmed and getattr(get_active_backend()[0], "uses_threads", False)
    local = [task.work.in_process or (bool(task.work.graph_frames) and shared) for task in tasks]
    if any(local):
        for plan, task, required in zip(pending, tasks, local, strict=True):
            if required:
                plan.finish(_render(task))
        pending = [plan for plan in pending if plan._task is not None]
        tasks = [task for task, required in zip(tasks, local, strict=True) if not required]
    results: Iterable[_Rendered]
    if n_jobs is None or not tasks:
        results = map(_render, tasks)
    else:
        results = parallel_map(
            WorkerCall(_render) if jobs > 1 else _render,
            tasks,
            n_jobs=jobs,
            total=len(tasks),
            return_results=True,
            desc="MolOP rendering prepared exports",
            disable=not molopconfig.show_progress_bar,
            max_nbytes=molopconfig.parallel_max_size,
        )
    for plan, result in zip(pending, results, strict=True):
        plan.finish(result)


@dataclass(frozen=True, slots=True, repr=False)
class PreparedBatch:
    """Bind the ordered file plans to one batch and one execution lock."""

    _sources: tuple[str, ...]
    plans: tuple[ExportSelection | None, ...]
    inputs: tuple[str, ...]
    embed: bool
    disk: bool
    blocked: bool
    n_jobs: int
    lock: RLock = field(default_factory=RLock)

    @classmethod
    def capture(
        cls,
        source: object,
        *,
        plans: tuple[ExportSelection | None, ...],
        inputs: tuple[str, ...],
        embed: bool,
        disk: bool,
        blocked: bool = False,
        n_jobs: int = -1,
    ) -> PreparedBatch:
        return cls(
            tuple(getattr(source, "file_paths", ())),
            plans,
            inputs,
            embed,
            disk,
            blocked,
            n_jobs,
        )

    def matches(self, source: object) -> bool:
        return self._sources == tuple(getattr(source, "file_paths", ()))


def raise_export_failure(failure: ExportFailure) -> NoReturn:
    """Surface a failed check without retaining exceptions, tracebacks or source data."""
    if failure.code == "missing_data":
        raise MissingExportData(failure.message, *failure.missing, hint=failure.hint)
    error_types: tuple[type[Exception], ...] = (
        TypeError,
        ValueError,
        RuntimeError,
        FloatingPointError,
        OverflowError,
        IndexError,
        OSError,
        FileExistsError,
        FileNotFoundError,
        PermissionError,
        NotADirectoryError,
        IsADirectoryError,
        ImportError,
        UnsupportedFormatError,
        MissingOptionalDependencyError,
    )
    for error in error_types:
        if error.__name__ == failure.exception_type:
            raise error(failure.message)
    raise ConversionError(failure.message)


def reuse_export(
    domain: WriterDomain,
    source: object,
    checked: ExportOutcome,
    /,
    *args: Any,
    write_to_disk: bool = False,
    return_report: bool = False,
    **options: Any,
) -> ExportValue | ExportOutcome:
    """Run the checked selection on demand, reusing any result already produced."""
    report = boolean_option(return_report, "return_report")
    plan = None
    try:
        write_to_disk = boolean_option(write_to_disk, "write_to_disk")
        if args or options:
            raise ValueError(
                "A prepared export already fixes the frames, destination and writer options. "
                "Pass them to check_export instead."
            )
        if not checked._belongs_to(source):
            raise ValueError("Expected an original check_export result for this source")
        selection = checked._prepared
        if selection is None:
            raise ValueError("Expected an original check_export result for a prepared export")
        if selection.domain != domain:
            raise ValueError("This export was prepared for a different source")
        with selection.lock:
            checked = selection.current(source, checked)
            if checked.failure is not None:
                if report:
                    return checked
                raise_export_failure(checked.failure)
            plan = selection.work
            if plan is None or checked.status != "ready":
                raise ValueError("Expected a prepared export. Call check_export again.")
            moved: tuple[str, ...] = ()
            if write_to_disk:
                if plan.destination is None:
                    raise ValueError(
                        "Prepare the output path with check_export before writing to disk"
                    )
                current = getattr(source, "file_path", None)
                moved = (os.fspath(current),) if current and current != checked.file_path else ()
                check_prepared_paths((plan.destination,), extra_inputs=moved)
            execute_plans([plan])
            outcome = plan.outcome(checked, write_to_disk)
            if outcome.failure is not None:
                if report:
                    return outcome
                raise_export_failure(outcome.failure)
            if not report:
                plan.warn_unreported()
            if write_to_disk and plan.destination is not None:
                # Expensive field evaluation may outlive the original path check.
                check_prepared_paths((plan.destination,), extra_inputs=moved)
                write_rendered_files(plan.files())
            if report:
                return outcome
            assert outcome.value is not None
            return outcome.value
    except NativeReconstructionConcurrencyError:
        raise
    except Exception as exc:
        if not report:
            raise
        from molop.io.export_report import export_failure

        if plan is not None:
            checked = plan.selected(checked)
        return replace(checked, status="failed", failure=export_failure(exc), value=None)
