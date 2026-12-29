"""Execution boundaries for MolOP's Python and native workloads.

This module owns process identity checks, joblib/loky lifecycle tracking, and
the mutual exclusion boundary around MolGR reconstruction.  Progress rendering
imports these helpers for compatibility, but does not own their state.
"""

from __future__ import annotations

import multiprocessing
import os
import threading
import weakref
from collections.abc import Callable, Generator, Iterable
from contextlib import contextmanager, nullcontext, suppress
from dataclasses import dataclass, field
from typing import Any, cast

from joblib import Parallel as JoblibParallel
from joblib.externals import loky
from joblib.parallel import BACKENDS, LokyBackend
from molgr.process_guard import ensure_current_process


DEFAULT_JOBLIB_BACKEND = "loky"

_parallel_state = threading.Condition()
_active_loky_threads: dict[int, int] = {}
_owned_loky_executor: weakref.ReferenceType[Any] | None = None
_native_reconstruction_active = False
_native_reconstruction_owner: int | None = None


class NativeReconstructionConcurrencyError(RuntimeError):
    """Raised when native reconstruction would overlap unsafe parallel work."""


def is_loky_worker() -> bool:
    """Return whether the current process is a joblib child worker."""

    process = multiprocessing.current_process()
    return process.name != "MainProcess" and (
        bool(getattr(process, "_identity", ()))
        or process.name.startswith(("LokyProcess", "ForkPoolWorker", "SpawnPoolWorker"))
    )


def _reusable_loky_executor() -> Any | None:
    """Return loky's current reusable executor when joblib exposes one."""

    return getattr(loky.reusable_executor, "_executor", None)


@dataclass
class _BatchPool:
    """An owned executor and the unused registrations of completed calls."""

    owner: weakref.ReferenceType[Any]
    configuration: tuple[Any, ...]
    unused_contexts: list[str] = field(default_factory=list)

    def acquire(self, n_jobs: int) -> Any | None:
        pool = self.owner()
        flags = getattr(pool, "_flags", None)
        if (
            pool is None
            or self.owner is not _owned_loky_executor
            or pool is not _reusable_loky_executor()
            or getattr(flags, "shutdown", True)
            or getattr(flags, "broken", True)
        ):
            return None
        if getattr(pool, "_max_workers", None) != n_jobs:
            # Loky can resize an idle pool without replacing its mapping manager.
            # Its worker environment must still match, including thread limits.
            resize = getattr(pool, "_resize", None)
            if (
                not callable(resize)
                or getattr(pool, "queue_size", 0) < n_jobs
                or getattr(pool, "_pending_work_items", True)
            ):
                return None
            resize(n_jobs)
        return pool


_batch_pool: _BatchPool | None = None
_STANDARD_OPTIONS = {
    "temp_folder",
    "max_nbytes",
    "mmap_mode",
    "prefer",
    "require",
    "verbose",
    "context",
}


class _BatchBackend(LokyBackend):
    """Avoid joblib allocating a discarded temporary manager on each warm call.

    Each backend still belongs to a single Parallel invocation. Joblib handles
    dispatch, cancellation, mapping lifetime and shutdown as usual. External
    executors, nested jobs and nonstandard configurations use its normal setup.
    """

    _configuration: tuple[Any, ...] | None = None

    def configure(self, n_jobs: int = 1, parallel: Any = None, *args: Any, **kwargs: Any) -> int:
        self._configuration = None
        lock = getattr(loky.reusable_executor, "_executor_lock", None)
        if (
            lock is None
            or n_jobs <= 1
            or self.nesting_level
            or args
            or kwargs.keys() != _STANDARD_OPTIONS
        ):
            return super().configure(n_jobs, parallel, *args, **kwargs)

        self._configuration = (
            os.getpid(),
            self._prepare_worker_env(n_jobs),
            os.getenv("JOBLIB_TEMP_FOLDER"),
            kwargs,
        )
        with lock:
            cached = _batch_pool
            if (
                cached is not None
                and cached.configuration == self._configuration
                and self.effective_n_jobs(n_jobs) == n_jobs
            ):
                pool = cached.acquire(n_jobs)
                if pool is not None:
                    self.parallel = parallel
                    self._workers = pool
                    # Each overlapping caller must own a distinct context until
                    # its result stream and mapping cleanup are both complete.
                    if cached.unused_contexts:
                        parallel._id = cached.unused_contexts.pop()
                    pool._temp_folder_manager.register_new_context(parallel._id)
                    return n_jobs
        return super().configure(n_jobs=n_jobs, parallel=parallel, **kwargs)

    def terminate(self) -> None:
        global _batch_pool
        pool = self._workers
        owner = _owned_loky_executor
        manager = getattr(pool, "_temp_folder_manager", None)
        lock = getattr(loky.reusable_executor, "_executor_lock", None)
        if (
            lock is None
            or self._configuration is None
            or owner is None
            or owner() is not pool
            or not callable(getattr(manager, "register_new_context", None))
        ):
            super().terminate()
            return

        # Joblib creates an empty placeholder in shared memory but defers it
        # on disk. Give both the same lazy lifetime. rmdir is atomic and will
        # never remove a mapping. Joblib still releases all real payloads.
        context = self.parallel._id
        path = getattr(manager, "_cached_temp_folders", {}).get(context)
        unused = None
        if path:
            with suppress(OSError, RuntimeError):
                if os.path.exists(path):
                    os.rmdir(path)
                unused = context
        super().terminate()
        with lock:
            if owner is not _owned_loky_executor or pool is not _reusable_loky_executor():
                return
            if (
                _batch_pool is None
                or _batch_pool.owner is not owner
                or _batch_pool.configuration != self._configuration
            ):
                _batch_pool = _BatchPool(owner, self._configuration)
            if unused is not None:
                _batch_pool.unused_contexts.append(unused)


class BatchParallel(JoblibParallel):
    """Keep the owned-pool optimization local to MolOP's joblib calls."""

    def __init__(self, *args: Any, **kwargs: Any):
        if (
            kwargs.get("backend") == DEFAULT_JOBLIB_BACKEND
            and BACKENDS.get(DEFAULT_JOBLIB_BACKEND) is LokyBackend
        ):
            kwargs["backend"] = _BatchBackend()
        super().__init__(*args, **kwargs)


def _release_closed_pool(executor: Any) -> None:
    """Retire only empty registrations of our own fully stopped executor."""
    if (
        _owned_loky_executor is None
        or _owned_loky_executor() is not executor
        or not getattr(getattr(executor, "_flags", None), "shutdown", False)
    ):
        return
    manager = getattr(executor, "_temp_folder_manager", None)
    clean = getattr(manager, "_clean_temporary_resources", None)
    if not callable(clean):
        return
    for key, path in list(getattr(manager, "_cached_temp_folders", {}).items()):
        # An audit hook or an unsupported joblib cleanup signature must not
        # conceal a failed task or prevent the ownership handover.
        with suppress(OSError, RuntimeError, TypeError):
            # On disk an unused folder is only registered. Joblib skips its
            # exit callback cleanup unless the folder actually exists.
            if not os.path.exists(path):
                os.mkdir(path, mode=0o700)
            if not os.path.islink(path) and not os.listdir(path):
                clean(context_id=key)


def _shutdown_reusable_loky_executor() -> None:
    """Drain and discard an idle reusable executor owned by MolOP.

    A reusable executor created by another library is never closed here.  A
    pool with pending work is rejected because native reconstruction cannot
    safely overlap it, regardless of ownership.
    """

    global _owned_loky_executor, _batch_pool
    reusable_executor = loky.reusable_executor
    if not hasattr(reusable_executor, "_executor_lock") or not hasattr(
        reusable_executor, "_executor"
    ):
        raise NativeReconstructionConcurrencyError(
            "Cannot verify joblib/loky executor state before MolGR native "
            "reconstruction; this joblib version is unsupported by the native guard."
        )
    executor_lock = cast(Any, reusable_executor._executor_lock)
    if executor_lock is None:
        raise NativeReconstructionConcurrencyError(
            "Cannot verify joblib/loky executor state before MolGR native "
            "reconstruction; this joblib version is unsupported by the native guard."
        )
    with cast(Any, executor_lock):
        executor = cast(Any, reusable_executor._executor)
        if executor is None:
            return
        missing = object()
        pending_work = getattr(executor, "_pending_work_items", missing)
        running_work = getattr(executor, "_running_work_items", missing)
        shutdown = getattr(executor, "shutdown", None)
        if pending_work is missing or running_work is missing or not callable(shutdown):
            raise NativeReconstructionConcurrencyError(
                "Cannot verify joblib/loky executor state before MolGR native "
                "reconstruction; this joblib version is unsupported by the native guard."
            )
        if pending_work or running_work:
            raise NativeReconstructionConcurrencyError(
                "MolGR topology reconstruction cannot start while an external "
                "joblib/loky task is still running; consume or close that "
                "parallel result before prewarming topologies."
            )
        if _owned_loky_executor is None or _owned_loky_executor() is not executor:
            return
        shutdown(wait=True, kill_workers=False)
        _release_closed_pool(executor)
        if getattr(reusable_executor, "_executor", None) is executor:
            reusable_executor._executor = None
            reusable_executor._executor_kwargs = None
        _owned_loky_executor = None
        _batch_pool = None


def _reject_active_child_processes() -> None:
    """Reject unsafe unmanaged children at the native boundary."""

    try:
        children = multiprocessing.active_children()
    except Exception as exc:
        raise NativeReconstructionConcurrencyError(
            "Cannot verify child-process state before MolGR native reconstruction."
        ) from exc
    unsafe_children = [
        child
        for child in children
        if not getattr(child, "name", "").startswith("LokyProcess-")
        and getattr(child, "_start_method", None) not in {"spawn", "forkserver"}
    ]
    if unsafe_children:
        names = ", ".join(
            f"{getattr(child, 'name', type(child).__name__)}" for child in unsafe_children[:4]
        )
        suffix = "..." if len(unsafe_children) > 4 else ""
        raise NativeReconstructionConcurrencyError(
            "MolGR topology reconstruction cannot start while unmanaged child "
            f"processes are active ({names}{suffix}); join or close them first."
        )


@contextmanager
def loky_parallel_guard() -> Generator[None, None, None]:
    """Serialize MolOP loky work against native reconstruction."""

    thread_id = threading.get_ident()
    with _parallel_state:
        if _native_reconstruction_active:
            if _native_reconstruction_owner == thread_id:
                message = (
                    "joblib parallel execution cannot start from inside the MolGR native "
                    "reconstruction guard."
                )
            else:
                message = (
                    "joblib parallel execution cannot start while the MolGR native "
                    "reconstruction guard is active; prewarm before starting parallel work."
                )
            raise NativeReconstructionConcurrencyError(message)
        _active_loky_threads[thread_id] = _active_loky_threads.get(thread_id, 0) + 1
    try:
        yield
    finally:
        with _parallel_state:
            remaining = _active_loky_threads.get(thread_id, 1) - 1
            if remaining > 0:
                _active_loky_threads[thread_id] = remaining
            else:
                _active_loky_threads.pop(thread_id, None)
            _parallel_state.notify_all()


@contextmanager
def managed_parallel_results(parallel: Any, tasks: Iterable[Any]) -> Generator[Any, None, None]:
    """Keep iteration, cancellation and backend cleanup inside one parallel guard."""

    global _owned_loky_executor
    with loky_parallel_guard():
        previous = _reusable_loky_executor()
        context = (
            parallel if callable(getattr(parallel, "__enter__", None)) else nullcontext(parallel)
        )
        with context as executor:
            try:
                results = executor(tasks)
                if results is None:
                    raise ValueError("The parallel map returned None.")
                # Joblib cancels unfinished tasks on generator.close(). If the
                # backend exits first, a stopped pool can retain running IDs
                # and block the next native reconstruction indefinitely.
                close = getattr(results, "close", None)
                try:
                    yield results
                except BaseException:
                    # A joblib cancellation warning promoted to an error must
                    # not replace the original failure (e.g. BatchParseError).
                    if callable(close):
                        with suppress(Exception):
                            close()
                    raise
                else:
                    if callable(close):
                        close()
            finally:
                # A callback or consumer of a lazy generator may start its own
                # pool. Only claim a newly created executor attached to this
                # backend. joblib clears _workers on exit and can replace a
                # failed pool during the call.
                workers = getattr(getattr(executor, "_backend", None), "_workers", None)
                if workers is not None and workers is not previous:
                    # Concurrent callers can both observe the same replacement.
                    # Retire the old pool only once, under loky's replacement lock.
                    lock = getattr(loky.reusable_executor, "_executor_lock", None)
                    with lock if lock is not None else _parallel_state:
                        if workers is _reusable_loky_executor():
                            _release_closed_pool(previous)
                            _owned_loky_executor = weakref.ref(workers)


@contextmanager
def native_reconstruction_guard(
    *,
    process_validator: Callable[[str], None] | None = None,
) -> Generator[None, None, None]:
    """Acquire the process-wide native reconstruction boundary."""

    validator = process_validator or ensure_current_process
    try:
        validator("MolOP native reconstruction")
    except RuntimeError as exc:
        raise NativeReconstructionConcurrencyError(str(exc)) from exc

    global _native_reconstruction_active, _native_reconstruction_owner
    thread_id = threading.get_ident()
    with _parallel_state:
        if _active_loky_threads:
            raise NativeReconstructionConcurrencyError(
                "MolGR topology reconstruction cannot start while a MolOP-managed "
                "joblib task or result generator is active. Prewarm topologies before "
                "starting parallel execution."
            )
        if _native_reconstruction_active:
            if _native_reconstruction_owner == thread_id:
                message = "MolGR topology reconstruction guard cannot be re-entered."
            else:
                message = (
                    "MolGR topology reconstruction guard is already active in another "
                    "call; concurrent native reconstruction is not supported."
                )
            raise NativeReconstructionConcurrencyError(message)
        _native_reconstruction_active = True
        _native_reconstruction_owner = thread_id
    try:
        _shutdown_reusable_loky_executor()
        _reject_active_child_processes()
        yield
    finally:
        with _parallel_state:
            _native_reconstruction_active = False
            _native_reconstruction_owner = None
            _parallel_state.notify_all()


__all__ = [
    "DEFAULT_JOBLIB_BACKEND",
    "NativeReconstructionConcurrencyError",
    "is_loky_worker",
    "loky_parallel_guard",
    "managed_parallel_results",
    "native_reconstruction_guard",
]
