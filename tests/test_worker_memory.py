"""Worker-only cleanup should never change a caller's live frames or shared pool."""

import gc
import os
import pickle
import threading
import weakref
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace

import psutil
import pytest
from joblib import delayed

from molop.config import molopconfig
from molop.io.FileBatchParserDisk import _prepare_for_transfer
from molop.io.logic.coords.parsers.XYZFileParser import XYZFileParserMemory
from molop.io.parse_outcomes import FileParseOutcome
from molop.utils import _worker_memory as memory
from molop.utils import execution


def _trajectory():
    job = XYZFileParserMemory().parse("1\na\nHe 0 0 0\n1\nb\nHe 1 0 0\n")
    return FileParseOutcome("sample.xyz", "ok", value=job)


def test_transfer_cleanup_is_local_to_the_deserialized_call(monkeypatch):
    releases = []
    heap = SimpleNamespace(release=lambda: releases.append(True))
    monkeypatch.setattr(memory, "_worker_heap", lambda pid: heap)
    run = memory.WorkerCall(_trajectory, _prepare_for_transfer)
    frame = run().value[-1]
    assert frame.prev.next is frame

    # Simulate a deserialized joblib batch even on hosts limited to one CPU.
    worker = pickle.loads(pickle.dumps(run))
    worker._owner = -1
    for _ in range(2):
        outcome = worker()
        references = [weakref.ref(item) for item in outcome.value]
        restored = pickle.loads(pickle.dumps(outcome)).value
        assert restored[0].next is restored[1] and restored[1].prev is restored[0]
        del outcome
        # Worker frames cannot wait for the cyclic collector.
        assert all(ref() is None for ref in references)
    assert not releases
    del worker, run
    gc.collect()
    assert releases == [True]
    assert frame.prev.next is frame


def test_plugin_returning_the_same_file_keeps_its_navigation():
    outcome = _trajectory()
    job = outcome.value
    _prepare_for_transfer(outcome)
    observers = weakref.getweakrefcount(job)
    _prepare_for_transfer(outcome)
    assert weakref.getweakrefcount(job) == observers
    assert job[0].next is job[1] and job[1].prev is job[0]


def test_only_empty_contexts_of_a_closed_owned_pool_are_retired(monkeypatch, tmp_path):
    class Pool:
        pass

    active = tmp_path / "mapped"
    active.mkdir()
    (active / "data").write_bytes(b"keep me")
    empty = tmp_path / "unused"
    retired = []

    def clean(*, context_id):
        # Joblib does not release a registration unless its folder exists.
        assert empty.is_dir()
        retired.append(context_id)

    pool = Pool()
    pool._flags = SimpleNamespace(shutdown=False)
    pool._temp_folder_manager = SimpleNamespace(
        _cached_temp_folders={"active": active, "unused": empty},
        _clean_temporary_resources=clean,
    )
    monkeypatch.setattr(execution, "_owned_loky_executor", weakref.ref(pool))
    execution._release_closed_pool(pool)
    assert not empty.exists()
    pool._flags.shutdown = True
    foreign = Pool()
    foreign._flags = pool._flags
    foreign._temp_folder_manager = pool._temp_folder_manager
    execution._release_closed_pool(foreign)
    assert not empty.exists()
    execution._release_closed_pool(pool)
    assert retired == ["unused"]
    assert (active / "data").read_bytes() == b"keep me"

    def denied(*args, **kwargs):
        raise RuntimeError("Directory creation denied by audit policy")

    monkeypatch.setattr(os, "mkdir", denied)
    pool._temp_folder_manager._cached_temp_folders = {"blocked": tmp_path / "blocked"}
    execution._release_closed_pool(pool)
    assert retired == ["unused"]


def test_pool_handover_is_locked_even_on_consumer_failure(monkeypatch):
    class Pool:
        pass

    class Parallel:
        _backend = SimpleNamespace(_workers=Pool())

        def __call__(self, tasks):
            return iter(tasks)

    previous = Pool()
    parallel = Parallel()
    lock = threading.Lock()
    module = execution.loky.reusable_executor
    monkeypatch.setattr(module, "_executor", previous)
    monkeypatch.setattr(module, "_executor_lock", lock)
    monkeypatch.setattr(execution, "_owned_loky_executor", weakref.ref(previous))
    retired = []

    def retire(pool):
        assert lock.locked()
        retired.append(pool)

    monkeypatch.setattr(execution, "_release_closed_pool", retire)
    with (
        pytest.raises(ValueError, match="consumer failed"),
        execution.managed_parallel_results(parallel, [1]),
    ):
        module._executor = parallel._backend._workers
        raise ValueError("consumer failed")
    assert retired == [previous]
    assert execution._owned_loky_executor() is parallel._backend._workers
    assert not lock.locked()


def test_overlapping_streams_use_distinct_reusable_contexts(tmp_path, monkeypatch):
    if molopconfig.effective_max_jobs < 2:
        pytest.skip("Requires two process workers")
    monkeypatch.setenv("JOBLIB_TEMP_FOLDER", str(tmp_path))
    gate = threading.Barrier(3, timeout=30)

    def submit(value):
        parallel = execution.BatchParallel(
            n_jobs=2, backend="loky", max_nbytes=27389, return_as="generator"
        )
        with execution.managed_parallel_results(parallel, [delayed(abs)(-value)]) as results:
            if value:
                gate.wait()
            assert list(results) == [value]
            return parallel._id

    initial = submit(0)
    with ThreadPoolExecutor(max_workers=3) as threads:
        first = set(threads.map(submit, (1, 2, 3)))
        assert initial in first and len(first) == 3
        assert set(threads.map(submit, (4, 5, 6))) == first


def test_disabled_allocator_hook_does_not_block_a_job(monkeypatch):
    import ctypes

    def denied(*args):
        raise RuntimeError("Dynamic loading disabled by audit policy")

    monkeypatch.setattr(ctypes, "CDLL", denied)
    memory._worker_heap.cache_clear()
    try:
        assert memory._worker_heap(os.getpid()) is None
    finally:
        memory._worker_heap.cache_clear()


def test_worker_heap_samples_and_trims_only_after_growth(monkeypatch):
    now = 1.0
    monkeypatch.setattr(memory, "monotonic", lambda: now)
    readings = iter((100, memory._RSS_GROWTH + 99, memory._RSS_GROWTH + 100, 150))
    trims = []
    heap = memory._WorkerHeap(
        SimpleNamespace(memory_info=lambda: SimpleNamespace(rss=next(readings))),
        trims.append,
        reference=100,
    )
    for _ in range(2):
        heap.release()
        heap.release()  # Same sample interval.
        now += 1
    assert not trims
    heap.release()
    assert trims == [0] and heap.reference == 150


@pytest.mark.parametrize("failure", [OSError, psutil.AccessDenied])
def test_missing_process_information_is_nonfatal(failure):
    def unavailable():
        raise failure()

    memory._WorkerHeap(SimpleNamespace(memory_info=unavailable), pytest.fail).release()
