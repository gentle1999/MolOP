"""Release temporary storage only in the process that ran a transferred job."""

from __future__ import annotations

import os
import sys
import weakref
from collections.abc import Callable
from dataclasses import dataclass, field
from functools import lru_cache
from time import monotonic
from typing import Generic, ParamSpec, TypeVar

import psutil


_P = ParamSpec("_P")
_R = TypeVar("_R")

# Reuse small free blocks across calls. A worker that sees a much larger input
# can otherwise keep its high-water mark for the entire lifetime of the pool.
_RSS_GROWTH = 16 * 1024**2
_SAMPLE_INTERVAL = 0.1


def on_worker_release(
    owner: object, cleanup: Callable[_P, None], *args: _P.args, **kwargs: _P.kwargs
) -> None:
    """Run cleanup on disposal only. Neither cleanup nor its arguments may own the object."""
    finalizer = weakref.finalize(owner, cleanup, *args, **kwargs)
    # Typeshed omits the setter for the writable atexit property.
    finalizer.atexit = False  # type: ignore[misc]


@dataclass
class _WorkerHeap:
    process: psutil.Process
    trim: Callable[[int], int]
    reference: int = 0
    next_sample: float = 0

    def release(self) -> None:
        now = monotonic()
        if now < self.next_sample:
            return
        self.next_sample = now + _SAMPLE_INTERVAL
        try:
            current = self.process.memory_info().rss
            if current >= self.reference + _RSS_GROWTH:
                self.trim(0)
                self.reference = self.process.memory_info().rss
            else:
                self.reference = min(current, self.reference)
        except (OSError, psutil.Error):
            # Sampling can be unavailable on restricted systems.
            return


@lru_cache(maxsize=1)
def _worker_heap(pid: int) -> _WorkerHeap | None:
    """Use the running allocator's optional hook without changing its policy."""
    if sys.platform != "linux":
        return None
    try:
        import ctypes

        trim = ctypes.CDLL(None).malloc_trim
        trim.argtypes = (ctypes.c_size_t,)
        trim.restype = ctypes.c_int
        return _WorkerHeap(psutil.Process(pid), trim)
    except (AttributeError, ImportError, OSError, RuntimeError, psutil.Error):
        return None


@dataclass
class WorkerCall(Generic[_P, _R]):
    """Wrap a joblib callable once per submission, shared by each task in a batch."""

    function: Callable[_P, _R]
    before_send: Callable[[_R], None] | None = None
    _owner: int = field(default_factory=os.getpid, init=False)
    _scheduled: bool = field(default=False, init=False)

    def __call__(self, *args: _P.args, **kwargs: _P.kwargs) -> _R:
        pid = os.getpid()
        if pid == self._owner:
            # Includes thread pools and joblib's single-process fallback.
            return self.function(*args, **kwargs)
        if not self._scheduled:
            self._scheduled = True
            heap = _worker_heap(pid)
            if heap is not None:
                # Loky drops the deserialized call after sending its result. At
                # that point both the result and pickle buffers can be reused.
                on_worker_release(self, heap.release)
        result = self.function(*args, **kwargs)
        if self.before_send is not None:
            self.before_send(result)
        return result
