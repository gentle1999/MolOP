"""Bound temporary allocations when checking numeric arrays."""

from __future__ import annotations

from collections.abc import Iterator
from typing import cast

import numpy as np
from numpy.typing import ArrayLike


# A finite-value mask needs at most 64 KiB, independent of input shape.
_CHUNK_SIZE = 65_536


def iter_array_chunks(values: ArrayLike) -> Iterator[np.ndarray]:
    """Yield read-only chunks in memory order. Consume each before advancing.

    A reshape or ravel can copy a strided volume in full. The iterator can
    borrow contiguous spans and buffer only a single chunk otherwise.
    """
    with np.nditer(
        np.asarray(values),
        flags=["external_loop", "buffered", "zerosize_ok", "refs_ok"],
        order="K",
        buffersize=_CHUNK_SIZE,
    ) as chunks:
        yield from cast(Iterator[np.ndarray], chunks)


def iter_array_pairs(
    left: np.ndarray, right: np.ndarray
) -> Iterator[tuple[np.ndarray, np.ndarray]]:
    """Pair corresponding elements without flattening or broadcasting either operand."""
    if left.shape != right.shape:
        raise ValueError("Expected arrays with identical shapes")
    with np.nditer(
        [left, right],
        flags=["external_loop", "buffered", "zerosize_ok", "refs_ok"],
        order="K",
        buffersize=_CHUNK_SIZE,
    ) as chunks:
        yield from cast(Iterator[tuple[np.ndarray, np.ndarray]], chunks)


def arrays_equal(left: np.ndarray, right: np.ndarray) -> bool:
    """Like np.array_equal, with a bounded comparison mask for large arrays."""
    if left.shape != right.shape:
        return False
    if left.size <= _CHUNK_SIZE:
        return bool(np.array_equal(left, right))
    return all(np.array_equal(a, b) for a, b in iter_array_pairs(left, right))


def all_finite(values: ArrayLike) -> bool:
    """Check every element, stopping at the first non-finite chunk."""
    array = np.asarray(values)
    if array.dtype.kind in "biu":
        return True
    if array.size <= _CHUNK_SIZE:
        return bool(np.isfinite(array).all())
    return all(np.isfinite(chunk).all() for chunk in iter_array_chunks(array))
