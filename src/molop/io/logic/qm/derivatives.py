"""Numerical checks shared by printed Cartesian derivative tables."""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from math import isfinite

import numpy as np


def finite_number(token: str) -> float:
    value = float(token.replace("D", "E").replace("d", "e"))
    if not isfinite(value) or "_" in token or not token.isascii():
        raise ValueError(f"Invalid numeric field {token!r}")
    return value


def numeric_columns(rows: Iterable[str]) -> list[tuple[str, ...]]:
    """Split one rectangular print block, retaining integer labels as tokens."""
    block = "\n".join(rows)
    if "_" in block or not block.isascii():
        # float() and NumPy both accept Python's digit separator.
        raise ValueError("Invalid numeric field in derivative table")
    lines = block.replace("D", "E").replace("d", "e").splitlines()
    return list(zip(*map(str.split, lines), strict=True))


def finite_array(values: Sequence[tuple[str, ...]]) -> np.ndarray:
    """Convert the numeric columns of a derivative block together."""
    data = np.asarray(values, dtype=float)
    if not np.isfinite(data).all():
        raise ValueError("Non-finite derivative value")
    return data
