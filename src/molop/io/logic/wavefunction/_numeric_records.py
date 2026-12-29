"""Bound temporary arrays while formatting numeric records."""

from functools import lru_cache
from io import StringIO

import numpy as np


@lru_cache(maxsize=32)
def _template(size: int, width: int, field: str, prefix: str, separator: str) -> str:
    lines, remainder = divmod(size, width)
    full = prefix + separator.join([field] * width) + "\n"
    last = prefix + separator.join([field] * remainder) + "\n" if remainder else ""
    return full * lines + last


def write_records(
    out: StringIO,
    values: np.ndarray,
    field: str,
    width: int,
    *,
    prefix: str = "",
    separator: str = "",
) -> None:
    """Write up to 128 complete lines per block, in logical array order."""
    step = width * 128
    # Reshaping a strided view may copy it in full. Only gather the current
    # block, and format its native Python scalars in a single operation.
    row = values if values.ndim == 1 else values.flat
    for start in range(0, values.size, step):
        block = row[start : start + step]
        pattern = _template(block.size, width, field, prefix, separator)
        out.write(pattern % tuple(block.tolist()))
