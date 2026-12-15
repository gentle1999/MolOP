from __future__ import annotations

from collections.abc import Sequence
from typing import Literal, TypeAlias

import numpy as np


FrameSelector: TypeAlias = int | Sequence[int] | Literal["all"]


def integer_index(value: object, *, message: str) -> int:
    """Accept NumPy integer indices without interpreting booleans as positions."""
    if isinstance(value, bool) or not isinstance(value, (int, np.integer)):
        raise TypeError(message)
    return int(value)


def integer_indices(
    indices: int | Sequence[int], *, parameter_name: str = "frame"
) -> int | list[int]:
    """Check file positions without interpreting byte strings or masks as integers."""
    message = f"{parameter_name} must be an integer or a sequence of integers"
    if isinstance(indices, (str, bytes, bytearray)):
        raise TypeError(message)
    if isinstance(indices, (Sequence, np.ndarray)):
        return [
            integer_index(value, message=f"{parameter_name} sequence must contain only integers")
            for value in indices
        ]
    return integer_index(indices, message=message)


def validate_frame_selector(
    frame_selector: FrameSelector, *, parameter_name: str = "frame"
) -> FrameSelector:
    """Validate positions independently of the number of frames in each file."""
    if isinstance(frame_selector, str):
        if frame_selector == "all":
            return "all"
        raise ValueError(f'{parameter_name} must be an integer, a sequence of integers, or "all"')
    return integer_indices(frame_selector, parameter_name=parameter_name)


def normalize_frame_selector(
    frame_selector: FrameSelector,
    frame_count: int,
    *,
    parameter_name: str = "frame",
    validate_range: bool = False,
) -> list[int]:
    selected = validate_frame_selector(frame_selector, parameter_name=parameter_name)
    if isinstance(selected, str):
        return list(range(frame_count))
    raw_frame_ids = [selected] if isinstance(selected, int) else selected
    frame_ids: list[int] = []
    for raw_frame_id in raw_frame_ids:
        frame_id = raw_frame_id if raw_frame_id >= 0 else frame_count + raw_frame_id
        if validate_range and not 0 <= frame_id < frame_count:
            raise IndexError(f"Frame index {raw_frame_id} is out of range")
        frame_ids.append(frame_id)
    return frame_ids
