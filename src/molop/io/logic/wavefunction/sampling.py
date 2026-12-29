"""Sample molecular Gaussian orbitals on a uniform real-space lattice."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from math import ceil, prod
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike
from pint.facets.plain import PlainQuantity

from molop.io.base_models.data_classes.grid import ScalarGrid
from molop.io.base_models.data_classes.periodic_cell import _magnitudes, _triples
from molop.io.logic.wavefunction._evaluate import FieldInput, expand_field, field_input
from molop.io.logic.wavefunction._requirements import DEFAULT_MAX_VALUES as DEFAULT_MAX_VALUES
from molop.utils.functions import integer_index


GaussianField = Literal["electron_density", "spin_density", "orbital"]
_BLOCK_SIZE = 8192


def _length(value: float | PlainQuantity, name: str) -> float:
    data = np.asarray(_magnitudes(value, "bohr"))
    if data.shape or data.dtype.kind not in "iuf" or not np.isfinite(data):
        raise ValueError(f"Expected a finite scalar length for {name}")
    return float(data)


def _indices(value: object, name: str) -> tuple[int, ...]:
    if (
        not isinstance(value, (Sequence, np.ndarray))
        or isinstance(value, (str, bytes))
        or np.ma.is_masked(value)
        or (isinstance(value, np.ndarray) and value.ndim != 1)
    ):
        raise TypeError(f"Expected a sequence of integers for {name}")
    return tuple(integer_index(i, message=f"Expected integers for {name}") for i in value)


def _lattice(
    centers: np.ndarray,
    origin: ArrayLike | PlainQuantity | None,
    axes: ArrayLike | PlainQuantity | None,
    shape: Sequence[int] | None,
    spacing: float | PlainQuantity | None,
    padding: float | PlainQuantity | None,
) -> tuple[np.ndarray, np.ndarray, tuple[int, ...]]:
    if origin is not None or axes is not None or shape is not None:
        if origin is None or axes is None or shape is None:
            raise ValueError("Supply origin, axes and shape together for an explicit sampling grid")
        if spacing is not None or padding is not None:
            raise ValueError("An explicit sampling grid cannot be combined with spacing or padding")
        start = _triples(origin, unit="bohr")
        steps = _triples(axes, unit="bohr")
        if start.shape != (3,) or steps.shape != (3, 3) or np.linalg.matrix_rank(steps) != 3:
            raise ValueError("Expected a three-vector origin and three linearly independent axes")
        counts = _indices(shape, "shape")
        if len(counts) != 3 or min(counts) < 1:
            raise ValueError("Expected three positive integers for shape")
        return start, steps, counts

    step = 0.25 if spacing is None else _length(spacing, "spacing")
    margin = 5.0 if padding is None else _length(padding, "padding")
    if step <= 0 or margin < 0:
        raise ValueError("Grid spacing must be positive and padding must be nonnegative")
    with np.errstate(over="ignore", invalid="ignore"):
        lower = centers.min(axis=0) - margin
        extent = (centers.max(axis=0) + margin - lower) / step
    if not np.isfinite(extent).all():
        raise ValueError("Grid dimensions overflow. Increase spacing or reduce padding.")
    return lower, np.eye(3) * step, tuple(ceil(n) + 1 for n in extent)


def sample_wavefunction(
    frame: object,
    *,
    field: GaussianField = "electron_density",
    orbitals: int | Sequence[int] | None = None,
    origin: ArrayLike | PlainQuantity | None = None,
    axes: ArrayLike | PlainQuantity | None = None,
    shape: Sequence[int] | None = None,
    spacing: float | PlainQuantity | None = None,
    padding: float | PlainQuantity | None = None,
    max_values: int | None = DEFAULT_MAX_VALUES,
) -> ScalarGrid:
    """Compute a scalar grid from a real molecular Gaussian expansion.

    Bare sampling lengths use bohr. By default the grid covers the wavefunction
    centers with 5 bohr of padding on each side and a step of 0.25 bohr. To
    reproduce a grid, supply its origin, three step vectors and sample counts.
    For `field="orbital"`, select zero-based coefficient rows in the desired
    order. Cube dataset IDs are those indices plus one. Electron and spin
    densities use occupations, with alpha minus beta for spin density.

    The allocation budget counts scalar values across all channels. Raise it
    or set it to None for larger grids. The input frame remains unchanged.
    """
    plan = prepare_sampling(
        frame,
        field=field,
        orbitals=orbitals,
        origin=origin,
        axes=axes,
        shape=shape,
        spacing=spacing,
        padding=padding,
        max_values=max_values,
    )
    return ScalarGrid(
        origin=plan.origin,
        axes=plan.axes,
        values=plan.sample(),
        kind=plan.field,
        orientation=plan.data.orientation,
        nuclear_charges=tuple(float(z) for z in plan.data.nuclear_charges),
        channel_ids=plan.channel_ids,
    )


@dataclass(frozen=True, eq=False)
class SamplingPlan:
    """A validated lattice and the orbitals needed to sample it."""

    data: FieldInput
    field: GaussianField
    origin: np.ndarray
    axes: np.ndarray
    shape: tuple[int, ...]
    channel_ids: tuple[int, ...] | None

    def sample(self, *, original: np.ndarray | None = None) -> np.ndarray:
        """Generate z-fastest points in bounded blocks, including for skew grids."""
        prepared = expand_field(self.data, original=original)
        npoints = prod(self.shape)
        channels = (len(self.channel_ids),) if self.channel_ids else ()
        values = np.empty((npoints, *channels))
        for first in range(0, npoints, _BLOCK_SIZE):
            last = min(first + _BLOCK_SIZE, npoints)
            position = np.unravel_index(np.arange(first, last), self.shape)
            with np.errstate(over="ignore", invalid="ignore"):
                points = self.origin + np.column_stack(position) @ self.axes
            values[first:last] = prepared.evaluate(points)
        return values.reshape(*self.shape, *channels)


def prepare_sampling(
    frame: object,
    *,
    field: GaussianField = "electron_density",
    orbitals: int | Sequence[int] | None = None,
    origin: ArrayLike | PlainQuantity | None = None,
    axes: ArrayLike | PlainQuantity | None = None,
    shape: Sequence[int] | None = None,
    spacing: float | PlainQuantity | None = None,
    padding: float | PlainQuantity | None = None,
    max_values: int | None = DEFAULT_MAX_VALUES,
) -> SamplingPlan:
    """Check field data, lattice and allocation budget before expanding any basis."""
    indices = None
    if orbitals is not None:
        indices = _indices(
            [orbitals] if isinstance(orbitals, (int, np.integer)) else orbitals, "orbitals"
        )
    prepared = field_input(frame, field=field, orbitals=indices)
    start, steps, counts = _lattice(prepared.centers.bounds, origin, axes, shape, spacing, padding)
    npoints = prod(counts)
    size = npoints * (len(indices) if indices else 1)
    if max_values is not None:
        limit = integer_index(max_values, message="max_values must be a positive integer or None")
        if limit < 1:
            raise ValueError("max_values must be positive")
        if size > limit:
            raise ValueError(
                f"Sampling grid requires {size} values, exceeding max_values={limit}. "
                "Increase spacing, reduce the grid or raise max_values."
            )
    if size > np.iinfo(np.intp).max // np.dtype(float).itemsize:
        raise ValueError("Sampling grid is too large for a NumPy array")
    # Each coordinate is affine in the three indices. Bound its extrema
    # independently on skew grids without generating the point table.
    with np.errstate(over="ignore", invalid="ignore"):
        spans = (np.asarray(counts) - 1)[:, None] * steps
        lower = start + np.minimum(spans, 0).sum(axis=0)
        upper = start + np.maximum(spans, 0).sum(axis=0)
    if not np.isfinite(lower).all() or not np.isfinite(upper).all():
        raise ValueError("Sampling grid coordinates overflow")
    return SamplingPlan(
        prepared, field, start, steps, counts, tuple(i + 1 for i in indices) if indices else None
    )
