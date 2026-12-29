"""Periodic cell geometry in the row-vector convention."""

from __future__ import annotations

from collections.abc import Mapping
from itertools import product
from math import isfinite
from typing import TYPE_CHECKING, Any

import numpy as np
from numpy.typing import ArrayLike
from pint import DimensionalityError
from pint.facets.plain import PlainQuantity
from pydantic import (
    ConfigDict,
    Field,
    SerializerFunctionWrapHandler,
    field_serializer,
    field_validator,
    model_serializer,
)
from typing_extensions import Self

from molop.io.base_models.Bases import BaseDataClassWithUnit
from molop.unit import atom_ureg
from molop.utils.arrays import all_finite, iter_array_chunks
from molop.utils.types import PintArray3, PintArray3x3


if TYPE_CHECKING:
    from collections.abc import Sequence

    from numpy.typing import NDArray


_PBC = tuple[bool, bool, bool]
_PLANE_NEIGHBORS = np.array(list(product((-1, 0, 1), repeat=2)), dtype=np.int64)


def _validate_pbc(value: Any) -> _PBC | None:
    if value is None:
        return None
    if (
        not isinstance(value, (tuple, list, np.ndarray))
        or np.shape(value) != (3,)
        or not all(isinstance(flag, (bool, np.bool_)) for flag in value)
    ):
        raise ValueError("pbc must contain three booleans or be None")
    return bool(value[0]), bool(value[1]), bool(value[2])


def _magnitudes(value: Any, unit: str) -> Any:
    """Convert quantities before NumPy can strip units from individual rows."""
    if isinstance(value, (tuple, list)):
        return [_magnitudes(item, unit) for item in value]
    if isinstance(value, PlainQuantity):
        try:
            value = value.m_as(unit)
        except DimensionalityError as exc:
            raise ValueError(f"Expected coordinates compatible with {unit}") from exc
    if (
        isinstance(value, (bool, np.bool_))
        or (isinstance(value, np.ndarray) and value.dtype.kind not in "iuf")
        or np.ma.is_masked(value)
    ):
        raise ValueError("Expected finite real coordinates")
    return value


def _triples(value: Any, *, unit: str = "angstrom", preserve_dtype: bool = False) -> np.ndarray:
    """Validate one or more row vectors without implicitly stripping units."""
    array = np.asarray(_magnitudes(value, unit))
    if array.shape[-1:] != (3,):
        raise ValueError("Expected coordinates with shape (..., 3)")
    if array.dtype.kind not in "iuf":
        raise ValueError("Expected finite real coordinates")
    if not preserve_dtype:
        array = array.astype(float, copy=False)
    elif array.dtype.itemsize > 8:
        with np.errstate(over="ignore", invalid="ignore"):
            for block in iter_array_chunks(array):
                if not all_finite(block.astype(float)):
                    raise ValueError("Expected finite real coordinates")
        return array
    if not all_finite(array):
        raise ValueError("Expected finite real coordinates")
    return array


def _integer_shifts(values: np.ndarray) -> np.ndarray:
    if values.dtype.kind not in "iuf" or not all_finite(values):
        raise ValueError("Periodic image shifts must be finite integers")
    if values.dtype.kind == "f" and np.any(values != np.rint(values)):
        raise ValueError("Periodic image shifts must be integers")
    if values.dtype.kind != "i" and (np.any(values >= 2**63) or np.any(values < -(2**63))):
        raise ValueError("Periodic image shift exceeds the signed 64-bit range")
    return values.astype(np.int64)


def _original_shifts(offsets: np.ndarray, transform: np.ndarray) -> np.ndarray:
    """Convert reduced image indices without overflowing a sheared original basis."""
    bound = int(np.abs(transform).max()) * len(transform)
    if max(abs(int(offsets.min())), abs(int(offsets.max()))) * bound < 2**63:
        return offsets @ transform
    try:
        return (offsets.astype(object) @ transform).astype(np.int64)
    except OverflowError as exc:
        raise ValueError("Periodic image shift exceeds the signed 64-bit range") from exc


def _reduced_periodic_basis(vectors: np.ndarray, pbc: _PBC) -> tuple[np.ndarray, np.ndarray]:
    """Shorten the periodic rows using integer shears, retaining their image labels.

    Both outputs have shape (sum(pbc), 3). For each reduced row, the second
    output gives its integer coefficients in the original cell.
    """
    transform = np.eye(3, dtype=np.int64)[list(pbc)]
    basis = transform @ vectors
    gram = basis @ basis.T
    if np.array_equal(gram, np.diag(gram.diagonal())):
        return basis, transform
    # A long oblique row may span many copies of another row. Shortening
    # it keeps both image searches and cutoff-based neighbor lists small.
    while len(basis) > 1:
        lengths = np.linalg.norm(basis, axis=1)
        order = np.argsort(lengths, kind="stable")
        basis, transform = basis[order], transform[order]
        for i in range(1, len(basis)):
            projection = np.linalg.lstsq(basis[:i].T, basis[i], rcond=None)[0]
            nearest = _integer_shifts(np.rint(projection))
            # For the third row also try the adjacent points of the
            # oblique two-dimensional grid spanned by the first two.
            candidates = nearest[None, :] if i == 1 else nearest + _PLANE_NEIGHBORS
            trial = transform[i] - candidates @ transform[:i]
            trial_vectors = trial @ vectors
            trial_lengths = np.linalg.norm(trial_vectors, axis=1)
            best = int(trial_lengths.argmin())
            if candidates[best].any() and trial_lengths[best] < lengths[order[i]] * (1 - 1e-14):
                transform[i] = trial[best]
                basis[i] = trial_vectors[best]
                break
        else:
            break
    return basis, transform


def _closest_image(target: np.ndarray, upper: np.ndarray) -> list[int]:
    """Minimize the projected Cartesian distance for up to three periodic axes."""
    size = len(target)
    shift = [0] * size
    best = shift.copy()
    best_squared = float("inf")

    def visit(row: int, squared: float) -> None:
        nonlocal best_squared
        # In triangular coordinates, previously fixed rows contribute
        # exactly 'squared' regardless of the remaining image choices.
        residual = target[row] - sum(upper[row, j] * shift[j] for j in range(row + 1, size))
        center = residual / upper[row, row]
        if not isfinite(center) or not -(2**63) <= center < 2**63:
            raise ValueError("Periodic image shift exceeds the signed 64-bit range")
        index = round(center)
        step = 1 if center >= index else -1
        while True:
            distance = residual - upper[row, row] * index
            trial = squared + distance * distance
            if trial >= best_squared:
                return
            shift[row] = index
            if row == 0:
                best_squared = trial
                best[:] = shift
                return
            visit(row - 1, trial)
            # Visit integers by increasing distance from the row's center.
            index += step
            step = -step - (1 if step > 0 else -1)

    visit(size - 1, 0.0)
    return best


class PeriodicCell(BaseDataClassWithUnit):
    """Lattice vectors a, b, c as rows. Bare Cartesian lengths are in angstroms.

    The periodic flags refer to lattice rows. With unknown periodicity
    (pbc=None), coordinate conversion and cell metrics remain available.
    Wrapping and shortest-image operations require explicit flags.
    """

    model_config = ConfigDict(
        extra="forbid", revalidate_instances="always", validate_assignment=True
    )
    vectors: PintArray3x3 = Field(description="Three independent lattice vectors in angstroms")
    pbc: _PBC | None = Field(
        default=(True, True, True), description="Periodic lattice directions, or None if unknown"
    )

    if TYPE_CHECKING:

        def __init__(
            self,
            *,
            vectors: ArrayLike | PlainQuantity,
            pbc: Sequence[bool] | NDArray[np.bool_] | None = (True, True, True),
        ) -> None: ...

    @field_validator("vectors", mode="before", json_schema_input_type=list[list[float]])
    @classmethod
    def _validate_vectors(cls, value: Any) -> Any:
        array = _triples(value)
        if array.shape != (3, 3) or np.linalg.matrix_rank(array) != 3:
            raise ValueError("Expected three linearly independent lattice vectors of shape (3, 3)")
        with np.errstate(over="ignore", under="ignore", invalid="ignore"):
            volume = abs(np.linalg.det(array))
        if not 0 < volume < np.inf:
            raise ValueError("Expected a finite, nonzero cell volume")
        return atom_ureg.Quantity(array.copy(), "angstrom")

    @field_validator("pbc", mode="before")
    @classmethod
    def _pbc_flags(cls, value: Any) -> _PBC | None:
        return _validate_pbc(value)

    @field_serializer("vectors", when_used="json")
    def _serialize_vectors(self, value: PintArray3x3) -> list[list[float]]:
        return value.m_as("angstrom").tolist()

    @model_serializer(mode="wrap")
    def _serialize_cell(self, handler: SerializerFunctionWrapHandler):
        # In-place edits of the quantity bypass assignment validation. Keep
        # the handler's inferred output schema and original Python units.
        type(self).model_validate(self)
        return handler(self)

    def __getstate__(self) -> dict[str, Any]:
        type(self).model_validate(self)
        return super().__getstate__()

    def model_copy(self, *, update: Mapping[str, Any] | None = None, deep: bool = False) -> Self:
        """Revalidate replacements and give every copy independent lattice vectors."""
        fields = {name: getattr(self, name) for name in type(self).model_fields}
        clone = type(self).model_validate({**fields, **(update or {})})
        clone.model_fields_set.intersection_update(self.model_fields_set.union(update or ()))
        return clone

    @classmethod
    def from_parameters(
        cls,
        *,
        lengths: ArrayLike | PlainQuantity,
        angles: ArrayLike | PlainQuantity = (90.0, 90.0, 90.0),
        pbc: Sequence[bool] | NDArray[np.bool_] | None = (True, True, True),
    ) -> Self:
        """Build a right-handed cell with a on x and b in the xy plane.

        Bare lengths are in angstroms. Angles are α(b,c), β(c,a), γ(a,b)
        in degrees. Only the metric, not the original orientation, is determined.
        """
        sides = _triples(lengths)
        degrees = _triples(angles, unit="degree")
        if sides.shape != (3,) or np.any(sides <= 0):
            raise ValueError("Cell lengths must be three positive numbers")
        if (
            degrees.shape != (3,)
            or np.any(degrees <= 0)
            or np.any(degrees >= 180)
            or not 2 * degrees.max() < degrees.sum() < 360
        ):
            raise ValueError("Invalid cell angles")
        # Preserve exact Cartesian zeros for right angles.
        radians = np.radians(degrees)
        ca, cb, cg = np.where(degrees == 90, 0.0, np.cos(radians))
        sg = np.sin(radians[2])
        cy = (ca - cb * cg) / sg
        cz2 = 1 - cb**2 - cy**2
        if cz2 <= 0:
            raise ValueError("Degenerate cell angles")
        directions = np.array([[1, 0, 0], [cg, sg, 0], [cb, cy, np.sqrt(cz2)]])
        return cls(vectors=sides[:, None] * directions, pbc=pbc)

    def _periodic_axes(self) -> _PBC:
        if self.pbc is None:
            raise ValueError("Periodicity is unknown. Set pbc before applying periodic boundaries.")
        return self.pbc

    @property
    def lengths(self) -> PintArray3:
        """Lengths of a, b, c in angstroms."""
        return np.linalg.norm(self.vectors.m_as("angstrom"), axis=1) * atom_ureg.angstrom

    @property
    def angles(self) -> PintArray3:
        """Angles α(b,c), β(c,a), γ(a,b) in degrees."""
        axes = self.vectors.m_as("angstrom") / self.lengths.magnitude[:, None]
        left, right = axes[[1, 2, 0]], axes[[2, 0, 1]]
        sine = np.linalg.norm(np.cross(left, right), axis=1)
        cosine = np.sum(left * right, axis=1)
        return np.degrees(np.arctan2(sine, cosine)) * atom_ureg.degree

    @property
    def volume(self) -> PlainQuantity:
        """Unsigned volume in cubic angstroms."""
        return abs(np.linalg.det(self.vectors.m_as("angstrom"))) * atom_ureg.angstrom**3

    @property
    def reciprocal_vectors(self) -> PintArray3x3:
        """Reciprocal rows satisfying aᵢ · bⱼ = 2π δᵢⱼ."""
        return (2 * np.pi * np.linalg.inv(self.vectors.m_as("angstrom")).T) / atom_ureg.angstrom

    def to_cartesian(self, frac: ArrayLike | PlainQuantity) -> PlainQuantity:
        """Convert fractional rows of shape (..., 3) to Cartesian angstroms."""
        with np.errstate(over="ignore", invalid="ignore"):
            values = _triples(frac, unit="dimensionless") @ self.vectors.m_as("angstrom")
        if not all_finite(values):
            raise ValueError("Non-finite Cartesian coordinates")
        return values * atom_ureg.angstrom

    def to_fractional(self, coords: ArrayLike | PlainQuantity) -> np.ndarray:
        """Convert Cartesian rows to dimensionless fractional coordinates."""
        values = _triples(coords)
        solution = np.linalg.solve(self.vectors.m_as("angstrom").T, values.reshape(-1, 3).T)
        if not all_finite(solution):
            raise ValueError("Non-finite fractional coordinates")
        return solution.T.reshape(values.shape)

    def wrap_with_shift(
        self, coords: ArrayLike | PlainQuantity
    ) -> tuple[PlainQuantity, np.ndarray]:
        """Fold periodic fractions into [0, 1), with wrapped = coords + shift @ vectors."""
        axes = list(self._periodic_axes())
        values = _triples(coords)
        shifts = np.zeros(values.shape, dtype=np.int64)
        if not any(axes):
            return values.copy() * atom_ureg.angstrom, shifts
        vectors = self.vectors.m_as("angstrom")
        frac = self.to_fractional(values)
        nearest = np.rint(frac)
        # Recenter before testing cell faces. Even an integer translation of
        # the origin can solve to just below an integer in a skew cell.
        offset = self.to_fractional(values - nearest @ vectors)
        # Bound componentwise roundoff through the two coordinate transforms.
        # Cap it so distant images cannot round a resolvable fraction to zero.
        eps = np.finfo(float).eps
        scale = np.abs(frac) @ np.abs(vectors) @ np.abs(np.linalg.inv(vectors))
        tolerance = np.clip(2 * eps * scale, 4 * eps, np.sqrt(eps))
        on_face = np.asarray(axes) & (np.abs(offset) <= tolerance)
        offset[on_face] = 0.0
        shifts[..., axes] = _integer_shifts(-(nearest + np.floor(offset))[..., axes])
        wrapped = values + shifts @ vectors
        # Remove cancellation left by shifting a face point. Leave untouched
        # positions bitwise unchanged on a second wrap.
        moved_face = on_face.any(axis=-1) & shifts.any(axis=-1)
        if np.any(moved_face):
            wrapped[moved_face] = (nearest + shifts + offset)[moved_face] @ vectors
        return wrapped * atom_ureg.angstrom, shifts

    def wrap(self, coords: ArrayLike | PlainQuantity) -> PlainQuantity:
        """Fold positions into the primary cell on the periodic axes only."""
        return self.wrap_with_shift(coords)[0]

    def minimum_image_with_shift(
        self, displacements: ArrayLike | PlainQuantity
    ) -> tuple[PlainQuantity, np.ndarray]:
        """Return shortest images and integer shifts with image = delta + shift @ vectors."""
        pbc = self._periodic_axes()
        values = _triples(displacements)
        if not any(pbc) or not values.size:
            return values.copy() * atom_ureg.angstrom, np.zeros(values.shape, dtype=np.int64)
        vectors = self.vectors.m_as("angstrom")
        basis, transform = _reduced_periodic_basis(vectors, pbc)
        gram = basis @ basis.T
        if np.array_equal(gram, np.diag(gram.diagonal())):
            with np.errstate(over="ignore", invalid="ignore"):
                offsets = _integer_shifts(np.rint(-(values @ basis.T) / gram.diagonal()))
        else:
            # Components perpendicular to a slab or wire are constant across
            # every candidate image. Search only in the periodic subspace.
            orthogonal, upper = np.linalg.qr(basis.T)
            targets = -(values.reshape(-1, 3) @ orthogonal)
            offsets = np.asarray([_closest_image(row, upper) for row in targets], dtype=np.int64)
        shifts = _original_shifts(offsets, transform).reshape(values.shape)
        return (values + shifts @ vectors) * atom_ureg.angstrom, shifts

    def minimum_image(self, displacements: ArrayLike | PlainQuantity) -> PlainQuantity:
        """Return the shortest Cartesian image of each displacement."""
        return self.minimum_image_with_shift(displacements)[0]
