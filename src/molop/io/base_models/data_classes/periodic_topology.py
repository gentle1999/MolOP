"""Periodic bonds retain the integer image of the destination atom."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from functools import cached_property
from itertools import product
from math import isfinite
from numbers import Real
from typing import Any, TypeAlias

import numpy as np
from pint import DimensionalityError
from pint.facets.numpy.quantity import NumpyQuantity
from pint.facets.plain import PlainQuantity
from pydantic import BaseModel, ConfigDict, Field, StrictBool, field_validator, model_validator
from scipy.spatial import KDTree
from typing_extensions import Self

from molop.structure.utils import atomic_number, pt
from molop.unit import atom_ureg
from molop.utils.functions import integer_index
from molop.utils.types import Integer

from .periodic_cell import (
    PeriodicCell,
    _integer_shifts,
    _reduced_periodic_basis,
    _triples,
    _validate_pbc,
)


_Shift: TypeAlias = tuple[Integer, Integer, Integer]
_PBC: TypeAlias = tuple[StrictBool, StrictBool, StrictBool]
_ZERO: _Shift = (0, 0, 0)
# Treat the cutoff as inclusive even after conversion and image arithmetic.
_CUTOFF_MULTIPLIER = 1.0 + 1e-12


def _negate(s: _Shift) -> _Shift:
    return -s[0], -s[1], -s[2]


def _add(a: _Shift, b: _Shift) -> _Shift:
    return a[0] + b[0], a[1] + b[1], a[2] + b[2]


def _cross(a: _Shift, b: _Shift) -> _Shift:
    return a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]


def _positive(value: object, name: str) -> float:
    if isinstance(value, np.ndarray) and not value.ndim and not np.ma.is_masked(value):
        value = value.item()
    message = f"{name} must be a positive finite number"
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValueError(message)
    try:
        number = float(value)
    except OverflowError as exc:
        raise ValueError(message) from exc
    if not isfinite(number) or number <= 0:
        raise ValueError(message)
    return number


def _coordinate_count(coords: PlainQuantity) -> int:
    if not isinstance(coords, PlainQuantity):
        raise ValueError("Periodic coordinates require a length quantity")
    shape = np.shape(coords.magnitude)
    if len(shape) != 2 or shape[1] != 3:
        raise ValueError("Expected coordinates with shape (n_atoms, 3)")
    return shape[0]


class _PeriodicModel(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True, revalidate_instances="always")

    def model_copy(self, *, update: Mapping[str, Any] | None = None, deep: bool = False) -> Self:
        # Revalidate changed bonds and avoid reusing graph caches after edits.
        if update:
            fields = self.model_dump(round_trip=True, exclude_unset=True)
            return type(self).model_validate({**fields, **update})
        return super().model_copy(deep=deep)


class PeriodicBond(_PeriodicModel):
    """Directed edge from atom i to image j at r_j + image_shift @ cell."""

    i: Integer = Field(ge=0)
    j: Integer = Field(ge=0)
    image_shift: _Shift = _ZERO
    bond_order: float = Field(default=1.0, gt=0, allow_inf_nan=False)

    @field_validator("image_shift", mode="before")
    @classmethod
    def _axes(cls, value: Any) -> Any:
        if not isinstance(value, (list, tuple, np.ndarray)) or np.ma.is_masked(value):
            raise ValueError("image_shift must be an ordered integer triple")
        return value

    @field_validator("bond_order", mode="before")
    @classmethod
    def _order(cls, value: Any) -> float:
        return _positive(value, "bond_order")

    @model_validator(mode="after")
    def _no_origin_self_edge(self) -> Self:
        if self.i == self.j and self.image_shift == _ZERO:
            raise ValueError("A self bond requires a nonzero image shift")
        return self

    def _check_context(self, n_atoms: int, pbc: _PBC | None) -> None:
        if max(self.i, self.j) >= n_atoms:
            raise ValueError("Periodic bond atom index out of range")
        if self.image_shift != _ZERO:
            if pbc is None:
                raise ValueError("A nonzero image shift requires known periodic axes")
            if any(n and not periodic for n, periodic in zip(self.image_shift, pbc, strict=True)):
                raise ValueError("Image shift along a nonperiodic axis")

    def reversed(self) -> PeriodicBond:
        """Reverse both the endpoint order and the translation."""
        return PeriodicBond(
            i=self.j, j=self.i, image_shift=_negate(self.image_shift), bond_order=self.bond_order
        )

    def canonical(self) -> PeriodicBond:
        """Orient by ascending atom index or the first nonzero positive image component."""
        if self.i > self.j or (self.i == self.j and self.image_shift < _ZERO):
            return self.reversed()
        return self

    def displacement(self, coords: PlainQuantity, cell: PeriodicCell) -> NumpyQuantity:
        """Return the directed Cartesian displacement in angstrom for this exact image."""
        self._check_context(_coordinate_count(coords), cell.pbc)
        # Slice before unit conversion and finite checks. Visiting every edge
        # should not require scanning the full coordinate array for each one.
        endpoints = type(coords)(coords.magnitude[[self.i, self.j]], coords.units)
        start, end = _triples(endpoints)
        shift = np.asarray(self.image_shift, dtype=float) @ cell.vectors.m_as("angstrom")
        delta = end - start + shift
        if not np.isfinite(delta).all():
            raise ValueError("Non-finite periodic bond displacement")
        return delta * atom_ureg.angstrom

    def distance(self, coords: PlainQuantity, cell: PeriodicCell) -> PlainQuantity:
        """Length of the directed bond in angstrom."""
        return np.linalg.norm(self.displacement(coords, cell).magnitude) * atom_ureg.angstrom


class PeriodicComponent(_PeriodicModel):
    """Connected quotient-graph atoms and the rank of their loop translations."""

    atom_indices: tuple[Integer, ...] = Field(min_length=1)
    dimensionality: Integer = Field(ge=0, le=3)

    @field_validator("atom_indices")
    @classmethod
    def _unique_indices(cls, indices: tuple[int, ...]) -> tuple[int, ...]:
        if min(indices) < 0 or len(set(indices)) != len(indices):
            raise ValueError("Expected unique non-negative component atom indices")
        return indices

    @property
    def kind(self) -> str:
        return ("molecule", "chain", "layer", "network")[self.dimensionality]


class PeriodicTopology(_PeriodicModel):
    """Undirected periodic graph with zero-based source atom indices."""

    # All field values are immutable. Re-reading an instance must not treat
    # cached neighbor rows or components as extra user-supplied fields.
    model_config = ConfigDict(revalidate_instances="never")
    n_atoms: Integer = Field(ge=0)
    pbc: _PBC | None = None
    bonds: tuple[PeriodicBond, ...] = ()

    @field_validator("pbc", mode="before")
    @classmethod
    def _pbc(cls, value: Any) -> _PBC | None:
        return _validate_pbc(value)

    @model_validator(mode="after")
    def _canonical_bonds(self) -> Self:
        unique: dict[tuple[int, int, _Shift], PeriodicBond] = {}
        for bond in self.bonds:
            bond._check_context(self.n_atoms, self.pbc)
            edge = bond.canonical()
            key = (edge.i, edge.j, edge.image_shift)
            if key in unique and unique[key].bond_order != edge.bond_order:
                raise ValueError("Conflicting bond orders for the same periodic bond")
            unique[key] = edge
        canonical = tuple(unique[key] for key in sorted(unique))
        if canonical != self.bonds:
            object.__setattr__(self, "bonds", canonical)
        return self

    def __getstate__(self) -> dict[str, Any]:
        # Pickling a queried graph should cost the same as an unqueried one.
        # The reverse edges and connected components are derived on demand.
        state = super().__getstate__()
        state["__dict__"] = {name: getattr(self, name) for name in type(self).model_fields}
        return state

    @cached_property
    def _adjacency(self) -> tuple[tuple[PeriodicBond, ...], ...]:
        rows: list[list[PeriodicBond]] = [[] for _ in range(self.n_atoms)]
        for bond in self.bonds:
            rows[bond.i].append(bond)
            rows[bond.j].append(bond.reversed())
        return tuple(
            tuple(sorted(row, key=lambda edge: (edge.j, edge.image_shift))) for row in rows
        )

    def neighbors(self, i: int) -> tuple[PeriodicBond, ...]:
        """Bonds directed away from i, including both images of a self bond."""
        index = integer_index(i, message="Expected an integer atom index")
        if not 0 <= index < self.n_atoms:
            raise IndexError("Periodic topology atom index out of range")
        return self._adjacency[index]

    def coordination(self, i: int) -> int:
        """Count adjacent images, including parallel edges."""
        return len(self.neighbors(i))

    @cached_property
    def components(self) -> tuple[PeriodicComponent, ...]:
        """Find cycle-translation ranks using a spanning tree in each component.

        The image of each new vertex is fixed by its tree path. Reaching a
        known vertex gives an integer difference between the two paths. A
        finite molecule may cross cell faces while all such differences vanish.
        """
        components: list[PeriodicComponent] = []
        images: dict[int, _Shift] = {}
        for root in range(self.n_atoms):
            if root in images:
                continue
            images[root] = _ZERO
            pending = [root]
            atoms = []
            rank = 0
            direction = normal = _ZERO
            while pending:
                i = pending.pop()
                atoms.append(i)
                for edge in self._adjacency[i]:
                    image = _add(images[i], edge.image_shift)
                    if edge.j not in images:
                        images[edge.j] = image
                        pending.append(edge.j)
                    elif rank < 3 and images[edge.j] != image:
                        # In three dimensions, exact integer cross and dot
                        # products avoid a floating-point rank tolerance.
                        loop = _add(image, _negate(images[edge.j]))
                        if rank == 0:
                            rank, direction = 1, loop
                        elif rank == 1:
                            normal = _cross(direction, loop)
                            if normal != _ZERO:
                                rank = 2
                        elif sum(a * b for a, b in zip(normal, loop, strict=True)):
                            rank = 3
            components.append(
                PeriodicComponent(atom_indices=tuple(sorted(atoms)), dimensionality=rank)
            )
        return tuple(components)

    @property
    def dimensionality(self) -> int:
        """Largest component dimensionality, or zero for an empty topology."""
        return max((component.dimensionality for component in self.components), default=0)


def _lattice_shift(offset: Sequence[int], transform: np.ndarray) -> _Shift:
    """Convert reduced-basis coefficients to original cell image indices."""
    vector = np.asarray(offset, dtype=object) @ transform
    return int(vector[0]), int(vector[1]), int(vector[2])


def _short_contact(
    start: np.ndarray, end: np.ndarray, image: _Shift, vectors: np.ndarray, cutoff: float
) -> bool:
    """Recheck original sites, allowing roundoff only in translated components."""
    coefficients = np.asarray(image, dtype=float)
    delta = end - start + coefficients @ vectors
    if np.linalg.norm(delta) > cutoff:
        return False
    if np.array_equal(start, end):
        return image != _ZERO
    scale = np.abs(coefficients) @ np.abs(vectors)
    scale += np.where(scale > 0, np.maximum(np.abs(start), np.abs(end)), 0)
    return bool(np.any(np.abs(delta) > 8 * np.finfo(float).eps * scale))


def infer_periodic_bonds(
    atoms: Sequence[int | str],
    coords: PlainQuantity,
    cell: PeriodicCell,
    *,
    cutoff: float | PlainQuantity | None = None,
    scale: float = 1.2,
) -> tuple[PeriodicBond, ...]:
    """Find all distinct atom images within a distance cutoff.

    A scalar cutoff is in angstrom. When omitted, the pair cutoff is
    scale times the sum of the RDKit covalent radii. Every returned bond
    has order one. Coincident sites are skipped. This geometric estimate
    makes no valence assignments.
    """
    return _search_periodic_bonds(atoms, coords, cell, cutoff=cutoff, scale=scale)


class _ContactLimitExceeded(ValueError):
    """A contact violates the distance or coordination limits of the caller."""


def _search_periodic_bonds(
    atoms: Sequence[int | str],
    coords: PlainQuantity,
    cell: PeriodicCell,
    *,
    cutoff: float | PlainQuantity | None,
    scale: float,
    max_coordination: int | None = None,
    min_distance: float = 0.0,
) -> tuple[PeriodicBond, ...]:
    """Apply optional physical constraints only when requested by the caller."""
    if cell.pbc is None:
        raise ValueError("Periodic bond inference requires known periodic axes")
    if (
        isinstance(atoms, (str, bytes, bytearray))
        or not isinstance(atoms, (Sequence, np.ndarray))
        or (isinstance(atoms, np.ndarray) and atoms.ndim != 1)
    ):
        raise ValueError("Expected an ordered sequence of atoms aligned with the coordinates")
    _coordinate_count(coords)
    positions = _triples(coords)
    numbers = [atomic_number(atom) for atom in atoms]
    if len(numbers) != len(positions) or 0 in numbers:
        raise ValueError("Expected one element with atomic number 1-118 per coordinate")
    factor = _positive(scale, "scale")
    radii = None
    if cutoff is not None:
        try:
            limit = cutoff.m_as("angstrom") if isinstance(cutoff, PlainQuantity) else cutoff
        except DimensionalityError as exc:
            raise ValueError("cutoff requires length units") from exc
        maximum = _positive(limit, "cutoff")
    else:
        radii = np.asarray([pt.GetRcovalent(z) for z in numbers])
        maximum = 2.0 * factor * float(radii.max(initial=0.0))
    if not numbers:
        return ()
    if not isfinite(maximum) or maximum <= 0:
        raise ValueError("Expected a finite positive bond search radius")

    # Only periodic rows enter the dual basis. This also handles a slab or
    # wire whose nonperiodic vectors are oblique to the periodic directions.
    vectors = cell.vectors.m_as("angstrom")
    basis, transform = _reduced_periodic_basis(vectors, cell.pbc)
    counts = None
    if max_coordination is not None:
        # The largest-radius site necessarily contacts its own images on
        # both sides of every sufficiently short lattice vector. Reject such
        # inputs before enumerating a potentially enormous translation box.
        first_excess = max_coordination // 2 + 1
        if np.any(np.linalg.norm(basis, axis=1) <= maximum / first_excess):
            raise _ContactLimitExceeded(f"self images alone exceed coordination {max_coordination}")
        counts = np.zeros(len(numbers), dtype=np.intp)
    xyz = positions - positions[0]
    q, r = np.linalg.qr(basis.T, mode="reduced")
    dual = np.linalg.solve(r, q.T)
    fractional = xyz @ dual.T
    wraps = _integer_shifts(np.floor(fractional))
    fractional -= wraps
    wrapped = xyz - wraps @ basis
    # Python integers avoid overflow when a large input image is expressed
    # in the unreduced, possibly highly skew, input basis.
    original = (wraps.astype(object) @ transform).tolist()

    # For a bond vector d and dual row b, abs(d . b) <= cutoff * norm(b).
    # Thus each image component is bounded by the fractional coordinate
    # spread plus that projection. No nearest-image or ±1 assumption is used.
    radius = max(maximum, min_distance) * _CUTOFF_MULTIPLIER
    reach = radius * np.linalg.norm(dual, axis=1)
    lower = fractional.min(axis=0) - reach
    upper = fractional.max(axis=0) + reach
    bounds = _integer_shifts(np.floor(fractional.max(axis=0) - lower))
    tree = KDTree(wrapped)
    # Wrapping can both split coincident sites and merge distinct ones. Only
    # the roundoff-scale candidates need a second check in the original cell.
    recheck = 32 * np.finfo(float).eps * max(np.abs(positions).max(), np.abs(vectors).max())
    result: list[PeriodicBond] = []
    for offset in product(*(range(-int(b), int(b) + 1) for b in bounds)):
        # The opposite translation is covered by reversing the bond.
        if offset < (0,) * len(offset):
            continue
        shift = _lattice_shift(offset, transform)
        if any(offset):
            target = fractional + offset
            candidates = np.flatnonzero(((target >= lower) & (target <= upper)).all(axis=1))
            if not len(candidates):
                continue
            other = KDTree(wrapped[candidates] + offset @ basis)
        else:
            candidates = np.arange(len(xyz))
            other = tree
        matches = tree.sparse_distance_matrix(other, radius, output_type="ndarray")
        i, j, distances = matches["i"], candidates[matches["j"]], matches["v"]
        keep = i < j if other is tree else np.ones(len(i), dtype=bool)
        # A geometric search skips coincident atoms, but mapping a molecular
        # graph requires distinguishable positions, even across cell faces.
        if min_distance:
            overlap = np.flatnonzero(keep & (distances <= min_distance))
            if overlap.size:
                k = overlap[0]
                raise _ContactLimitExceeded(
                    f"coincident sites {i[k]} and {j[k]} within {min_distance:g} angstrom"
                )
        limits = None if radii is None else factor * (radii[i] + radii[j]) * _CUTOFF_MULTIPLIER
        if limits is not None:
            keep &= distances <= limits
        for k in np.flatnonzero(keep & (distances <= recheck)):
            a, b = i[k], j[k]
            image = _add(shift, _add(original[a], _negate(original[b])))
            limit = radius if limits is None else float(limits[k])
            keep[k] = _short_contact(positions[a], positions[b], image, vectors, limit)
        selected_i, selected_j = i[keep], j[keep]
        if counts is not None and max_coordination is not None:
            counts += np.bincount(selected_i, minlength=len(numbers))
            counts += np.bincount(selected_j, minlength=len(numbers))
            if np.any(counts > max_coordination):
                raise _ContactLimitExceeded(
                    f"site {counts.argmax()} exceeds coordination {max_coordination}"
                )
        for a, b in zip(selected_i.tolist(), selected_j.tolist(), strict=True):
            image = _add(shift, _add(original[a], _negate(original[b])))
            result.append(PeriodicBond(i=a, j=b, image_shift=image).canonical())
    return tuple(sorted(result, key=lambda edge: (edge.i, edge.j, edge.image_shift)))
