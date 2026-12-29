"""Evaluate real, molecular Gaussian orbitals and their densities in atomic units."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Literal

import numpy as np

from molop.io.base_models.DataClasses import Wavefunction
from molop.io.codec_exceptions import MissingExportData
from molop.io.logic.wavefunction._orbitals import (
    nonzero_rows,
    validated_wavefunction,
    wavefunction_centers,
)
from molop.io.logic.wavefunction._positions import OrbitalCenters
from molop.io.logic.wavefunction._requirements import FIELD_REQUIREMENTS
from molop.io.logic.wavefunction._shells import BasisLayout, expand_primitives, plan_basis
from molop.utils.arrays import all_finite, iter_array_chunks
from molop.utils.functions import integer_index


_WORK_BYTES = 16 * 1024**2


def _spin_labels(frame: object, wf: Wavefunction) -> Sequence[str]:
    """Validate labels now. An empty sequence denotes a known closed shell."""
    assert wf.occupations is not None
    if wf.spin_resolved or {"alpha", "beta"}.issubset(wf.spins):
        if all(spin in ("alpha", "beta") for spin in wf.spins):
            if wf.occupations.max() > 1:
                raise ValueError("A spin orbital cannot have occupation above one")
            return wf.spins
    elif getattr(frame, "multiplicity", None) in (None, 1) and all(
        np.all((block == 0) | (block == 2)) for block in iter_array_chunks(wf.occupations)
    ):
        return ()
    raise MissingExportData(
        "Spin density requires explicit alpha and beta channels or a closed shell",
        "wavefunction.spins",
        hint="Use spin-resolved orbitals or request the total electron density.",
    )


@dataclass(frozen=True, eq=False)
class PreparedField:
    """A fixed set of Cartesian primitive coefficients, reusable across point batches."""

    centers: np.ndarray
    orientation: Literal["source", "input", "standard"]
    nuclear_charges: tuple[float, ...]
    _atom_indices: np.ndarray
    _alpha: np.ndarray
    _factors: tuple[tuple[int, np.ndarray], ...]
    _coefficients: np.ndarray
    _weights: np.ndarray | None

    def _amplitudes(self, points: np.ndarray) -> np.ndarray:
        # Share all radial distances for primitives centered on the same atom.
        delta = points[None, :, :] - self.centers[:, None, :]
        squared = np.einsum("api,api->ap", delta, delta)
        values = squared[self._atom_indices]
        values *= -self._alpha[:, None]
        np.exp(values, out=values)
        # A column for x²y appears twice for x and once for y. Avoid power
        # arrays of shape (n_primitives, n_points, 3) and evaluating 0**0.
        for axis, rows in self._factors:
            values[rows] *= delta[self._atom_indices[rows], :, axis]
        return (self._coefficients @ values).T

    def evaluate(self, points: np.ndarray) -> np.ndarray:
        """Sample a (K, 3) array of bohr positions, retaining requested MO order."""
        if (
            not isinstance(points, np.ndarray)
            or points.ndim != 2
            or points.shape[1] != 3
            or points.dtype.kind not in "iuf"
            or np.ma.is_masked(points)
            or not all_finite(points)
        ):
            raise ValueError("Expected finite real points in bohr with shape (K, 3)")
        nmo, nprim = self._coefficients.shape
        shape = (len(points), nmo) if self._weights is None else (len(points),)
        result = np.empty(shape)
        if nmo == 0:
            result.fill(0)
            return result
        # Bound temporary arrays independently of the outer Cube sampling loop.
        # delta + squared, primitives with two gathers, and MO amplitudes.
        block = max(1, _WORK_BYTES // (8 * (4 * len(self.centers) + 3 * nprim + nmo)))
        with np.errstate(over="raise", invalid="raise", under="ignore"):
            try:
                for start in range(0, len(points), block):
                    selection = slice(start, start + block)
                    amplitudes = self._amplitudes(points[selection].astype(float, copy=False))
                    if self._weights is None:
                        result[selection] = amplitudes
                    else:
                        np.square(amplitudes, out=amplitudes)
                        result[selection] = amplitudes @ self._weights
            except FloatingPointError as exc:
                raise ValueError("Non-finite Gaussian field values") from exc
        if not all_finite(result):
            raise ValueError("Non-finite Gaussian field values")
        return result


@dataclass(frozen=True, eq=False)
class FieldInput:
    """Source MO arrays and a deferred selection for field evaluation."""

    atoms: Sequence[int]
    centers: OrbitalCenters
    orientation: Literal["source", "input", "standard"]
    nuclear_charges: np.ndarray
    basis: BasisLayout
    coefficients: np.ndarray
    orbitals: tuple[int, ...] | None
    occupations: np.ndarray | None
    spin_labels: Sequence[str] | None

    def selected(self) -> tuple[np.ndarray, np.ndarray | None]:
        """Materialize sparse or reordered rows only when sampling starts."""
        if self.orbitals is not None:
            indices = self.orbitals
            rows = (
                slice(indices[0], indices[0] + len(indices))
                if all(i == indices[0] + k for k, i in enumerate(indices))
                else np.asarray(indices)
            )
            return self.coefficients[rows].astype(float, copy=False), None
        if self.spin_labels is not None and not self.spin_labels:
            return self.coefficients[:0].astype(float, copy=False), np.empty(0)
        assert self.occupations is not None
        rows = nonzero_rows(self.occupations)
        weights = self.occupations[rows].astype(float, copy=False)
        if self.spin_labels is not None:
            signs = np.fromiter(
                (-1.0 if spin == "beta" else 1.0 for spin in self.spin_labels),
                dtype=float,
                count=len(self.spin_labels),
            )
            weights = weights * signs[rows]
        return self.coefficients[rows].astype(float, copy=False), weights


def field_input(
    frame: object,
    *,
    field: Literal["electron_density", "spin_density", "orbital"],
    orbitals: tuple[int, ...] | None = None,
) -> FieldInput:
    """Check the field and select its inputs without expanding any primitive."""
    if field not in FIELD_REQUIREMENTS:
        raise ValueError(f"Unsupported Gaussian field {field!r}")
    mode = FIELD_REQUIREMENTS[field]
    if missing := mode.missing_args({"field": field, "orbitals": orbitals or None}):
        raise MissingExportData("Orbital sampling requires at least one orbital index", *missing)
    if orbitals is not None and "orbitals" not in mode.allowed_args:
        raise ValueError("Orbital indices are only valid for an orbital field")
    wf = validated_wavefunction(getattr(frame, "wavefunction", None), mode=mode)
    assert wf.basis is not None
    if wf.basis.normalization == "source":
        raise MissingExportData(
            "Cannot sample Gaussian primitives of unknown normalization",
            "wavefunction.basis.normalization",
        )
    if any(fn.scale_factor != 1 for fn in wf.basis.functions):
        raise ValueError("Gaussian field evaluation requires unit shell scale factors")
    if wf.orientation == "unknown":
        raise MissingExportData("Unknown wavefunction orientation", "wavefunction.orientation")
    atoms, centers = wavefunction_centers(frame, wf, mode)
    labels = None
    if orbitals is not None:
        indices = [integer_index(i, message="Expected integer orbital indices") for i in orbitals]
        if any(i < 0 or i >= wf.n_orbitals for i in indices):
            raise ValueError(f"Orbital indices must be in [0, {wf.n_orbitals})")
        if len(set(indices)) != len(indices):
            raise ValueError("Expected distinct orbital indices")
        orbitals = tuple(indices)
    else:
        assert wf.occupations is not None
        if field == "spin_density":
            labels = _spin_labels(frame, wf)
    # Only expand participating orbitals. For an identically zero density
    # still validate the radial and angular layout, without evaluating any MO.
    return FieldInput(
        atoms=atoms,
        centers=centers,
        orientation=wf.orientation,
        nuclear_charges=wf.nuclear_charges,
        basis=plan_basis(wf.basis, expand=True),
        coefficients=wf.coefficients,
        orbitals=orbitals,
        occupations=wf.occupations,
        spin_labels=labels,
    )


def expand_field(data: FieldInput, *, original: np.ndarray | None = None) -> PreparedField:
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        try:
            coefficients, weights = data.selected()
            atoms, exponents, alpha, matrix = expand_primitives(data.basis, coefficients)
        except FloatingPointError as exc:
            raise ValueError("Non-finite Gaussian primitive coefficients") from exc
    if not all_finite(matrix):
        raise ValueError("Non-finite Gaussian primitive coefficients")
    factors = tuple(
        (axis, np.flatnonzero(exponents[:, axis] > level))
        for axis in range(3)
        for level in range(int(exponents[:, axis].max()))
    )
    return PreparedField(
        centers=data.centers.coordinates(original),
        orientation=data.orientation,
        nuclear_charges=tuple(float(z) for z in data.nuclear_charges),
        _atom_indices=atoms,
        _alpha=alpha,
        _factors=factors,
        _coefficients=matrix,
        _weights=weights,
    )


def prepare_field(
    frame: object,
    *,
    field: Literal["electron_density", "spin_density", "orbital"],
    orbitals: tuple[int, ...] | None = None,
) -> PreparedField:
    """Expand selected real orbitals once, using global zero-based MO row indices."""
    return expand_field(field_input(frame, field=field, orbitals=orbitals))
