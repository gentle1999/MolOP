"""Defer Cartesian unit conversion while checking center bounds and alignment."""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass

import numpy as np
from pint.facets.plain import PlainQuantity

from molop.io.base_models.DataClasses import GaussianBasis
from molop.unit import atom_ureg
from molop.utils.arrays import all_finite, arrays_equal
from molop.utils.types import PintArrayNx3


ANGSTROM_TO_BOHR = atom_ureg.Quantity(1.0, "angstrom").m_as("bohr")
_BLOCK_ROWS = 4096


def angstrom(positions: PlainQuantity) -> np.ndarray:
    # Preserve the original conversion sequence through float64 angstroms,
    # including for float32 inputs given in another length unit.
    return np.asarray(positions.m_as("angstrom"), dtype=float)


def bohr(positions: PlainQuantity) -> np.ndarray:
    return angstrom(positions) * ANGSTROM_TO_BOHR


def same_positions(a: PintArrayNx3, b: PintArrayNx3) -> bool:
    if a.shape != b.shape:
        return False
    for first in range(0, len(a), _BLOCK_ROWS):
        rows = slice(first, first + _BLOCK_ROWS)
        if not arrays_equal(angstrom(a[rows]), angstrom(b[rows])):
            return False
    return True


def _bounds(array: np.ndarray) -> np.ndarray:
    if not len(array):
        return np.empty((0, 3))
    return np.stack((array.min(axis=0), array.max(axis=0)))


def bohr_bounds(positions: PintArrayNx3) -> np.ndarray:
    """A linear length conversion attains its extrema at the source extrema."""
    endpoints = type(positions)(_bounds(positions.magnitude), positions.units)
    with np.errstate(over="ignore", invalid="ignore"):
        bounds = bohr(endpoints)
    if not all_finite(bounds):
        raise ValueError("Expected finite Cartesian coordinates in bohr")
    return bounds


@dataclass(frozen=True, eq=False)
class _ShellMap:
    """Map each atom to its last shell, leaving atoms without shells in frame order."""

    coordinates: np.ndarray
    by_atom: np.ndarray

    def blocks(
        self, source: PintArrayNx3, original: np.ndarray | None = None
    ) -> Iterator[tuple[slice, np.ndarray]]:
        for first in range(0, len(source), _BLOCK_ROWS):
            rows = slice(first, first + _BLOCK_ROWS)
            shells = self.by_atom[rows]
            assigned = shells >= 0
            if assigned.all():
                points = self.coordinates[shells].astype(float, copy=False)
            else:
                points = bohr(source[rows]) if original is None else original[rows].copy()
                points[assigned] = self.coordinates[shells[assigned]]
            yield rows, points

    def bounds(self, source: PintArrayNx3) -> np.ndarray:
        # A correction can move the old minimum inward, so both extremes
        # must be reduced again over exactly the centers used by the renderer.
        low, high = np.full(3, np.inf), np.full(3, -np.inf)
        for _, points in self.blocks(source):
            np.minimum(low, points.min(axis=0), out=low)
            np.maximum(high, points.max(axis=0), out=high)
        return np.stack((low, high))


@dataclass(frozen=True, eq=False)
class OrbitalCenters:
    """Keep the original geometry for Cube headers and any more precise basis centers."""

    source: PintArrayNx3
    bounds: np.ndarray
    shells: _ShellMap | None = None

    def coordinates(self, original: np.ndarray | None = None) -> np.ndarray:
        if self.shells is None:
            return bohr(self.source) if original is None else original
        result = np.empty(self.source.shape)
        for rows, points in self.shells.blocks(self.source, original):
            result[rows] = points
        return result


def orbital_centers(positions: PintArrayNx3, basis: GaussianBasis) -> OrbitalCenters:
    bounds = bohr_bounds(positions)
    shells = None
    if basis.shell_coordinates is not None:
        # A Gaussian log can round the centers relative to its FCHK. Use
        # checkpoint precision after the same 1e-5 Å check as the sidecar
        # reader. Never move an off-center basis onto an atom.
        for start in range(0, len(basis.functions), _BLOCK_ROWS):
            block = basis.functions[start : start + _BLOCK_ROWS]
            atom_ids = [fn.center_index for fn in block]
            shell_ids = [fn.shell_index for fn in block]
            centers = basis.shell_coordinates[shell_ids]
            atoms = angstrom(positions[atom_ids])
            if not np.allclose(centers.m_as("angstrom"), atoms, atol=1e-5, rtol=0):
                raise ValueError("Gaussian shell coordinates differ from the frame centers")
            if shells is None:
                if arrays_equal(centers.m_as("bohr"), atoms * ANGSTROM_TO_BOHR):
                    continue
                # The smallest signed type holding -N also holds the -1
                # sentinel and all shell indices from 0 through N - 1.
                dtype = np.min_scalar_type(-len(basis.shell_coordinates))
                shells = _ShellMap(
                    basis.shell_coordinates.m_as("bohr"),
                    np.full(len(positions), -1, dtype=dtype),
                )
            shells.by_atom[atom_ids] = shell_ids
        if shells is not None:
            bounds = shells.bounds(positions)
    return OrbitalCenters(positions, bounds, shells)
