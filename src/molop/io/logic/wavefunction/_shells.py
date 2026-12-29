"""Convert atomic orbital columns to contractions or Cartesian primitives."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Callable, Iterator
from dataclasses import dataclass
from functools import cache

import numpy as np

from molop.io.base_models.DataClasses import GaussianBasis
from molop.io.logic.wavefunction._gaussian import (
    Powers,
    cartesian_order,
    primitive_norm,
    solid_harmonics,
)
from molop.io.logic.wavefunction.parsers._basis import ANGULAR, components


@dataclass
class Shell:
    """A single radial contraction on normalized primitives in target component order."""

    center: int
    degree: int
    pure: bool
    exponents: np.ndarray
    weights: np.ndarray
    coefficients: np.ndarray
    scale: float = 1.0


ComponentOrder = Callable[[int], tuple[Powers, ...]]


@cache
def _phase_conventions() -> dict[str, tuple[slice, dict[int, Powers]]]:
    from molop.io.codecs.catalog import builtin_declarations

    return {
        phase: values
        for rules in builtin_declarations("_basis_conventions", "PHASE_CONVENTIONS")
        for phase, values in rules.items()
    }


@dataclass(frozen=True, slots=True)
class _Contraction:
    center: int
    degree: int
    pure: bool
    radial: slice
    columns: tuple[int, ...]
    cartesian: tuple[Powers, ...]
    scale: float


@dataclass(frozen=True, eq=False)
class BasisLayout:
    """Validated column layout and source radial arrays, before numerical expansion."""

    exponents: np.ndarray
    weights: np.ndarray
    normalization: str
    spherical_phase: str
    contractions: tuple[_Contraction, ...] = ()
    primitives: tuple[tuple[int, Powers, int], ...] = ()

    @property
    def expanded_count(self) -> int:
        return len(self.primitives) or sum(
            (shell.radial.stop - shell.radial.start) * len(shell.cartesian)
            for shell in self.contractions
        )


def plan_basis(
    basis: GaussianBasis,
    *,
    component_order: ComponentOrder = cartesian_order,
    expand: bool = False,
) -> BasisLayout:
    """Check each source column once, without normalizing or expanding coefficients."""
    # These views are only read. Keep version tracking on the owning fields,
    # not on the many temporary arrays created by shell normalization.
    alpha = np.asarray(basis.exponents.m_as("bohr**-2"))
    weights = np.asarray(basis.contraction_coefficients)
    if basis.normalization == "included_in_mo_coefficients":
        primitives = []
        for fn in basis.functions:
            if fn.cartesian_powers is None or fn.primitive_count != 1 or fn.scale_factor != 1:
                raise ValueError("Primitive columns must be uncontracted Cartesian Gaussians")
            primitives.append((fn.center_index, fn.cartesian_powers, fn.primitive_start))
        return BasisLayout(
            alpha, weights, basis.normalization, basis.spherical_phase, primitives=tuple(primitives)
        )
    # A combined SP record has two independent radial contractions.
    groups: dict[tuple[int, int, int], list[int]] = defaultdict(list)
    for i, fn in enumerate(basis.functions):
        groups[fn.center_index, fn.shell_index, fn.angular_momentum].append(i)
    contractions = []
    for (center, _, degree), indices in sorted(groups.items()):
        if degree >= len(ANGULAR):
            raise ValueError(f"Unsupported Gaussian angular momentum {degree}")
        first = basis.functions[indices[0]]
        cartesian = component_order(degree)
        pure = first.spherical_m is not None
        if expand and first.scale_factor != 1:
            raise ValueError("Primitive expansion requires unit Gaussian shell scale factors")
        order: list[tuple[Powers | None, int | None]]
        if pure and degree < 2:
            # The real p harmonics +1, -1, 0 correspond to x, y, z.
            order = [(None, m) for m in ((0,) if degree == 0 else (1, -1, 0))]
            pure = False
        elif pure:
            order = list(components(ANGULAR[degree], True))
        else:
            order = [(xyz, None) for xyz in cartesian]
        columns = {}
        radial = first.primitive_slice
        for i in indices:
            fn = basis.functions[i]
            if fn.primitive_slice != radial or fn.scale_factor != first.scale_factor:
                raise ValueError(
                    "Components of one Gaussian shell must share its radial contraction"
                )
            columns[fn.cartesian_powers, fn.spherical_m] = i
        if len(indices) != len(order) or set(columns) != set(order):
            raise ValueError("Incomplete or repeated Gaussian angular components")

        if expand and basis.normalization == "shell_normalized" and not weights[radial].any():
            raise ValueError("Invalid Gaussian contraction norm")
        contractions.append(
            _Contraction(
                center,
                degree,
                pure,
                radial,
                tuple(columns[key] for key in order),
                cartesian,
                first.scale_factor,
            )
        )
    return BasisLayout(
        alpha, weights, basis.normalization, basis.spherical_phase, contractions=tuple(contractions)
    )


def contracted_shells(
    basis: BasisLayout, coefficients: np.ndarray, *, expand: bool = False
) -> Iterator[Shell]:
    """Apply phase conventions and radial normalization only during rendering."""
    for shell in basis.contractions:
        degree, pure = shell.degree, shell.pure
        mo = coefficients[:, shell.columns]
        alpha = basis.exponents[shell.radial]
        weights = basis.weights[shell.radial]
        reference = (degree, 0, 0)
        convention = _phase_conventions().get(basis.spherical_phase) if pure else None
        if convention is not None:
            reverse, powers = convention
            mo[:, reverse] *= -1
            reference = powers.get(degree, reference)
        if basis.normalization == "shell_normalized":
            if not pure and degree >= 2:
                # Some bases use the x**l normalization throughout a shell. Convert
                # mixed components (xy, xyz, ...) to unit Cartesian functions.
                unit = np.ones(1)
                reference_norm = primitive_norm(unit, (degree, 0, 0))
                mo *= np.concatenate(
                    [reference_norm / primitive_norm(unit, xyz) for xyz in shell.cartesian]
                )
            if expand:
                # Absorb radial normalization in uncontracted MO coefficients.
                pair = alpha[:, None]
                overlap = (2 * np.sqrt(pair * alpha) / (pair + alpha)) ** (degree + 1.5)
                norm2 = weights @ overlap @ weights
                if not norm2 > 0:
                    raise ValueError("Invalid Gaussian contraction norm")
                weights = weights / np.sqrt(norm2)
        if basis.normalization == "included_in_contraction_coefficients":
            weights = weights / primitive_norm(alpha, reference)
        yield Shell(shell.center, degree, pure, alpha, weights, mo, shell.scale)


def primitive_columns(
    basis: BasisLayout, coefficients: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Retain input column order and avoid normalizing primitive MOs a second time."""
    centers, monomials, indices = zip(*basis.primitives, strict=True)
    selected = np.asarray(indices)
    weights = basis.weights[selected]
    if not np.all(weights == 1):
        coefficients = coefficients * weights
    return (
        np.asarray(centers),
        np.asarray(monomials),
        basis.exponents[selected],
        coefficients,
    )


def expand_primitives(
    basis: BasisLayout, coefficients: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return zero-based centers, Cartesian powers, exponents and MO rows."""
    if basis.primitives:
        return primitive_columns(basis, coefficients)

    centers, exponents, blocks = [], [], []
    monomials: list[Powers] = []
    for layout, shell in zip(
        basis.contractions, contracted_shells(basis, coefficients, expand=True), strict=True
    ):
        order = layout.cartesian
        alpha = shell.exponents
        mo = shell.coefficients
        if shell.pure:
            mo = mo @ solid_harmonics(shell.degree, order)
            norms = primitive_norm(alpha, (shell.degree, 0, 0))[:, None]
        else:
            norms = np.column_stack([primitive_norm(alpha, xyz) for xyz in order])
        radial = shell.weights[:, None] * norms
        # Each primitive is followed by all its Cartesian components.
        block = mo[:, None, :] * radial[None, :, :]
        # Zero selected rows are valid when a closed shell has zero spin density.
        blocks.append(block.reshape(len(mo), len(alpha) * len(order)))
        centers.extend([shell.center] * (len(alpha) * len(order)))
        monomials.extend(order * len(alpha))
        exponents.append(np.repeat(alpha, len(order)))
    return np.asarray(centers), np.asarray(monomials), np.concatenate(exponents), np.hstack(blocks)
