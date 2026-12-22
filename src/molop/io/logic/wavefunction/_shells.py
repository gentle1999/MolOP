"""Convert the source AO axis into Molden shells or WFN primitive columns."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterator
from dataclasses import dataclass

import numpy as np

from molop.io.base_models.DataClasses import GaussianBasis
from molop.io.logic.wavefunction._gaussian import (
    WFN_TYPES,
    Powers,
    cartesian_order,
    molden_cartesian_transform,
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


def _contracted(basis: GaussianBasis, coefficients: np.ndarray, *, wfn: bool) -> Iterator[Shell]:
    # A combined SP record has two independent radial contractions.
    groups: dict[tuple[int, int, int], list[int]] = defaultdict(list)
    for i, fn in enumerate(basis.functions):
        groups[fn.center_index, fn.shell_index, fn.angular_momentum].append(i)
    exponents = basis.exponents.m_as("bohr**-2")
    for (center, _, degree), indices in sorted(groups.items()):
        first = basis.functions[indices[0]]
        pure = first.spherical_m is not None
        if degree > (5 if wfn else 4):
            raise ValueError(
                f"{'WFN' if wfn else 'Molden'} cannot represent angular momentum {degree}"
            )
        if wfn and first.scale_factor != 1:
            raise ValueError("WFN conversion requires unit Gaussian shell scale factors")
        order: list[tuple[Powers | None, int | None]]
        if pure and degree < 2:
            # The real p harmonics +1, -1, 0 correspond to x, y, z.
            order = [(None, m) for m in ((0,) if degree == 0 else (1, -1, 0))]
            pure = False
        elif pure:
            order = list(components(ANGULAR[degree], True, "molden"))
        else:
            order = [(xyz, None) for xyz in cartesian_order(degree, wfn=wfn)]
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
        mo = coefficients[:, [columns[key] for key in order]]
        alpha = exponents[radial]
        weights = basis.contraction_coefficients[radial]
        if basis.spherical_phase == "orca" and pure:
            # ORCA reverses the real harmonics with |m| = 3 or 4.
            mo[:, 5:9] *= -1
        if basis.normalization == "shell_normalized":
            if not pure and degree >= 2:
                # Psi4 uses the x**l normalization throughout a shell. Convert
                # mixed components (xy, xyz, ...) to unit Cartesian functions.
                unit = np.ones(1)
                reference_norm = primitive_norm(unit, (degree, 0, 0))
                mo *= np.concatenate(
                    [
                        reference_norm / primitive_norm(unit, xyz)
                        for xyz, _ in order
                        if xyz is not None
                    ]
                )
            if wfn:
                # PRINT_MOS lists input contractions. WFN absorbs the radial
                # normalization in each uncontracted MO coefficient.
                pair = alpha[:, None]
                overlap = (2 * np.sqrt(pair * alpha) / (pair + alpha)) ** (degree + 1.5)
                norm2 = weights @ overlap @ weights
                if not norm2 > 0:
                    raise ValueError("Invalid Gaussian contraction norm")
                weights = weights / np.sqrt(norm2)
        if basis.normalization == "included_in_contraction_coefficients":
            # orca_2mkl uses the xy, xyz and xxyz primitive norms for pure d/f/g.
            reference = (degree, 0, 0)
            if basis.spherical_phase == "orca" and pure:
                reference = {2: (1, 1, 0), 3: (1, 1, 1), 4: (2, 1, 1)}.get(degree, reference)
            weights = weights / primitive_norm(alpha, reference)
        yield Shell(center, degree, pure, alpha, weights, mo, first.scale_factor)


def _primitive_columns(
    basis: GaussianBasis, coefficients: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Retain WFN column order and avoid normalizing primitive MOs a second time."""
    centers, types, indices = [], [], []
    for fn in basis.functions:
        if fn.cartesian_powers not in WFN_TYPES or fn.primitive_count != 1 or fn.scale_factor != 1:
            raise ValueError("WFN primitive columns must be uncontracted Cartesian Gaussians")
        centers.append(fn.center_index + 1)
        types.append(WFN_TYPES[fn.cartesian_powers])
        indices.append(fn.primitive_start)
    weights = basis.contraction_coefficients[indices]
    if not np.all(weights == 1):
        coefficients = coefficients * weights
    return (
        np.asarray(centers),
        np.asarray(types),
        basis.exponents.m_as("bohr**-2")[indices],
        coefficients,
    )


def molden_shells(basis: GaussianBasis, coefficients: np.ndarray) -> list[Shell]:
    if basis.normalization != "included_in_mo_coefficients":
        shells = list(_contracted(basis, coefficients, wfn=False))
        # Molden flags are global per degree. A Cartesian shell can span
        # the pure one of the same degree, so convert just those conflicts.
        cartesian = {s.degree for s in shells if not s.pure}
        for shell in shells:
            if shell.pure and shell.degree in cartesian:
                shell.coefficients = shell.coefficients @ molden_cartesian_transform(shell.degree)
                shell.pure = False
        return shells

    # WFN loses the original contractions. Form a complete, uncontracted
    # Cartesian shell at each center/exponent and sum repeated monomials.
    centers, _, alpha, matrix = _primitive_columns(basis, coefficients)
    grouped: dict[tuple[int, int, float], Shell] = {}
    for i, fn in enumerate(basis.functions):
        degree = fn.angular_momentum
        if degree > 4:
            raise ValueError(f"Molden cannot represent angular momentum {degree}")
        order = cartesian_order(degree, wfn=False)
        key = (int(centers[i]) - 1, degree, float(alpha[i]))
        if key not in grouped:
            grouped[key] = Shell(
                key[0],
                degree,
                False,
                alpha[i : i + 1],
                np.ones(1),
                np.zeros((len(matrix), len(order))),
            )
        shell = grouped[key]
        xyz = fn.cartesian_powers
        assert xyz is not None
        shell.coefficients[:, order.index(xyz)] += matrix[:, i] / primitive_norm(
            shell.exponents, xyz
        )
    return sorted(grouped.values(), key=lambda shell: (shell.center, shell.degree))


def wfn_primitives(
    basis: GaussianBasis, coefficients: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    if basis.normalization == "included_in_mo_coefficients":
        return _primitive_columns(basis, coefficients)

    centers, types, exponents, blocks = [], [], [], []
    for shell in _contracted(basis, coefficients, wfn=True):
        order = cartesian_order(shell.degree, wfn=True)
        alpha = shell.exponents
        mo = shell.coefficients
        if shell.pure:
            mo = mo @ solid_harmonics(shell.degree)
            norms = primitive_norm(alpha, (shell.degree, 0, 0))[:, None]
        else:
            norms = np.column_stack([primitive_norm(alpha, xyz) for xyz in order])
        radial = shell.weights[:, None] * norms
        # Each primitive is followed by all its Cartesian components.
        block = mo[:, None, :] * radial[None, :, :]
        blocks.append(block.reshape(len(mo), -1))
        centers.extend([shell.center + 1] * (len(alpha) * len(order)))
        types.extend([WFN_TYPES[xyz] for xyz in order] * len(alpha))
        exponents.append(np.repeat(alpha, len(order)))
    return np.asarray(centers), np.asarray(types), np.concatenate(exponents), np.hstack(blocks)
