"""Normalization and angular transformations for real Gaussian basis functions."""

from __future__ import annotations

from functools import cache
from math import comb, factorial, prod, sqrt

import numpy as np

from molop.io.logic.wavefunction.parsers._basis import ANGULAR, WFN_COMPONENTS, components
from molop.io.logic.wavefunction.parsers._common import powers


Powers = tuple[int, int, int]
WFN_TYPES = {powers(label): code for code, label in enumerate(WFN_COMPONENTS, start=1)}


def primitive_norm(alpha: np.ndarray, xyz: Powers) -> np.ndarray:
    """Normalization of the 3D primitive x**i y**j z**k exp(-alpha r²)."""
    denominator = prod(prod(range(1, 2 * power, 2)) for power in xyz)
    return (2 * alpha / np.pi) ** 0.75 * (4 * alpha) ** (sum(xyz) / 2) / sqrt(denominator)


@cache
def cartesian_order(degree: int, *, wfn: bool) -> tuple[Powers, ...]:
    if wfn:
        return tuple(xyz for xyz in WFN_TYPES if sum(xyz) == degree)
    return tuple(xyz for xyz, _ in components(ANGULAR[degree], False, "molden") if xyz is not None)


@cache
def solid_harmonics(degree: int) -> np.ndarray:
    """Map real spherical MOs (0, +1, -1, ...) to WFN Cartesian monomials.

    Expand the associated Legendre polynomial in z and r². The real and
    imaginary parts of (x+i y)**m supply the cosine and sine components.
    The radial primitive normalization is applied separately, once per shell.
    """
    order = cartesian_order(degree, wfn=True)
    matrix = np.zeros((2 * degree + 1, len(order)))
    for m in range(degree + 1):
        scale = sqrt((2 if m else 1) * factorial(degree - m) / factorial(degree + m))
        for k in range((degree - m) // 2 + 1):
            coef = (
                scale
                * (-1) ** k
                * factorial(2 * degree - 2 * k)
                / (2**degree * factorial(k) * factorial(degree - k) * factorial(degree - m - 2 * k))
            )
            for y in range(m + 1):
                row = 2 * m - int(m > 0 and y % 2 == 0)
                term = coef * comb(m, y) * (-1) ** (y // 2)
                # Multinomial expansion of (x² + y² + z²)**k.
                for i in range(k + 1):
                    for j in range(k - i + 1):
                        xyz = (m - y + 2 * i, y + 2 * j, degree - m - 2 * (i + j))
                        matrix[row, order.index(xyz)] += term * comb(k, i) * comb(k - i, j)
    return matrix


@cache
def molden_cartesian_transform(degree: int) -> np.ndarray:
    """Represent a pure shell on normalized Cartesian functions in Molden order."""
    source = cartesian_order(degree, wfn=True)
    target = cartesian_order(degree, wfn=False)
    matrix = solid_harmonics(degree)[:, [source.index(xyz) for xyz in target]]
    # At fixed degree, the ratio of angular norms is independent of alpha.
    unit = np.ones(1)
    norms = np.concatenate([primitive_norm(unit, xyz) for xyz in target])
    return matrix * primitive_norm(unit, (degree, 0, 0)) / norms
