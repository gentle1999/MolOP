"""Assemble contracted columns for different Cartesian and pure AO orders."""

from __future__ import annotations

from collections.abc import Iterator, Sequence
from dataclasses import dataclass, field
from typing import Literal

import numpy as np

from molop.io.base_models.DataClasses import GaussianBasis, GaussianBasisFunction
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.wavefunction.parsers._common import atomic_number, powers
from molop.unit import atom_ureg


ANGULAR = "spdfghiklm"
_ORCA_AO = MolOPPattern(
    content_pattern=r"^\s*(?P<center>\d+)\s*(?P<symbol>[A-Za-z]+)\s+(?P<label>.+)$"
)


def orca_ao(label: str, atoms: list[int]) -> tuple[int, str] | None:
    """Split a native ORCA AO name into center and local function label."""
    match = _ORCA_AO.match(label)
    if not match:
        return None
    center = int(match.group("center"))
    if center >= len(atoms) or atomic_number(match.group("symbol")) != atoms[center]:
        raise ValueError(f"ORCA AO label {label!r} does not match its atom")
    return center, match.group("label").strip()


Convention = Literal["gaussian", "molden", "orca"]
_CARTESIAN = {
    "s": ("",),
    "p": ("x", "y", "z"),
    "d": ("xx", "yy", "zz", "xy", "xz", "yz"),
    "f": ("xxx", "yyy", "zzz", "xyy", "xxy", "xxz", "xzz", "yzz", "yyz", "xyz"),
    "g": (
        "xxxx",
        "yyyy",
        "zzzz",
        "xxxy",
        "xxxz",
        "xyyy",
        "yyyz",
        "xzzz",
        "yzzz",
        "xxyy",
        "xxzz",
        "yyzz",
        "xxyz",
        "xyyz",
        "xyzz",
    ),
}


# WFN f components 14..19 differ from Molden. Type 36 begins the h shell.
WFN_COMPONENTS = (
    *_CARTESIAN["s"],
    *_CARTESIAN["p"],
    *_CARTESIAN["d"],
    "xxx",
    "yyy",
    "zzz",
    "xxy",
    "xxz",
    "yyz",
    "xyy",
    "xzz",
    "yzz",
    "xyz",
    *_CARTESIAN["g"],
    *("x" * x + "y" * y + "z" * (5 - x - y) for x in range(6) for y in range(6 - x)),
)


def components(
    shell: str, pure: bool, order: Convention
) -> Iterator[tuple[tuple[int, int, int] | None, int | None]]:
    angular = ANGULAR.index(shell)
    if pure and angular >= 2:
        yield None, 0
        for m in range(1, angular + 1):
            yield None, m
            yield None, -m
    elif order == "gaussian" and angular >= 4:
        for x in range(angular + 1):
            for y in range(angular + 1 - x):
                yield (x, y, angular - x - y), None
    elif shell in _CARTESIAN:
        labels = ("z", "x", "y") if shell == "p" and order == "orca" else _CARTESIAN[shell]
        for component in labels:
            yield powers(component), None
    else:
        raise ValueError(f"Unsupported {order} Cartesian shell {shell!r}")


@dataclass
class BasisBuilder:
    order: Convention
    functions: list[GaussianBasisFunction] = field(default_factory=list)
    exponents: list[float] = field(default_factory=list)
    coefficients: list[float] = field(default_factory=list)
    shell_count: int = 0

    def add(
        self,
        center: int,
        shells: str,
        primitives: Sequence[Sequence[float]],
        *,
        pure: bool = False,
        scale: float = 1.0,
    ) -> None:
        if (
            shells not in (*ANGULAR, "sp")
            or not primitives
            or any(len(row) != len(shells) + 1 for row in primitives)
        ):
            raise ValueError(f"Invalid contraction for {shells} shell")
        # SP shares an exponent column but has separate s and p contractions.
        for column, shell in enumerate(shells, start=1):
            start = len(self.exponents)
            self.exponents.extend(row[0] for row in primitives)
            self.coefficients.extend(row[column] for row in primitives)
            for cartesian, m in components(shell, pure, self.order):
                self.functions.append(
                    GaussianBasisFunction(
                        center_index=center,
                        shell_index=self.shell_count,
                        primitive_start=start,
                        primitive_count=len(primitives),
                        angular_momentum=ANGULAR.index(shell),
                        cartesian_powers=cartesian,
                        spherical_m=m,
                        scale_factor=scale,
                    )
                )
        self.shell_count += 1

    def build(self, *, shell_coordinates: np.ndarray | None = None) -> GaussianBasis:
        return GaussianBasis(
            functions=self.functions,
            shell_coordinates=shell_coordinates * atom_ureg.bohr
            if shell_coordinates is not None
            else None,
            spherical_phase="orca" if self.order == "orca" else "standard",
            normalization="source" if self.order == "molden" else "normalized_primitives",
            exponents=np.asarray(self.exponents) * atom_ureg.Unit("bohr**-2"),
            contraction_coefficients=np.asarray(self.coefficients),
        )
