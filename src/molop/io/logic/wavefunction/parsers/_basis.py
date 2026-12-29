"""Assemble contracted columns for different Cartesian and pure AO orders."""

from __future__ import annotations

from collections.abc import Iterator, Sequence
from dataclasses import dataclass, field
from typing import Literal

import numpy as np

from molop.io.base_models.DataClasses import GaussianBasis, GaussianBasisFunction
from molop.io.logic.wavefunction.parsers._common import powers
from molop.unit import atom_ureg


ANGULAR = "spdfghiklm"
HighLOrder = Literal["tabulated", "lexicographic"]
POrder = Literal["xyz", "zxy"]
CARTESIAN_COMPONENTS = {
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


def components(
    shell: str, pure: bool, *, high_l_order: HighLOrder = "tabulated", p_order: POrder = "xyz"
) -> Iterator[tuple[tuple[int, int, int] | None, int | None]]:
    angular = ANGULAR.index(shell)
    if pure and angular >= 2:
        yield None, 0
        for m in range(1, angular + 1):
            yield None, m
            yield None, -m
    elif high_l_order == "lexicographic" and angular >= 4:
        for x in range(angular + 1):
            for y in range(angular + 1 - x):
                yield (x, y, angular - x - y), None
    elif shell in CARTESIAN_COMPONENTS:
        labels = tuple(p_order) if shell == "p" else CARTESIAN_COMPONENTS[shell]
        for component in labels:
            yield powers(component), None
    else:
        raise ValueError(f"Unsupported {high_l_order} Cartesian shell {shell!r}")


@dataclass(kw_only=True)
class BasisBuilder:
    """Build AO columns in the order and normalization reported by the reader."""

    high_l_order: HighLOrder = "tabulated"
    p_order: POrder = "xyz"
    spherical_phase: Literal["standard", "orca"] = "standard"
    normalization: Literal["source", "normalized_primitives"] = "normalized_primitives"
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
            for cartesian, m in components(
                shell, pure, high_l_order=self.high_l_order, p_order=self.p_order
            ):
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
            spherical_phase=self.spherical_phase,
            normalization=self.normalization,
            exponents=np.asarray(self.exponents) * atom_ureg.Unit("bohr**-2"),
            contraction_coefficients=np.asarray(self.coefficients),
        )
