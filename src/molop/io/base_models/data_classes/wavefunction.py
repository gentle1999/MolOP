"""Gaussian basis functions and molecular orbitals in their original column order."""

from __future__ import annotations

from typing import ClassVar, Literal

import numpy as np
from pint._typing import UnitLike
from pydantic import Field, model_validator
from typing_extensions import Self

from molop.io.base_models.Bases import BaseDataClassWithUnit
from molop.io.base_models.data_classes.orbitals import MolecularOrbitals
from molop.unit import atom_ureg
from molop.utils.arrays import all_finite, iter_array_chunks
from molop.utils.types import Array, ArrayN, Integer, PintArrayN, PintArrayNx3, SquareArray


OrbitalSpin = Literal["alpha", "beta", "alpha_beta", "unknown"]


class GaussianBasisFunction(BaseDataClassWithUnit):
    """One MO column, with a radial contraction and one angular component.

    Indices start at zero. Components in a shell may share a primitive slice.
    A Cartesian primitive with no contraction simply uses a slice of length one.
    """

    center_index: Integer = Field(ge=0)
    shell_index: Integer = Field(ge=0)
    primitive_start: Integer = Field(ge=0)
    primitive_count: Integer = Field(gt=0)
    angular_momentum: Integer = Field(ge=0)
    cartesian_powers: tuple[Integer, Integer, Integer] | None = None
    spherical_m: Integer | None = None
    scale_factor: float = Field(default=1.0, gt=0, allow_inf_nan=False)
    source_type_code: Integer | None = Field(default=None, gt=0, exclude_if=lambda x: x is None)

    @property
    def primitive_slice(self) -> slice:
        return slice(self.primitive_start, self.primitive_start + self.primitive_count)

    @model_validator(mode="after")
    def validate_component(self) -> Self:
        powers = self.cartesian_powers
        if powers is not None:
            if (
                self.spherical_m is not None
                or min(powers) < 0
                or sum(powers) != self.angular_momentum
            ):
                raise ValueError(
                    "Cartesian powers must be non-negative and sum to angular momentum"
                )
        elif self.spherical_m is None or abs(self.spherical_m) > self.angular_momentum:
            raise ValueError("A spherical component requires -l <= m <= l")
        return self


class GaussianBasis(BaseDataClassWithUnit):
    """Radial primitive data and a mapping from MO columns to Gaussian functions."""

    default_units: ClassVar[dict[str, UnitLike]] = {
        "exponents": atom_ureg.Unit("bohr**-2"),
        "shell_coordinates": atom_ureg.bohr,
    }
    set_default_units: ClassVar[bool] = True

    exponents: PintArrayN
    contraction_coefficients: ArrayN
    shell_coordinates: PintArrayNx3 | None = Field(
        default=None, description="Coordinates in shell index order when explicitly provided"
    )
    functions: list[GaussianBasisFunction] = Field(min_length=1)
    spherical_phase: Literal["standard", "orca"] = Field(
        default="standard", description="Sign convention for real solid harmonics"
    )
    normalization: Literal[
        "source",
        "normalized_primitives",
        "shell_normalized",  # Common x**l primitive factor for all Cartesian components.
        "included_in_contraction_coefficients",
        "included_in_mo_coefficients",
    ] = "source"

    @property
    def n_functions(self) -> int:
        return len(self.functions)

    @property
    def n_primitives(self) -> int:
        """Number of stored radial terms, counting a shared slice once."""
        return len(self.exponents)

    @property
    def n_shells(self) -> int:
        return max(f.shell_index for f in self.functions) + 1

    @model_validator(mode="after")
    def validate_primitives(self) -> Self:
        if any(
            not all_finite(block) or np.any(block <= 0)
            for block in iter_array_chunks(self.exponents.magnitude)
        ):
            raise ValueError("Gaussian exponents must be finite and positive")
        if len(self.contraction_coefficients) != self.n_primitives or not all_finite(
            self.contraction_coefficients
        ):
            raise ValueError("Each exponent needs a finite contraction coefficient")
        if any(f.primitive_slice.stop > self.n_primitives for f in self.functions):
            raise ValueError("Gaussian primitive range is outside the basis")
        if self.shell_coordinates is not None and (
            len(self.shell_coordinates) != self.n_shells
            or not all_finite(self.shell_coordinates.magnitude)
        ):
            raise ValueError("Gaussian shell coordinates must include one finite row per shell")
        return self


class Wavefunction(BaseDataClassWithUnit):
    """Real molecular orbitals, preserving source order and normalization.

    The coefficient matrix is indexed by orbital and then basis function.
    Source spin labels are retained even when the writer labels every
    doubly occupied spatial orbital as alpha.
    """

    default_units: ClassVar[dict[str, UnitLike]] = {"energies": atom_ureg.hartree}
    set_default_units: ClassVar[bool] = True

    source_format: str
    nuclear_charges: ArrayN = Field(description="Center charges, effective when explicitly printed")
    basis: GaussianBasis | None = Field(
        default=None, description="Absent when no radial basis was printed"
    )
    ao_labels: list[str] = Field(default_factory=list)
    ao_center_indices: list[Integer] = Field(default_factory=list)
    density_matrices: dict[str, SquareArray] = Field(
        default_factory=dict,
        description="Source-labeled densities on the two AO axes",
    )
    overlap_matrix: SquareArray | None = None
    orthonormal_basis: Array | None = Field(
        default=None,
        description="Independent orthonormal functions as rows on the original AO axis",
    )
    orientation: Literal["source", "standard", "input", "unknown"] = "source"
    orbital_kind: Literal["molecular", "natural", "unknown"] = Field(
        default="unknown", description="Kind of orbital explicitly identified by the source"
    )
    coefficients: Array
    energies: PintArrayN | None = None
    occupations: ArrayN | None = None
    spins: list[OrbitalSpin] = Field(default_factory=list)
    symmetries: list[str | None] = Field(default_factory=list)
    source_indices: list[Integer] = Field(default_factory=list)
    spin_resolved: bool = False
    spin_assignment: Literal["reported", "orbital_indices", "unknown"] = "unknown"
    occupancy_origin: Literal["observed", "electron_counts", "unknown"] = "unknown"
    virial_ratio: float | None = Field(default=None, allow_inf_nan=False)
    post_scf_norm: float | None = Field(default=None, allow_inf_nan=False)

    @property
    def n_orbitals(self) -> int:
        return int(self.coefficients.shape[0])

    @property
    def n_functions(self) -> int:
        return int(self.coefficients.shape[1])

    @property
    def electron_count(self) -> float | None:
        """Sum over the stored orbitals, which may be a selected subset."""
        return float(self.occupations.sum()) if self.occupations is not None else None

    @model_validator(mode="after")
    def validate_axes(self) -> Self:
        if not all_finite(self.nuclear_charges) or (
            self.basis is not None
            and any(f.center_index >= len(self.nuclear_charges) for f in self.basis.functions)
        ):
            raise ValueError("Gaussian basis centers must refer to the nuclear charge array")
        if (
            self.coefficients.ndim != 2
            or not self.n_functions
            or (self.basis is not None and self.n_functions != self.basis.n_functions)
        ):
            raise ValueError(
                "Wavefunction coefficients must have shape (orbitals, basis functions)"
            )
        if len(self.ao_labels) not in (0, self.n_functions) or len(self.ao_center_indices) not in (
            0,
            self.n_functions,
        ):
            raise ValueError("AO labels and centers must match the basis function count")
        for i, center in enumerate(self.ao_center_indices):
            if not 0 <= center < len(self.nuclear_charges) or (
                self.basis is not None and self.basis.functions[i].center_index != center
            ):
                raise ValueError("AO center does not match the basis or frame")
        for matrix in (*self.density_matrices.values(), self.overlap_matrix):
            if matrix is not None and (
                matrix.shape != (self.n_functions, self.n_functions) or not all_finite(matrix)
            ):
                raise ValueError("AO matrices must be finite and match the basis dimensions")
        if self.orthonormal_basis is not None and (
            self.orthonormal_basis.ndim != 2
            or not 0 < self.orthonormal_basis.shape[0] <= self.n_functions
            or self.orthonormal_basis.shape[1] != self.n_functions
            or not all_finite(self.orthonormal_basis)
        ):
            raise ValueError("Orthonormal basis rows must be finite and match the AO axis")
        if not all_finite(self.coefficients):
            raise ValueError("Wavefunction coefficients must be finite")
        for name in ("spins", "symmetries", "source_indices"):
            if len(getattr(self, name)) not in (0, self.n_orbitals):
                raise ValueError(f"{name} must match the orbital count")
        if self.energies is not None and (
            len(self.energies) != self.n_orbitals or not all_finite(self.energies.magnitude)
        ):
            raise ValueError("Orbital energies must be finite and match the orbital count")
        if self.occupations is not None and (
            len(self.occupations) != self.n_orbitals or not all_finite(self.occupations)
        ):
            raise ValueError("Occupations must be finite and match the orbital count")
        if self.spin_resolved and (not self.spins or "unknown" in self.spins):
            raise ValueError("Spin-resolved orbitals require explicit spin labels")
        return self

    def to_molecular_orbitals(self) -> MolecularOrbitals | None:
        """Expose energy and occupancy queries without reordering the source matrix."""
        if not self.n_orbitals or self.energies is None:
            return None
        occupations: list[float | None] = (
            self.occupations.tolist() if self.occupations is not None else [None] * self.n_orbitals
        )
        if not self.spin_resolved:
            orbitals = MolecularOrbitals.from_spatial_orbitals(
                self.energies,
                occupations,
                symmetries=self.symmetries,
                closed_shell=all(value in (0, 2) for value in occupations),
                high_spin=self.occupancy_origin == "electron_counts"
                and all(value in (0, 1, 2) for value in occupations),
            )
            orbitals.coefficients = list(self.coefficients)
            return orbitals

        # An unrestricted WFN may contain only occupied orbitals, leaving the
        # two channels with different lengths. A missing level is not a zero.
        energies = self.energies.m_as("hartree")
        alpha = [i for i, spin in enumerate(self.spins) if spin != "beta"]
        beta = [i for i, spin in enumerate(self.spins) if spin != "alpha"]
        size = max(len(alpha), len(beta))

        def channel(
            indices: list[int],
        ) -> tuple[PintArrayN, list[float | bool | None], list[str | None]]:
            values = np.full(size, np.nan)
            occ: list[float | bool | None] = [None] * size
            sym: list[str | None] = [None] * size
            for pos, i in enumerate(indices):
                values[pos] = energies[i]
                occupation = occupations[i]
                if self.spins[i] == "alpha_beta" and occupation is not None:
                    occupation /= 2
                occ[pos] = occupation
                if self.symmetries:
                    sym[pos] = self.symmetries[i]
            return values * atom_ureg.hartree, occ, sym

        a, a_occ, a_sym = channel(alpha)
        b, b_occ, b_sym = channel(beta)
        return MolecularOrbitals(
            orbital_basis="spin_resolved",
            spin_channel_sizes=(len(alpha), len(beta)) if len(alpha) != len(beta) else None,
            alpha_energies=a,
            beta_energies=b,
            alpha_occupancies=a_occ,
            beta_occupancies=b_occ,
            alpha_symmetries=a_sym,
            beta_symmetries=b_sym,
        )
