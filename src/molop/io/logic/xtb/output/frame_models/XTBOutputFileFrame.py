from __future__ import annotations

from typing import Any, ClassVar, Literal, cast

from pint._typing import UnitLike
from pint.facets.plain import PlainQuantity
from pydantic import Field, model_validator
from typing_extensions import Self

from molop.io.base_models.Bases import BaseDataClassWithUnit
from molop.io.base_models.ChemFileFrame import BaseCalcFrame
from molop.io.base_models.data_classes.vibrations import compatible_mode_count
from molop.io.base_models.DataClasses import (
    BondOrders,
    ChargeSpinPopulations,
    Energies,
    MolecularOrbitals,
    Polarizability,
)
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.codecs._shared.export_diagnostics import StoredFields
from molop.io.logic.xtb.common import XTBOutputQMFieldsMixin
from molop.unit import atom_ureg
from molop.utils.types import ArrayN, PintArray3, PintArrayNx3


class XTBVerticalState(BaseDataClassWithUnit):
    """Properties printed for the ion in a vertical delta-SCC calculation."""

    default_units: ClassVar[dict[str, UnitLike]] = {
        "final_gradient_norm": atom_ureg.Unit("hartree / bohr"),
    }
    charge: int
    energies: Energies | None = None
    final_gradient_norm: PlainQuantity | None = Field(
        default=None, exclude_if=lambda value: value is None
    )
    molecular_orbitals: MolecularOrbitals | None = None
    charge_spin_populations: ChargeSpinPopulations | None = None
    bond_orders: BondOrders | None = None
    polarizability: Polarizability | None = None


class XTBLocalizedOrbital(BaseDataClassWithUnit):
    """One printed xTB LMO row. Contribution keys are zero-based atom indices."""

    default_units: ClassVar[dict[str, UnitLike]] = {
        "fock_diagonal": atom_ureg.electron_volt,
        "center": atom_ureg.bohr,
    }
    index: int = Field(ge=0)
    kind: Literal["sigma", "LP", "pi", "delpi"]
    fock_diagonal: PlainQuantity
    ncent: float
    center: PintArray3
    contributions: dict[int, float]


class XTBLMOInfo(BaseDataClassWithUnit):
    """xTB-IFF centers and optional frontier-level averages from xtblmoinfo."""

    default_units: ClassVar[dict[str, UnitLike]] = {
        "centers": atom_ureg.bohr,
        "dipole_norm": atom_ureg.Unit("elementary_charge * bohr"),
        "occupied_energy": atom_ureg.hartree,
        "virtual_energy": atom_ureg.hartree,
        "electronic_energy": atom_ureg.hartree,
    }
    centers: PintArrayNx3
    type_codes: list[int] = Field(default_factory=list)
    dipole_norm: PlainQuantity | None = None
    occupied_energy: PlainQuantity | None = None
    virtual_energy: PlainQuantity | None = None
    electronic_energy: PlainQuantity | None = None
    occupied_populations: ArrayN | None = None
    virtual_populations: ArrayN | None = None

    @model_validator(mode="after")
    def _check_centers(self) -> Self:
        if self.type_codes and len(self.type_codes) != len(self.centers):
            raise ValueError("Expected one xTB LMO type per center")
        return self


class XTBOutputFileFrameMixin(XTBOutputQMFieldsMixin):
    auxiliary_kind: str | None = Field(default=None, exclude_if=lambda value: value is None)
    source_orbital_count: int | None = Field(
        default=None,
        gt=0,
        exclude_if=lambda value: value is None,
        description="Full orbital count declared by the source, even for a partial table",
    )
    shell_charges: list[ArrayN] = Field(
        default_factory=list,
        exclude_if=lambda value: not value,
        description="Atom-indexed arrays of shell charges in source order",
    )
    source_atom_count: int | None = Field(
        default=None,
        gt=0,
        exclude_if=lambda value: value is None,
        description="Atom count from the source or its auxiliary arrays, even without coordinates",
    )
    source_atomic_numbers: list[int] = Field(
        default_factory=list,
        exclude_if=lambda value: not value,
        description="Ordered elements observed in stdout when the geometry is external",
    )
    atomic_dipole_moments: PlainQuantity | None = Field(
        default=None,
        exclude_if=lambda value: value is None,
        description="Atom-centered dipoles in x, y, z order",
    )
    atomic_quadrupole_moments: PlainQuantity | None = Field(
        default=None,
        exclude_if=lambda value: value is None,
        description="Traceless atom-centered quadrupoles in xx, xy, yy, xz, yz, zz order",
    )
    localized_orbitals: list[XTBLocalizedOrbital] = Field(
        default_factory=list, exclude_if=lambda value: not value
    )
    lmo_info: XTBLMOInfo | None = Field(default=None, exclude_if=lambda value: value is None)
    vertical_states: dict[Literal["ip", "ea"], XTBVerticalState] = Field(
        default_factory=dict,
        description="Observed ion properties from vertical ionization and electron attachment",
        exclude_if=lambda states: not states,
    )
    default_units: ClassVar[dict[str, UnitLike]] = {
        **XTBOutputQMFieldsMixin.default_units,
        "forces": atom_ureg.Unit("hartree / bohr"),
        "hessian": atom_ureg.Unit("hartree / bohr**2"),
        "atomic_dipole_moments": atom_ureg.Unit("elementary_charge * bohr"),
        "atomic_quadrupole_moments": atom_ureg.Unit("elementary_charge * bohr**2"),
        "coords": atom_ureg.angstrom,
        "running_time": atom_ureg.second,
        "rotation_constants": atom_ureg.gigahertz,
        "temperature": atom_ureg.kelvin,
        "electron_temperature": atom_ureg.kelvin,
    }

    def _hessian_atom_count(self) -> int:
        return len(cast(Any, self).atoms) or self.source_atom_count or 0

    @staticmethod
    def missing_geometry_hint(frame: StoredFields) -> str | None:
        """Recommend a geometry companion when stdout identifies all sites in order."""
        numbers = getattr(frame, "source_atomic_numbers", None)
        if numbers is None or not len(numbers):
            return None
        return (
            f"The log identifies {len(numbers)} atoms but lacks their coordinates. "
            "Load the matching geometry in source order with sidecars=True."
        )

    @model_validator(mode="after")
    def physical_check(self) -> Self:
        """Allow property-only xTB logs whose command-line geometry is not embedded."""
        typed_self = cast(Any, self)
        if self.source_atomic_numbers and (
            self.source_atom_count != len(self.source_atomic_numbers)
            or any(not 1 <= number <= 118 for number in self.source_atomic_numbers)
        ):
            raise ValueError("Invalid xTB source atomic numbers or atom count")
        if typed_self.atoms and self.source_atom_count not in (None, len(typed_self.atoms)):
            raise ValueError("xTB auxiliary array does not match the geometry atom count")
        num_atoms = self._hessian_atom_count()
        if self.shell_charges and len(self.shell_charges) != num_atoms:
            raise ValueError("xTB shell charges must match the geometry atom count")
        if self.lmo_info:
            for populations in (
                self.lmo_info.occupied_populations,
                self.lmo_info.virtual_populations,
            ):
                if populations is not None and len(populations) != num_atoms:
                    raise ValueError("xTB LMO populations must match the geometry atom count")
        if num_atoms and any(
            not 0 <= i < num_atoms for row in self.localized_orbitals for i in row.contributions
        ):
            raise ValueError("xTB LMO contribution outside the geometry atom range")
        for moments, width in (
            (self.atomic_dipole_moments, 3),
            (self.atomic_quadrupole_moments, 6),
        ):
            if moments is not None and moments.magnitude.shape != (num_atoms, width):
                raise ValueError(f"Expected xTB atomic multipoles of shape ({num_atoms}, {width})")
        if (
            num_atoms
            and typed_self.vibrations
            and not compatible_mode_count(num_atoms, len(typed_self.vibrations))
        ):
            raise ValueError(
                f"Invalid vibrational mode count: {len(typed_self.vibrations)} "
                f"for {num_atoms} atoms"
            )
        return self


class XTBOutputFileFrameMemory(
    MemoryStorageMixin,
    XTBOutputFileFrameMixin,
    BaseCalcFrame["XTBOutputFileFrameMemory"],
): ...


class XTBOutputFileFrameDisk(
    DiskStorageMixin,
    XTBOutputFileFrameMixin,
    BaseCalcFrame["XTBOutputFileFrameDisk"],
): ...


XTBOutputFileFrameMemory.model_rebuild()
XTBOutputFileFrameDisk.model_rebuild()


__all__ = [
    "XTBLMOInfo",
    "XTBLocalizedOrbital",
    "XTBOutputFileFrameDisk",
    "XTBOutputFileFrameMemory",
    "XTBVerticalState",
]
