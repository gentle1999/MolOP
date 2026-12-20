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
from molop.io.logic.xtb.common import XTBOutputQMFieldsMixin
from molop.unit import atom_ureg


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


class XTBOutputFileFrameMixin(XTBOutputQMFieldsMixin):
    vertical_states: dict[Literal["ip", "ea"], XTBVerticalState] = Field(
        default_factory=dict,
        description="Observed ion properties from vertical ionization and electron attachment",
        exclude_if=lambda states: not states,
    )
    default_units: ClassVar[dict[str, UnitLike]] = {
        **XTBOutputQMFieldsMixin.default_units,
        "coords": atom_ureg.angstrom,
        "running_time": atom_ureg.second,
        "rotation_constants": atom_ureg.gigahertz,
        "temperature": atom_ureg.kelvin,
        "electron_temperature": atom_ureg.kelvin,
    }

    @model_validator(mode="after")
    def physical_check(self) -> Self:
        """Allow property-only xTB logs whose command-line geometry is not embedded."""
        typed_self = cast(Any, self)
        num_atoms = len(typed_self.atoms)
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


__all__ = ["XTBOutputFileFrameDisk", "XTBOutputFileFrameMemory", "XTBVerticalState"]
