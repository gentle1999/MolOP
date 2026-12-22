"""Molecular and natural orbital data classes."""

from __future__ import annotations

from collections.abc import Iterator, Sequence
from typing import Any, ClassVar, Literal, cast, overload

import numpy as np
from pint._typing import UnitLike
from pint.facets.plain import PlainQuantity
from pydantic import Field, SerializationInfo, computed_field, field_serializer, model_validator
from typing_extensions import Self

from molop.io.base_models.Bases import (
    BaseDataClassWithUnit,
    PropertyBundle,
    PropertyScalarValue,
    PropertyTable,
    mask_missing_values,
)
from molop.io.base_models.summary import SummaryDict, summary_dict_from_fields, summary_item
from molop.io.frame_selection import integer_indices
from molop.unit import atom_ureg
from molop.utils.types import ArrayN, Integer, PintArrayN


class MoleculeOrbital(BaseDataClassWithUnit):
    default_units: ClassVar[dict[str, UnitLike]] = {
        "alpha_energy": atom_ureg.hartree,
        "beta_energy": atom_ureg.hartree,
    }
    set_default_units: ClassVar[bool] = True

    alpha_energy: PlainQuantity | None = Field(
        default=None, description="alpha orbital energy, unit is `hartree`"
    )
    beta_energy: PlainQuantity | None = Field(
        default=None, description="beta orbital energy, unit is `hartree`"
    )
    alpha_occupancy: float | bool | None = Field(
        default=None, description="alpha orbital occupancy"
    )
    alpha_symmetry: str | None = Field(default=None, description="alpha orbital symmetry")
    beta_occupancy: float | bool | None = Field(default=None, description="beta orbital occupancy")
    beta_symmetry: str | None = Field(default=None, description="beta orbital symmetry")
    coefficient: ArrayN | None = Field(default=None, description="coefficient of the orbital")
    total_occupancy: float | None = Field(
        default=None, description="Observed shared-spatial occupancy"
    )

    def to_summary_dict(self, **kwargs) -> SummaryDict:
        return summary_dict_from_fields(self, "Orbital", **kwargs)


class MolecularOrbitals(BaseDataClassWithUnit, Sequence[MoleculeOrbital]):
    default_units: ClassVar[dict[str, UnitLike]] = {
        "alpha_energies": atom_ureg.hartree,
        "beta_energies": atom_ureg.hartree,
    }
    set_default_units: ClassVar[bool] = True

    orbital_basis: Literal["shared_spatial", "spin_resolved", "unknown"] = "unknown"
    spin_channel_sizes: tuple[Integer, Integer] | None = Field(
        default=None,
        exclude_if=lambda value: value is None,
        description="Known alpha and beta orbital counts before padding unequal channels",
    )
    occupancy_origin: Literal[
        "observed", "electron_counts", "restricted_equal_split", "high_spin", "unknown"
    ] = "observed"
    total_occupancies: list[float | None] = Field(
        default_factory=list,
        description="Source total occupations for shared spatial orbitals only",
    )
    reported_homo_index: Integer | None = Field(
        default=None, ge=0, description="Source-labeled HOMO, converted to 0-based index"
    )
    reported_lumo_index: Integer | None = Field(
        default=None, ge=0, description="Source-labeled LUMO, converted to 0-based index"
    )

    @classmethod
    def from_spatial_orbitals(
        cls,
        energies: PintArrayN,
        occupancies: Sequence[float | None],
        *,
        closed_shell: bool = False,
        high_spin: bool = False,
        symmetries: list[str | None] | None = None,
        reported_homo_index: int | None = None,
        reported_lumo_index: int | None = None,
    ) -> Self:
        """Project a total OCC column only when its spin decomposition is known."""
        alpha: list[float | None] = []
        beta: list[float | None] = []
        for occupation in occupancies:
            if occupation is None:
                a = b = None
            elif closed_shell:
                a = b = occupation / 2
            elif high_spin and occupation in (0, 1, 2):
                a, b = min(occupation, 1), max(occupation - 1, 0)
            elif occupation in (0, 2):
                a = b = occupation / 2
            else:
                a = b = None
            alpha.append(a)
            beta.append(b)
        return cls(
            alpha_energies=energies,
            beta_energies=energies.copy(),
            alpha_occupancies=alpha,
            beta_occupancies=beta,
            alpha_symmetries=symmetries or [],
            beta_symmetries=list(symmetries or []),
            total_occupancies=list(occupancies),
            orbital_basis="shared_spatial",
            occupancy_origin="restricted_equal_split"
            if closed_shell
            else "high_spin"
            if high_spin
            else "unknown",
            reported_homo_index=reported_homo_index,
            reported_lumo_index=reported_lumo_index,
        )

    # orbital energies
    electronic_state: str | None = Field(
        default=None, description="electronic state of the molecule"
    )
    alpha_energies: PintArrayN = Field(
        default=np.array([]) * atom_ureg.hartree,
        description="alpha orbital energies, unit is `hartree`; unprinted entries are NaN",
    )
    beta_energies: PintArrayN = Field(
        default=np.array([]) * atom_ureg.hartree,
        description="beta orbital energies, unit is `hartree`; unprinted entries are NaN",
    )
    alpha_occupancies: list[float | bool | None] = Field(
        default_factory=list, description="alpha orbital occupancies"
    )
    beta_occupancies: list[float | bool | None] = Field(
        default_factory=list, description="beta orbital occupancies"
    )
    alpha_symmetries: list[str | None] = Field(
        default_factory=list, description="alpha orbital symmetries"
    )
    beta_symmetries: list[str | None] = Field(
        default_factory=list, description="beta orbital symmetries"
    )
    coefficients: list[ArrayN | None] = Field(
        default_factory=list, description="coefficients of the orbitals"
    )

    @field_serializer("alpha_energies", "beta_energies")
    def serialize_energy_array(self, energies: PintArrayN, info: SerializationInfo) -> PintArrayN:
        """Mask unknown energies for JSON-safe exports while retaining units."""
        return energies if info.round_trip else mask_missing_values(energies)

    @staticmethod
    def _observed_energy(energies: PintArrayN, index: int) -> PlainQuantity | None:
        energy = energies[index]
        return None if np.ma.is_masked(energy.magnitude) or np.isnan(energy.magnitude) else energy

    @computed_field(description="HOMO orbital idx")  # type: ignore[prop-decorator]
    @property
    def HOMO_id(self) -> int | None:
        if self.reported_homo_index is not None:
            return self.reported_homo_index
        size = self.spin_channel_sizes[0] if self.spin_channel_sizes else None
        return self._frontier_occupied_id(self.alpha_occupancies[:size])

    @computed_field(description="LUMO orbital idx")  # type: ignore[prop-decorator]
    @property
    def LUMO_id(self) -> int | None:
        if self.reported_lumo_index is not None:
            return self.reported_lumo_index
        if self.HOMO_id is None:
            return None
        index = self.HOMO_id + 1
        if index >= len(self.alpha_occupancies) or self.alpha_occupancies[index] != 0:
            return None
        return index

    @computed_field(description="beta HOMO orbital idx")  # type: ignore[prop-decorator]
    @property
    def beta_HOMO_id(self) -> int | None:
        if (
            self.occupancy_origin == "restricted_equal_split"
            and self.reported_homo_index is not None
        ):
            return self.reported_homo_index
        size = self.spin_channel_sizes[1] if self.spin_channel_sizes else None
        return self._frontier_occupied_id(self.beta_occupancies[:size])

    @computed_field(description="beta LUMO orbital idx")  # type: ignore[prop-decorator]
    @property
    def beta_LUMO_id(self) -> int | None:
        if (
            self.occupancy_origin == "restricted_equal_split"
            and self.reported_lumo_index is not None
        ):
            return self.reported_lumo_index
        if self.beta_HOMO_id is None:
            return None
        index = self.beta_HOMO_id + 1
        if index >= len(self.beta_occupancies) or self.beta_occupancies[index] != 0:
            return None
        return index

    @computed_field(description="SOMO orbital idx")  # type: ignore[prop-decorator]
    @property
    def SOMO_ids(self) -> list[int]:
        if len(self.beta_occupancies) == 0:
            return []
        return [
            i
            for i, (alpha_occ, beta_occ) in enumerate(
                zip(self.alpha_occupancies, self.beta_occupancies, strict=True)
            )
            if alpha_occ is not None
            and beta_occ is not None
            and {self._occupancy_value(alpha_occ), self._occupancy_value(beta_occ)} == {0.0, 1.0}
        ]

    @computed_field(description="NHOMO orbital idx")  # type: ignore[prop-decorator]
    @property
    def NHOMO_id(self) -> int | None:
        homo = self.HOMO_id
        if homo is None or homo == 0:
            return None
        if self._observed_energy(self.alpha_energies, homo - 1) is None:
            return None
        return homo - 1

    @computed_field(description="SLUMO orbital idx")  # type: ignore[prop-decorator]
    @property
    def SLUMO_id(self) -> int | None:
        if self.LUMO_id is None:
            return None
        index = self.LUMO_id + 1
        if (
            index >= len(self.alpha_energies)
            or self._observed_energy(self.alpha_energies, index) is None
        ):
            return None
        return index

    @computed_field(description="HOMO energy")  # type: ignore[prop-decorator]
    @property
    def HOMO_energy(self) -> PlainQuantity | None:
        if self.HOMO_id is None:
            return None
        if len(self.alpha_energies) <= self.HOMO_id:
            return None
        return self._observed_energy(self.alpha_energies, self.HOMO_id)

    @computed_field(description="LUMO energy")  # type: ignore[prop-decorator]
    @property
    def LUMO_energy(self) -> PlainQuantity | None:
        if self.LUMO_id is None:
            return None
        if len(self.alpha_energies) <= self.LUMO_id:
            return None
        return self._observed_energy(self.alpha_energies, self.LUMO_id)

    @computed_field(description="NHOMO energy")  # type: ignore[prop-decorator]
    @property
    def NHOMO_energy(self) -> PlainQuantity | None:
        if self.NHOMO_id is None:
            return None
        if len(self.alpha_energies) <= self.NHOMO_id:
            return None
        return self._observed_energy(self.alpha_energies, self.NHOMO_id)

    @computed_field(description="SLUMO energy")  # type: ignore[prop-decorator]
    @property
    def SLUMO_energy(self) -> PlainQuantity | None:
        if self.SLUMO_id is None:
            return None
        if len(self.alpha_energies) <= self.SLUMO_id:
            return None
        return self._observed_energy(self.alpha_energies, self.SLUMO_id)

    @computed_field(description="HOMO-LUMO gap")  # type: ignore[prop-decorator]
    @property
    def HOMO_LUMO_gap(self) -> PlainQuantity | None:
        if self.HOMO_energy is None or self.LUMO_energy is None:
            return None
        return cast(Any, self.LUMO_energy) - cast(Any, self.HOMO_energy)

    def __iter__(self) -> Iterator[MoleculeOrbital]:  # type: ignore[override]
        for i in range(len(self)):
            yield self[i]

    @computed_field(description="beta HOMO energy")  # type: ignore[prop-decorator]
    @property
    def beta_HOMO_energy(self) -> PlainQuantity | None:
        if self.beta_HOMO_id is None:
            return None
        if len(self.beta_energies) <= self.beta_HOMO_id:
            return None
        return self._observed_energy(self.beta_energies, self.beta_HOMO_id)

    @computed_field(description="beta LUMO energy")  # type: ignore[prop-decorator]
    @property
    def beta_LUMO_energy(self) -> PlainQuantity | None:
        if self.beta_LUMO_id is None:
            return None
        if len(self.beta_energies) <= self.beta_LUMO_id:
            return None
        return self._observed_energy(self.beta_energies, self.beta_LUMO_id)

    @computed_field(description="beta HOMO-LUMO gap")  # type: ignore[prop-decorator]
    @property
    def beta_HOMO_LUMO_gap(self) -> PlainQuantity | None:
        if self.beta_HOMO_energy is None or self.beta_LUMO_energy is None:
            return None
        return cast(Any, self.beta_LUMO_energy) - cast(Any, self.beta_HOMO_energy)

    @computed_field(description="beta NHOMO orbital idx")  # type: ignore[prop-decorator]
    @property
    def beta_NHOMO_id(self) -> int | None:
        homo = self.beta_HOMO_id
        if homo is None or homo == 0:
            return None
        if self._observed_energy(self.beta_energies, homo - 1) is None:
            return None
        return homo - 1

    @computed_field(description="beta NHOMO energy")  # type: ignore[prop-decorator]
    @property
    def beta_NHOMO_energy(self) -> PlainQuantity | None:
        if self.beta_NHOMO_id is None:
            return None
        if len(self.beta_energies) <= self.beta_NHOMO_id:
            return None
        return self._observed_energy(self.beta_energies, self.beta_NHOMO_id)

    @computed_field(description="beta SLUMO orbital idx")  # type: ignore[prop-decorator]
    @property
    def beta_SLUMO_id(self) -> int | None:
        if self.beta_LUMO_id is None:
            return None
        index = self.beta_LUMO_id + 1
        if (
            index >= len(self.beta_energies)
            or self._observed_energy(self.beta_energies, index) is None
        ):
            return None
        return index

    @computed_field(description="beta SLUMO energy")  # type: ignore[prop-decorator]
    @property
    def beta_SLUMO_energy(self) -> PlainQuantity | None:
        if self.beta_SLUMO_id is None:
            return None
        if len(self.beta_energies) <= self.beta_SLUMO_id:
            return None
        return self._observed_energy(self.beta_energies, self.beta_SLUMO_id)

    @overload
    def __getitem__(self, orbitalIDX: int) -> MoleculeOrbital: ...
    @overload
    def __getitem__(self, orbitalIDX: slice) -> list[MoleculeOrbital]: ...
    @overload
    def __getitem__(self, orbitalIDX: Sequence) -> list[MoleculeOrbital]: ...
    def __getitem__(
        self, orbitalIDX: int | slice | Sequence
    ) -> MoleculeOrbital | list[MoleculeOrbital]:
        if isinstance(orbitalIDX, slice):
            return [self[i] for i in range(*orbitalIDX.indices(len(self)))]
        selected = integer_indices(orbitalIDX, parameter_name="orbital index")
        if isinstance(selected, list):
            return [self[i] for i in selected]
        index = range(len(self))[selected]

        def optional_value(values: Sequence[Any]) -> Any:
            return values[index] if index < len(values) else None

        return MoleculeOrbital(
            alpha_energy=self._observed_energy(self.alpha_energies, index),
            beta_energy=self._observed_energy(self.beta_energies, index),
            alpha_occupancy=self.alpha_occupancies[index],
            beta_occupancy=self.beta_occupancies[index],
            alpha_symmetry=optional_value(self.alpha_symmetries),
            beta_symmetry=optional_value(self.beta_symmetries),
            coefficient=optional_value(self.coefficients),
            total_occupancy=optional_value(self.total_occupancies),
        )

    def __len__(self) -> int:
        return len(self.alpha_energies)

    @staticmethod
    def _occupancy_value(occupancy: float | bool | None) -> float:
        if occupancy is None:
            return 0.0
        if isinstance(occupancy, bool):
            return 1.0 if occupancy else 0.0
        return float(occupancy)

    @classmethod
    def _frontier_occupied_id(cls, occupancies: Sequence[float | bool | None]) -> int | None:
        last_occupied: int | None = None
        for idx, occupancy in enumerate(occupancies):
            if occupancy is None:
                # A spin channel can be padded after its printed virtual orbitals.
                if last_occupied is None or idx == last_occupied + 1:
                    return None
                continue
            value = cls._occupancy_value(occupancy)
            if value not in (0, 1):
                return None
            if value > 0.0:
                if idx and last_occupied != idx - 1:
                    # Excited or reordered occupations have no single boundary.
                    return None
                last_occupied = idx
        return last_occupied

    @property
    def HOMO(self) -> MoleculeOrbital | None:
        if self.HOMO_id is None:
            return None
        return self[self.HOMO_id]

    @property
    def LUMO(self) -> MoleculeOrbital | None:
        if self.LUMO_id is None:
            return None
        return self[self.LUMO_id]

    @property
    def beta_HOMO(self) -> MoleculeOrbital | None:
        if self.beta_HOMO_id is None:
            return None
        return self[self.beta_HOMO_id]

    @property
    def beta_LUMO(self) -> MoleculeOrbital | None:
        if self.beta_LUMO_id is None:
            return None
        return self[self.beta_LUMO_id]

    @property
    def SOMOs(self) -> list[MoleculeOrbital]:
        return self[self.SOMO_ids]

    def to_orbital_table(self, spin: str = "alpha") -> PropertyTable:
        spin_key = spin.lower()
        if spin_key not in {"alpha", "beta"}:
            raise ValueError(f"Unsupported spin channel {spin!r}; expected 'alpha' or 'beta'")

        energies = self.alpha_energies if spin_key == "alpha" else self.beta_energies
        occupancies = self.alpha_occupancies if spin_key == "alpha" else self.beta_occupancies
        symmetries = self.alpha_symmetries if spin_key == "alpha" else self.beta_symmetries
        num_orbitals = len(energies)

        columns = {
            "orbital_index": np.arange(num_orbitals),
            "energy": mask_missing_values(energies),
        }
        if occupancies:
            columns["occupancy"] = occupancies
        if symmetries:
            columns["symmetry"] = symmetries
        if self.total_occupancies:
            columns["total_occupancy"] = self.total_occupancies

        return PropertyTable(
            columns=columns,
            row_labels=[str(i) for i in range(num_orbitals)],
            metadata={
                "source": "MolecularOrbitals",
                "spin": spin_key,
                "index_base": 0,
                "electronic_state": self.electronic_state,
                "has_coefficients": bool(self.coefficients),
                "orbital_basis": self.orbital_basis,
                "occupancy_origin": self.occupancy_origin,
            },
        )

    def to_property_bundle(self) -> PropertyBundle:
        scalar_properties: dict[str, PropertyScalarValue] = {
            key: value
            for key, value in {
                "HOMO_id": self.HOMO_id,
                "LUMO_id": self.LUMO_id,
                "HOMO_energy": self.HOMO_energy,
                "LUMO_energy": self.LUMO_energy,
                "HOMO_LUMO_gap": self.HOMO_LUMO_gap,
                "beta_HOMO_id": self.beta_HOMO_id,
                "beta_LUMO_id": self.beta_LUMO_id,
                "beta_HOMO_energy": self.beta_HOMO_energy,
                "beta_LUMO_energy": self.beta_LUMO_energy,
                "beta_HOMO_LUMO_gap": self.beta_HOMO_LUMO_gap,
            }.items()
            if value is not None
        }
        tables: dict[str, PropertyTable] = {}
        if len(self.alpha_energies):
            tables["alpha_orbitals"] = self.to_orbital_table("alpha")
        if len(self.beta_energies):
            tables["beta_orbitals"] = self.to_orbital_table("beta")
        return PropertyBundle(
            scalar_properties=scalar_properties,
            tables=tables,
            metadata={"source": "MolecularOrbitals"},
        )

    @model_validator(mode="after")
    def validate_molecular_orbitals(self) -> Self:
        count = max(len(self.alpha_energies), len(self.beta_energies))
        for channel, spin in enumerate(("alpha", "beta")):
            energies = getattr(self, f"{spin}_energies")
            occupancies = getattr(self, f"{spin}_occupancies")
            symmetries = getattr(self, f"{spin}_symmetries")
            if self.spin_channel_sizes is not None:
                size = self.spin_channel_sizes[channel]
                if (
                    not 0 <= size <= len(energies)
                    or any(v is not None for v in occupancies[size:])
                    or np.isfinite(energies.magnitude[size:]).any()
                ):
                    raise ValueError(f"Invalid {spin} channel size or nonempty padding")
            if len(energies) != len(occupancies):
                raise ValueError(
                    f"{spin} orbital energies and occupancies must have the same length"
                )
            if np.isinf(energies.magnitude).any():
                raise ValueError(f"{spin} orbital energies cannot be infinite")
            if any(value is not None and not 0 <= value <= 1 for value in occupancies):
                raise ValueError(f"{spin} orbital occupancies must be between 0 and 1")
            if symmetries and len(symmetries) != len(energies):
                raise ValueError(
                    f"{spin} orbital symmetries and energies must have the same length"
                )
            missing = count - len(energies)
            if missing:
                setattr(
                    self,
                    f"{spin}_energies",
                    np.concatenate([energies.m_as("hartree"), np.full(missing, np.nan)])
                    * atom_ureg.hartree,
                )
                setattr(self, f"{spin}_occupancies", [*occupancies, *([None] * missing)])
                if symmetries:
                    setattr(self, f"{spin}_symmetries", [*symmetries, *([None] * missing)])
        if self.total_occupancies and len(self.total_occupancies) != count:
            raise ValueError("total_occupancies must match the shared orbital count")
        if any(value is not None and not 0 <= value <= 2 for value in self.total_occupancies):
            raise ValueError("Total orbital occupancies must be between 0 and 2")
        for index in (self.reported_homo_index, self.reported_lumo_index):
            if index is not None and (
                index >= count or self._observed_energy(self.alpha_energies, index) is None
            ):
                raise ValueError("Reported frontier indices must refer to observed orbitals")
        if (
            self.reported_homo_index is not None
            and self.reported_lumo_index is not None
            and self.reported_homo_index >= self.reported_lumo_index
        ):
            raise ValueError("Reported HOMO must precede the LUMO")
        return self

    def to_summary_dict(self, **kwargs) -> SummaryDict:
        summary: SummaryDict = {}
        for field, value in {
            "electronic_state": self.electronic_state,
            "HOMO_energy": self.HOMO_energy,
            "LUMO_energy": self.LUMO_energy,
            "HOMO-LUMO_gap": self.HOMO_LUMO_gap,
        }.items():
            item = summary_item("Orbitals", field, value)
            if item is not None:
                column, magnitude = item
                summary[column] = magnitude
        return summary


class NaturalAtomicOrbital(BaseDataClassWithUnit):
    default_units: ClassVar[dict[str, UnitLike]] = {"energy": atom_ureg.Unit("hartree")}
    set_default_units: ClassVar[bool] = True

    orbital_index: int = Field(
        default=0,
        description="index of the orbital",
    )
    element: str = Field(
        default="",
        description="The atomic elements to which the natural bond orbitals belong",
        exclude_if=lambda x: x == "",
    )
    atom_index: int = Field(
        default=0,
        description="The index of the atom to which the natural bond orbital belongs",
        exclude_if=lambda x: x == 0,
    )
    angular_momentum: str = Field(
        default="",
        description="The angular momentum of the natural bond orbital",
        exclude_if=lambda x: x == "",
    )
    ao_type: str = Field(
        default="",
        description="The type of the atomic orbital to which the natural bond orbital belongs",
        exclude_if=lambda x: x == "",
    )
    occupancy: float = Field(
        default=0.0,
        description="The occupancy of the natural bond orbital",
        exclude_if=lambda x: x == 0.0,
    )
    energy: PlainQuantity | None = Field(
        default=None,
        description="The energy of the natural bond orbital",
        exclude_if=lambda x: x is None,
    )

    def to_summary_dict(self, **kwargs) -> SummaryDict:
        return summary_dict_from_fields(self, "NaturalAtomicOrbital", **kwargs)


class NaturalAtomicOrbitals(BaseDataClassWithUnit):
    orbitals: list[NaturalAtomicOrbital] = Field(
        default_factory=list,
        description="The list of natural atomic orbitals",
        exclude_if=lambda x: len(x) == 0,
    )
    alpha_spin_orbitals: list[NaturalAtomicOrbital] = Field(
        default_factory=list,
        description="The list of alpha spin natural atomic orbitals",
        exclude_if=lambda x: len(x) == 0,
    )
    beta_spin_orbitals: list[NaturalAtomicOrbital] = Field(
        default_factory=list,
        description="The list of beta spin natural atomic orbitals",
        exclude_if=lambda x: len(x) == 0,
    )

    def to_summary_dict(self, **kwargs) -> SummaryDict:
        return {}


# TODO: ready for NaturalBondOrbitals
class NaturalBondOrbital(BaseDataClassWithUnit):
    default_units: ClassVar[dict[str, UnitLike]] = {"energy": atom_ureg.Unit("hartree")}
    set_default_units: ClassVar[bool] = True

    orbital_index: int = Field(
        default=0,
        description="index of the orbital",
    )
    orbital_type: str = Field(
        default="",
        description="The type of the natural bond orbital",
        exclude_if=lambda x: x == "",
    )
    sub_index: int = Field(
        default=0,
        description="The sub-index of the natural bond orbital",
        exclude_if=lambda x: x == 0,
    )
    bonding_atoms_dict: dict[str, int] = Field(
        default_factory=dict,
        description="The dictionary of bonding atoms, key is the atom element, value is the atom index (1-based)",
        exclude_if=lambda x: len(x) == 0,
    )
    occupancy: float = Field(
        default=0.0,
        description="The occupancy of the natural bond orbital",
        exclude_if=lambda x: x == 0.0,
    )
    energy: PlainQuantity | None = Field(
        default=None,
        description="The energy of the natural bond orbital",
        exclude_if=lambda x: x is None,
    )
    principal_elocalizations_dict: dict[str, float] = Field(
        default_factory=dict,
        description="The dictionary of principal delocalizations, key is the delocalization type "
        "(geminal,vicinal,remote), value is the bond orbital index",
        exclude_if=lambda x: len(x) == 0,
    )

    def to_summary_dict(self, **kwargs) -> SummaryDict:
        return summary_dict_from_fields(self, "NaturalBondOrbital", **kwargs)


class NaturalBondOrbitals(BaseDataClassWithUnit):
    orbitals: list[NaturalBondOrbital] = Field(
        default_factory=list,
        description="The list of natural bond orbitals",
        exclude_if=lambda x: len(x) == 0,
    )
    alpha_spin_orbitals: list[NaturalBondOrbital] = Field(
        default_factory=list,
        description="The list of alpha spin natural bond orbitals",
        exclude_if=lambda x: len(x) == 0,
    )
    beta_spin_orbitals: list[NaturalBondOrbital] = Field(
        default_factory=list,
        description="The list of beta spin natural bond orbitals",
        exclude_if=lambda x: len(x) == 0,
    )

    def to_summary_dict(self, **kwargs) -> SummaryDict:
        return {}


__all__ = [
    "MolecularOrbitals",
    "MoleculeOrbital",
    "NaturalAtomicOrbital",
    "NaturalAtomicOrbitals",
    "NaturalBondOrbital",
    "NaturalBondOrbitals",
]
