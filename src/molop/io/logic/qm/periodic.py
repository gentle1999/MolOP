"""Periodic structure storage shared by CP2K, VASP and extended XYZ frames."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any, ClassVar, NamedTuple

import numpy as np
from pint.facets.plain import PlainQuantity
from pydantic import (
    Field,
    PrivateAttr,
    SerializationInfo,
    SerializerFunctionWrapHandler,
    TypeAdapter,
    field_validator,
    model_serializer,
    model_validator,
)
from typing_extensions import Self, Unpack

from molop.io.base_models.data_classes.periodic_cell import PeriodicCell, _triples, _validate_pbc
from molop.io.base_models.data_classes.periodic_structure import (
    _SITE_PROPERTIES,
    PeriodicStructure,
    SiteMask,
    SiteProperties,
    _ordered,
    _validate_site_metadata,
)
from molop.io.base_models.data_classes.periodic_topology import PeriodicBond, PeriodicTopology
from molop.io.base_models.Molecule import Molecule
from molop.io.codecs._shared.frame_data import cartesian_positions
from molop.utils.types import PintArray3x3

from ....structure.periodic_reconstruction import (
    PeriodicReconstructionOptions,
    PeriodicReconstructionResult,
)


_KIND_LABELS = TypeAdapter(list[str])
_SELECTIVE_DYNAMICS = TypeAdapter(list[SiteMask] | None)


class _BondState(NamedTuple):
    geometry: tuple[Any, ...]
    cell: PeriodicCell
    graph: PeriodicTopology


class PeriodicGeometryFields(Molecule):
    """Use the original flat wire format for one periodic structure per frame.

    The frame owns mutable coordinates. Taking a structure snapshot gives an
    independent value, so an edit through a legacy NumPy view can never leave a
    second, cached copy of the crystal behind.
    """

    _TRACKED_VIEW_FIELDS: ClassVar[frozenset[str]] = Molecule._TRACKED_VIEW_FIELDS | {
        "periodic_bonds"
    }
    cell: PintArray3x3 | None = Field(
        default=None, description="Lattice vectors a, b and c as rows, in angstrom"
    )
    pbc: tuple[bool, bool, bool] | None = Field(
        default=None, description="Periodicity along a, b and c, or None if unknown"
    )
    periodic_bonds: tuple[PeriodicBond, ...] = Field(default=(), exclude_if=lambda edges: not edges)
    site_properties: SiteProperties = Field(
        default_factory=dict, exclude_if=lambda values: not values
    )
    # Reuse the molecule's existing geometry signature. Only a graph-bearing
    # frame needs to remember the cell against which its edges were defined.
    _bond_geometry: _BondState | None = PrivateAttr(default=None)

    @classmethod
    def _structure_fields(cls, structure: PeriodicStructure) -> dict[str, Any]:
        fields: dict[str, Any] = {
            "atoms": list(structure.atoms),
            "coords": structure.coords,
            "cell": structure.cell.vectors,
            "pbc": structure.pbc,
            "periodic_bonds": structure.periodic_bonds,
            "site_properties": structure.site_properties,
        }
        for name in ("kind_labels", "selective_dynamics"):
            value = getattr(structure, name)
            if name in cls.model_fields:
                fields[name] = (
                    list(value) if value is not None else ([] if name == "kind_labels" else None)
                )
            elif value is not None:
                raise ValueError(f"{cls.__name__} cannot represent {name}")
        return fields

    @model_validator(mode="before")
    @classmethod
    def _unpack_periodic_models(cls, data: Any) -> Any:
        return cls._periodic_inputs(data) if isinstance(data, Mapping) else data

    @classmethod
    def _periodic_inputs(cls, data: Mapping[str, Any]) -> Mapping[str, Any]:
        for name in ("atoms", "kind_labels", "selective_dynamics"):
            value = data.get(name)
            ordered = _ordered(value)
            if ordered is not value:
                data = {**data, name: ordered}
        if "periodic_structure" in data:
            fields = cls._structure_fields(
                PeriodicStructure.model_validate(data["periodic_structure"])
            )
            if fields.keys() & data.keys() or "periodic_cell" in data:
                raise ValueError("Supply a periodic_structure or its individual fields only")
            values = dict(data)
            del values["periodic_structure"]
            return {**values, **fields}
        if "periodic_cell" in data or isinstance(data.get("cell"), PeriodicCell):
            if "pbc" in data or ("periodic_cell" in data and "cell" in data):
                raise ValueError("Supply a periodic cell or its individual fields only")
            values = dict(data)
            cell = values.pop("periodic_cell", values.get("cell"))
            if not isinstance(cell, PeriodicCell):
                cell = PeriodicCell.model_validate(cell)
            return {**values, "cell": cell.vectors, "pbc": cell.pbc}
        return data

    @field_validator("coords", mode="before")
    @classmethod
    def _positions(cls, coords: Any) -> Any:
        """Accept Cartesian coordinates in angstrom as well as length quantities."""
        return coords if isinstance(coords, PlainQuantity) else cartesian_positions(coords)

    @field_validator("cell", mode="before")
    @classmethod
    def _vectors(cls, value: Any) -> Any:
        return None if value is None else PeriodicCell(vectors=value, pbc=None).vectors

    @field_validator("pbc", mode="before")
    @classmethod
    def _axes(cls, value: Any) -> Any:
        return _validate_pbc(value)

    @model_validator(mode="after")
    def _align_periodic_sites(self) -> Self:
        structure = self.periodic_structure
        if structure is None:
            if self.site_properties or self.periodic_bonds:
                raise ValueError("Periodic site data and bonds require a cell and atomic positions")
            _validate_site_metadata(
                len(self.atoms),
                kind_labels=getattr(self, "kind_labels", None) or None,
                selective_dynamics=getattr(self, "selective_dynamics", None),
            )
        elif structure.periodic_bonds:
            self._remember_periodic_bonds(structure.topology, structure.cell)
        return self

    @property
    def periodic_cell(self) -> PeriodicCell | None:
        """Return an independent cell even for an evaluation without coordinates."""
        return None if self.cell is None else PeriodicCell(vectors=self.cell, pbc=self.pbc)

    @periodic_cell.setter
    def periodic_cell(self, value: PeriodicCell) -> None:
        cell = PeriodicCell.model_validate(value)
        self.cell, self.pbc = cell.vectors, cell.pbc

    @property
    def periodic_structure(self) -> PeriodicStructure | None:
        """Take a validated snapshot in source order without invoking MolGR."""
        if self.cell is None or not self.atoms or not len(self.coords):
            return None
        return PeriodicStructure.model_validate(
            {
                "cell": {"vectors": self.cell, "pbc": self.pbc},
                "atoms": self.atoms,
                "coords": self.coords,
                "kind_labels": getattr(self, "kind_labels", None) or None,
                "selective_dynamics": getattr(self, "selective_dynamics", None),
                "site_properties": self.site_properties,
                "periodic_bonds": self.periodic_bonds,
            }
        )

    @periodic_structure.setter
    def periodic_structure(self, value: PeriodicStructure) -> None:
        """Apply a structure to this frame without reordering any per-atom results."""
        self._apply_structure_updates({"periodic_structure": value})

    def _apply_structure_updates(self, update: Mapping[str, Any]) -> None:
        fields = dict(self._periodic_inputs(update))
        if "periodic_structure" in update and fields.pop("atoms") != self.atoms:
            raise ValueError("Replacing a frame structure requires the same atoms in source order")
        # Remove dependent columns before dropping a cell. New columns and
        # bonds must instead see the entire replacement geometry.
        if "site_properties" in fields and not fields["site_properties"]:
            self.site_properties = fields.pop("site_properties")
        for name, item in fields.items():
            if name not in {"site_properties", "periodic_bonds"}:
                setattr(self, name, item)
        if "site_properties" in fields:
            self.site_properties = fields["site_properties"]
        if "periodic_bonds" in fields:
            self.periodic_bonds = fields["periodic_bonds"]

    @property
    def fractional_coords(self) -> np.ndarray | None:
        """Fractional positions in this frame's cell, leaving unwrapped sites intact."""
        cell = self.periodic_cell
        if cell is None or not len(self.coords):
            return None
        return cell.to_fractional(self.coords)

    @property
    def periodic_topology(self) -> PeriodicTopology | None:
        """Image-resolved graph. This is separate from the finite molecular bond table."""
        if self.cell is None or not self.atoms or not len(self.coords):
            return None
        self._ensure_structure_state_current()
        if self._bond_geometry is not None:
            return self._bond_geometry.graph
        return PeriodicTopology(n_atoms=len(self.atoms), pbc=self.pbc)

    def infer_periodic_bonds(
        self, *, cutoff: float | PlainQuantity | None = None, scale: float = 1.2
    ) -> tuple[PeriodicBond, ...]:
        """Explicitly replace the frame's periodic edges with distance-based contacts."""
        structure = self.periodic_structure
        if structure is None:
            raise ValueError("Periodic bond inference requires a cell and atomic positions")
        self.periodic_bonds = structure.infer_bonds(cutoff=cutoff, scale=scale)
        return self.periodic_bonds

    def reconstruct_periodic_bonds(
        self, *, inplace: bool = True, **options: Unpack[PeriodicReconstructionOptions]
    ) -> PeriodicReconstructionResult:
        """Replace only periodic edges after an accepted MolGR reconstruction.

        Set `inplace=False` to inspect a result without writing it back.
        The default charge, multiplicity and backend come from this frame.
        See `molop.reconstruct_periodic_bonds` for the other options.
        """
        if not isinstance(inplace, bool):
            raise TypeError("inplace must be a boolean")
        structure = self.periodic_structure
        if structure is None:
            raise ValueError("Periodic bond reconstruction requires a cell and atomic positions")
        state = self.charge, self.multiplicity
        options.setdefault("total_charge", state[0])
        options.setdefault("spin_multiplicity", state[1])
        if options.get("molgr_backend") is None:
            options["molgr_backend"] = self.topology_reconstruction_backend
        result = structure.reconstruct_periodic_bonds(**options)
        if result.ok and inplace:
            if (self.charge, self.multiplicity) != state or self.periodic_structure != structure:
                raise RuntimeError("The frame changed during periodic bond reconstruction")
            self.periodic_bonds = result.structure.periodic_bonds
        return result

    def _remember_periodic_bonds(self, graph: PeriodicTopology, cell: PeriodicCell | None) -> None:
        if graph.bonds and (cell is None or not len(self.coords)):
            raise ValueError("Periodic bonds require a cell and atomic positions")
        state = self._structure_state_signature
        self._bond_geometry = (
            _BondState(state[0], cell, graph)
            if state and graph.bonds and cell is not None
            else None
        )
        super().__setattr__("periodic_bonds", graph.bonds)

    def __setattr__(self, name: str, value: Any) -> None:
        if name in {"atoms", "kind_labels", "selective_dynamics"}:
            value = _ordered(value)
        if name == "periodic_bonds":
            self._ensure_structure_state_current()
            graph = PeriodicTopology.model_validate(
                {"n_atoms": len(self.atoms), "pbc": self.pbc, "bonds": value}
            )
            self._remember_periodic_bonds(graph, self.periodic_cell if graph.bonds else None)
            return
        if name == "site_properties":
            value = _SITE_PROPERTIES.validate_python(value)
            if value and (self.cell is None or not self.atoms or not len(self.coords)):
                raise ValueError("Periodic site data require a cell and atomic positions")
            _validate_site_metadata(len(self.atoms), site_properties=value)
        elif name == "kind_labels":
            value = _KIND_LABELS.validate_python(value)
            _validate_site_metadata(len(self.atoms), kind_labels=value or None)
        elif name == "selective_dynamics":
            value = _SELECTIVE_DYNAMICS.validate_python(value)
            _validate_site_metadata(len(self.atoms), selective_dynamics=value)
        elif name == "cell":
            if isinstance(value, PeriodicCell):
                self.periodic_cell = value
                return
            if value is None and self.site_properties:
                raise ValueError("Periodic site data require a cell")
            value = self._vectors(value)
        elif name == "pbc":
            value = _validate_pbc(value)
        elif name == "coords" and self.site_properties and getattr(value, "shape", None) == (0, 3):
            raise ValueError("Periodic site data require atomic positions")
        super().__setattr__(name, value)

    def _ensure_structure_state_current(self) -> None:
        """Invalidate obsolete image assignments, including after NumPy alias edits."""
        super()._ensure_structure_state_current()
        reference = self._bond_geometry
        state = self._structure_state_signature
        if reference is None or state is None:
            return
        previous, cell = reference.geometry, reference.cell
        if (
            self.pbc != cell.pbc
            or self.cell is None
            or not np.allclose(
                self.cell.m_as("angstrom"), cell.vectors.m, rtol=8 * np.finfo(float).eps, atol=0
            )
            or (
                previous != state[0]
                and {"atoms", "coords"} & self._geometry_edits(previous, state[0]).keys()
            )
        ):
            self._bond_geometry = None
            super().__setattr__("periodic_bonds", ())
            self.model_fields_set.discard("periodic_bonds")

    def model_copy(self, *, update: Mapping[str, Any] | None = None, deep: bool = False) -> Self:
        """Apply geometry updates before assigning image indices to the new copy."""
        copied = super().model_copy(deep=deep)
        # Pydantic normally writes updates directly into __dict__, skipping
        # assignment validation, tracker binding and geometry invalidation.
        if update:
            copied._apply_structure_updates(update)
            copied._ensure_structure_state_current()
        return copied

    def _check_periodic_storage(self) -> None:
        """Recheck edits through array, list and dictionary aliases before export."""
        cell = self.periodic_cell
        count = len(self.atoms)
        if self.site_properties and (cell is None or not count or not len(self.coords)):
            raise ValueError("Periodic site data require a cell and atomic positions")
        if (
            cell is not None
            and len(self.coords)
            and (_triples(self.coords).shape != (count, 3) or 0 in self.atoms)
        ):
            raise ValueError("Expected one coordinate row per element")
        _validate_site_metadata(
            count,
            kind_labels=_KIND_LABELS.validate_python(getattr(self, "kind_labels", [])) or None,
            selective_dynamics=_SELECTIVE_DYNAMICS.validate_python(
                getattr(self, "selective_dynamics", None)
            ),
            site_properties=_SITE_PROPERTIES.validate_python(self.site_properties),
        )

    @model_serializer(mode="wrap")
    def _serialize_current_structure(
        self, handler: SerializerFunctionWrapHandler, info: SerializationInfo
    ) -> dict[str, Any]:
        self._check_periodic_storage()
        return super()._serialize_current_structure(handler, info)

    def __getstate__(self) -> dict[str, Any]:
        self._check_periodic_storage()
        return super().__getstate__()

    def __setstate__(self, state: dict[str, Any]) -> None:
        # Pydantic unpickling bypasses defaults on older flat frames.
        fields = {"periodic_bonds": (), "site_properties": {}, **state["__dict__"]}
        private = {"_bond_geometry": None, **(state.get("__pydantic_private__") or {})}
        super().__setstate__({**state, "__dict__": fields, "__pydantic_private__": private})


class PeriodicResultFields(PeriodicGeometryFields):
    stress: PintArray3x3 | None = Field(
        default=None, description="Stress tensor in the printed orientation and sign, in kbar"
    )
