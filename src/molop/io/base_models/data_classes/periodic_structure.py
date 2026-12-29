"""A periodic configuration and its image-resolved bonds, independent of a file."""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence, Set
from itertools import product
from math import prod
from typing import TYPE_CHECKING, Annotated, Any

import numpy as np
from pint.facets.plain import PlainQuantity
from pydantic import (
    BeforeValidator,
    ConfigDict,
    Field,
    JsonValue,
    PrivateAttr,
    SerializerFunctionWrapHandler,
    StrictBool,
    TypeAdapter,
    field_serializer,
    field_validator,
    model_serializer,
    model_validator,
)
from typing_extensions import Self

from molop.io.base_models._format_transform import FrameFormatTransformMixin
from molop.io.base_models.Bases import BaseDataClassWithUnit, _equal_field
from molop.structure.utils import atomic_number, pt
from molop.unit import atom_ureg
from molop.utils.functions import integer_index
from molop.utils.types import PintArrayN, PintArrayNx3

from ....structure.periodic_reconstruction import (
    reconstruct_periodic_bonds as _reconstruct_periodic_bonds,
)
from .periodic_cell import PeriodicCell, _triples
from .periodic_topology import PeriodicBond, PeriodicTopology, infer_periodic_bonds


if TYPE_CHECKING:
    from numpy.typing import ArrayLike


def _ordered(value: Any) -> Any:
    """Keep site and axis order while accepting NumPy-backed columns."""
    if isinstance(value, (Set, Mapping, str, bytes, bytearray)):
        raise ValueError("Expected an ordered sequence")
    if isinstance(value, np.ndarray):
        if np.ma.is_masked(value):
            raise ValueError("Masked values cannot determine site or axis data")
        return value.tolist()
    return value


_Atom = Annotated[int, BeforeValidator(atomic_number), Field(gt=0)]
SiteMask = Annotated[tuple[StrictBool, StrictBool, StrictBool], BeforeValidator(_ordered)]
SiteProperties = dict[str, Annotated[tuple[JsonValue, ...], BeforeValidator(_ordered)]]
_SITE_PROPERTIES = TypeAdapter(SiteProperties, config=ConfigDict(allow_inf_nan=False))


def _validate_site_metadata(
    count: int,
    *,
    kind_labels: Sequence[str] | None = None,
    selective_dynamics: Sequence[SiteMask] | None = None,
    site_properties: SiteProperties | None = None,
) -> None:
    if kind_labels is not None and (
        len(kind_labels) != count or not all(label.strip() for label in kind_labels)
    ):
        raise ValueError("Expected one non-empty kind label per atom")
    if selective_dynamics is not None and len(selective_dynamics) != count:
        raise ValueError("Expected one selective dynamics mask per atom")
    for name, values in (site_properties or {}).items():
        if not name.strip() or len(values) != count:
            raise ValueError(f"Expected a site property name and one value per atom for {name!r}")


class PeriodicStructure(FrameFormatTransformMixin, BaseDataClassWithUnit):
    """One geometry in source atom order, with independent per-site data.

    Bare Cartesian coordinates and lattice vectors use angstrom. Structure
    operations return new values so changes in periodic images cannot silently
    change the meaning of a stored bond. Atom indices are zero-based.
    """

    model_config = ConfigDict(
        extra="forbid", revalidate_instances="always", frozen=True, allow_inf_nan=False
    )

    cell: PeriodicCell
    atoms: tuple[_Atom, ...] = Field(min_length=1)
    coords: PintArrayNx3 = Field(repr=False, description="Cartesian positions in angstrom")
    kind_labels: tuple[str, ...] | None = None
    selective_dynamics: tuple[SiteMask, ...] | None = Field(
        default=None, description="Allowed displacements along a, b and c, per site"
    )
    site_properties: SiteProperties = Field(default_factory=dict)
    periodic_bonds: tuple[PeriodicBond, ...] = ()
    _graph: PeriodicTopology = PrivateAttr()

    if TYPE_CHECKING:

        def __init__(
            self,
            *,
            cell: PeriodicCell,
            atoms: Sequence[int | str],
            coords: ArrayLike | PlainQuantity,
            kind_labels: Sequence[str] | None = None,
            selective_dynamics: Sequence[Sequence[bool]] | None = None,
            site_properties: Mapping[str, Sequence[JsonValue]] = ...,
            periodic_bonds: Iterable[PeriodicBond] = (),
        ) -> None: ...

    @field_validator("atoms", "kind_labels", "selective_dynamics", mode="before")
    @classmethod
    def _site_order(cls, value: Any) -> Any:
        return _ordered(value)

    @field_validator("coords", mode="before", json_schema_input_type=list[list[float]])
    @classmethod
    def _cartesian(cls, value: Any) -> Any:
        return atom_ureg.Quantity(_triples(value).copy(), "angstrom")

    @field_serializer("coords", when_used="json")
    def _json_coords(self, value: PintArrayNx3) -> list[list[float]]:
        return value.m_as("angstrom").tolist()

    @model_validator(mode="after")
    def _validate_sites(self) -> Self:
        count = len(self.atoms)
        if len(self.coords) != count:
            raise ValueError("Expected one coordinate row per atom")
        _validate_site_metadata(
            count,
            kind_labels=self.kind_labels,
            selective_dynamics=self.selective_dynamics,
            site_properties=self.site_properties,
        )
        self._graph = PeriodicTopology(n_atoms=count, pbc=self.pbc, bonds=self.periodic_bonds)
        object.__setattr__(self, "periodic_bonds", self._graph.bonds)
        return self

    def __eq__(self, other: object) -> bool:
        # Only stored data define a structure. A cached graph may still hold
        # the previous periodic flags until the next topology query.
        if type(other) is not type(self):
            return NotImplemented
        return self is other or all(
            _equal_field(getattr(self, key), getattr(other, key)) for key in type(self).model_fields
        )

    def model_copy(self, *, update: Mapping[str, Any] | None = None, deep: bool = False) -> Self:
        """Revalidate replacements and give each copy its own mutable array buffers."""
        fields = {name: getattr(self, name) for name in type(self).model_fields}
        clone = type(self).model_validate({**fields, **(update or {})})
        clone.model_fields_set.intersection_update(self.model_fields_set.union(update or ()))
        return clone

    def _check_mutable_fields(self) -> None:
        # The field bindings are frozen but NumPy views and nested JSON data
        # can still be edited. Never export a record we cannot read back.
        count = len(self.atoms)
        if _triples(self.coords).shape != (count, 3):
            raise ValueError("Expected one coordinate row per atom")
        if self.site_properties:
            _validate_site_metadata(
                count, site_properties=_SITE_PROPERTIES.validate_python(self.site_properties)
            )
        self._current_topology()

    @model_serializer(mode="wrap")
    def _serialize_structure(self, handler: SerializerFunctionWrapHandler):
        self._check_mutable_fields()
        return handler(self)

    def __getstate__(self) -> dict[str, Any]:
        self._check_mutable_fields()
        return super().__getstate__()

    @property
    def atom_symbols(self) -> list[str]:
        """Element symbols in site order, independent of CP2K kind names."""
        return [pt.GetElementSymbol(z) for z in self.atoms]

    @property
    def pbc(self) -> tuple[bool, bool, bool] | None:
        """Periodicity of the cell, including unknown periodicity."""
        return self.cell.pbc

    @property
    def fractional_coords(self) -> np.ndarray:
        """Fractional coordinates without folding positions into the unit cell."""
        return self.cell.to_fractional(self.coords)

    @classmethod
    def from_fractional(
        cls,
        *,
        atoms: Sequence[int | str],
        fractional_coords: Any,
        cell: PeriodicCell,
        **kwargs: Any,
    ) -> Self:
        """Construct from row vectors, with Cartesian positions given by S @ H."""
        return cls(atoms=atoms, coords=cell.to_cartesian(fractional_coords), cell=cell, **kwargs)

    @property
    def topology(self) -> PeriodicTopology:
        """The specified periodic graph. Reading it never infers connectivity."""
        return self._current_topology()

    def _current_topology(self) -> PeriodicTopology:
        if self._graph.pbc != self.pbc:
            self._graph = PeriodicTopology(
                n_atoms=len(self.atoms), pbc=self.pbc, bonds=self.periodic_bonds
            )
        return self._graph

    def with_bonds(self, bonds: Iterable[PeriodicBond]) -> Self:
        """Replace all image-resolved edges after checking against this cell."""
        return self.model_copy(update={"periodic_bonds": tuple(bonds)})

    def infer_bonds(
        self, *, cutoff: float | PlainQuantity | None = None, scale: float = 1.2
    ) -> tuple[PeriodicBond, ...]:
        """Find contacts by distance. No bond orders are assigned from chemistry."""
        return infer_periodic_bonds(self.atoms, self.coords, self.cell, cutoff=cutoff, scale=scale)

    def with_inferred_bonds(
        self, *, cutoff: float | PlainQuantity | None = None, scale: float = 1.2
    ) -> Self:
        """Return a copy with distance-based single bonds, replacing any previous edges."""
        return self.with_bonds(self.infer_bonds(cutoff=cutoff, scale=scale))

    # Bind the public function directly so help() and IDEs show the same
    # keyword defaults for the method and the standalone entry point.
    reconstruct_periodic_bonds = _reconstruct_periodic_bonds

    def displacement(self, i: int, j: int, *, mic: bool = True) -> PlainQuantity:
        """Return the Cartesian i-to-j vector, using the minimum image by default."""
        i, j = (integer_index(k, message="Expected an atom index") for k in (i, j))
        if min(i, j) < 0 or max(i, j) >= len(self.atoms):
            raise IndexError("Periodic atom index out of range")
        delta = self.coords[j] - self.coords[i]
        return self.cell.minimum_image(delta) if mic else delta.to("angstrom")

    def distance(self, i: int, j: int, *, mic: bool = True) -> PlainQuantity:
        """Return the atom pair distance in angstrom."""
        vector = self.displacement(i, j, mic=mic)
        return atom_ureg.Quantity(np.linalg.norm(vector.magnitude), "angstrom")

    @property
    def bond_vectors(self) -> PintArrayNx3:
        """All stored edge vectors in canonical bond order, using each exact image."""
        bonds = self.topology.bonds
        rows = np.asarray([(b.i, b.j) for b in bonds], dtype=np.intp).reshape(-1, 2)
        shifts = np.asarray([b.image_shift for b in bonds], dtype=float).reshape(-1, 3)
        coords = self.coords.m_as("angstrom")
        values = (
            coords[rows[:, 1]] - coords[rows[:, 0]] + shifts @ self.cell.vectors.m_as("angstrom")
        )
        if not np.isfinite(values).all():
            raise ValueError("Non-finite periodic bond displacement")
        return values * atom_ureg.angstrom

    @property
    def bond_lengths(self) -> PintArrayN:
        """Lengths in angstrom in the same order as periodic_bonds."""
        return np.linalg.norm(self.bond_vectors.magnitude, axis=1) * atom_ureg.angstrom

    def wrap(self) -> Self:
        """Fold periodic axes, adjusting every image index to preserve the bond vector."""
        coords, shifts = self.cell.wrap_with_shift(self.coords)
        bonds = []
        for bond in self.periodic_bonds:
            # r'_k = r_k + w_k H, so s' = s + w_i - w_j.
            shift = tuple(
                value + int(shifts[bond.i, axis]) - int(shifts[bond.j, axis])
                for axis, value in enumerate(bond.image_shift)
            )
            bonds.append(bond.model_copy(update={"image_shift": shift}))
        return self.model_copy(update={"coords": coords, "periodic_bonds": bonds})

    def supercell(self, repeats: Sequence[int]) -> Self:
        """Tile along a, b and c. Sites are ordered by image, then by original index.

        Integer division gives the residual translation in the enlarged cell,
        including for bonds that cross several original cells in either direction.
        Copies along a nonperiodic axis remain disconnected unless explicitly
        joined with new bonds.
        """
        repeats = _ordered(repeats)
        sizes = tuple(integer_index(n, message="Expected integer repeats") for n in repeats)
        if len(sizes) != 3 or min(sizes) < 1:
            raise ValueError("Supercell repeats must be three positive integers")
        copies = prod(sizes)
        n = len(self.atoms)
        vectors = self.cell.vectors.m_as("angstrom")
        coords = np.empty((copies, n, 3))
        positions = self.coords.m_as("angstrom")
        bonds = []
        for index, image in enumerate(product(*(range(nk) for nk in sizes))):
            coords[index] = positions + image @ vectors
            for edge in self.periodic_bonds:
                destination = [
                    divmod(origin + delta, size)
                    for origin, delta, size in zip(image, edge.image_shift, sizes, strict=True)
                ]
                (a, x), (b, y), (c, z) = destination
                other = (x * sizes[1] + y) * sizes[2] + z
                bonds.append(
                    PeriodicBond(
                        i=index * n + edge.i,
                        j=other * n + edge.j,
                        image_shift=(a, b, c),
                        bond_order=edge.bond_order,
                    )
                )
        return type(self)(
            cell=PeriodicCell(vectors=np.asarray(sizes)[:, None] * vectors, pbc=self.pbc),
            atoms=self.atoms * copies,
            coords=coords.reshape(-1, 3),
            kind_labels=None if self.kind_labels is None else self.kind_labels * copies,
            selective_dynamics=None
            if self.selective_dynamics is None
            else self.selective_dynamics * copies,
            site_properties={key: values * copies for key, values in self.site_properties.items()},
            periodic_bonds=bonds,
        )
