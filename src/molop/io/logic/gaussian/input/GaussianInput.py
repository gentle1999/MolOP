from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from math import degrees, isfinite
from typing import Any, ClassVar, Literal, cast

import numpy as np
from molgr.config import CONFIG as MOLGR_CONFIG
from pint.facets.numpy.quantity import NumpyQuantity
from pint.facets.plain import PlainQuantity
from pydantic import Field, model_validator
from rdkit import Chem

from molop.config import molopconfig, moloplogger
from molop.io.base_models.Bases import BaseDataClassWithUnit
from molop.io.base_models.DataClasses import AtomInInternalCoords, InternalCoords
from molop.io.logic.gaussian.input.GaussianLink0 import (
    GJFLink0 as GJFLink0,
)
from molop.io.logic.gaussian.input.GaussianLink0 import (
    GJFLink0Commands as GJFLink0Commands,
)
from molop.io.logic.gaussian.input.GaussianRoute import GaussianRouteSemantic
from molop.io.logic.qm.numeric import number
from molop.structure.FormatConverter import rdmol_to_gjf_connectivity
from molop.structure.GeometryTransformation import merge_mols_directly
from molop.structure.serialization import xyz_block
from molop.structure.topology_reconstruction import (
    NativeReconstructionConcurrencyError,
    config_for_policy,
    is_suspicious_graph,
    reconstruct_single_topology,
)
from molop.structure.utils import atomic_number
from molop.unit import atom_ureg
from molop.utils.arrays import all_finite
from molop.utils.types import PintArrayNx3


pt = Chem.GetPeriodicTable()


def _gaussian_element_symbol_from_label(element_label: str) -> str:
    if element_label.isdecimal():
        number = atomic_number(int(element_label))
        if not number:
            raise ValueError("Gaussian atomic numbers must be positive")
        return pt.GetElementSymbol(number)
    # Gaussian labels can append a number to the element, e.g. CL12.
    for index in (1, 2):
        if element_label[index : index + 1].isdigit():
            return element_label[:index].capitalize()
    return element_label.capitalize()


def _coordinate_text(value: float) -> str:
    """Keep the usual six decimals unless that would change the coordinate."""
    if not isfinite(value):
        raise ValueError("Gaussian coordinates must be finite")
    short = f"{value:.6f}"
    return short if float(short) == value else f"{value:.15g}"


@dataclass(frozen=True, slots=True)
class GJFCoordinateUnits:
    """Multipliers from Gaussian input numbers to angstroms and degrees."""

    length: float = 1.0
    angle: float = 1.0

    def normalize(self, values: list[str]) -> str:
        # Cartesian triples contain lengths only. In Z-matrices the numeric
        # values alternate with atom references, followed by an optional flag.
        positions = range(3) if len(values) == 3 else range(1, len(values), 2)
        for i in positions:
            factor = self.length if len(values) == 3 or i == 1 else self.angle
            token = values[i].replace("D", "E").replace("d", "e")
            try:
                value = number(token) * factor
            except ValueError as exc:
                raise ValueError(f"Unresolved Gaussian coordinate value {values[i]!r}") from exc
            if not isfinite(value):
                raise ValueError(f"Non-finite Gaussian coordinate value {values[i]!r}")
            values[i] = token if factor == 1 else str(value)
        return " ".join(values)


class GJFRouteSection(BaseDataClassWithUnit):
    route: str = Field(default="", description="Route section")
    semantic_route: GaussianRouteSemantic = Field(
        default_factory=GaussianRouteSemantic, description="Structured Gaussian route semantics"
    )

    @classmethod
    def from_str(cls, data: str) -> GJFRouteSection:
        from molop.io.logic.gaussian.input.GaussianInputParsing import (
            parse_gjf_route_section,
        )

        return parse_gjf_route_section(data)

    @model_validator(mode="before")
    @classmethod
    def normalize_route_payload(cls, data: Any):
        if not isinstance(data, Mapping):
            return data
        payload = dict(data)
        semantic = payload.get("semantic_route")
        if not payload.get("route") and isinstance(semantic, GaussianRouteSemantic):
            payload["route"] = semantic.raw_route or semantic.normalized_route
        return payload

    @model_validator(mode="after")
    def validate_route(self):
        if self.route and not self.route.startswith("#"):
            self.route = f"# {self.route}".replace(" \n", "").replace("\n", "")
        return self

    def _render(self, **kwargs) -> str:
        return (self.route or "#") + "\n\n"

    def with_connectivity(self, enabled: bool) -> GJFRouteSection:
        """Keep one Geom directive in sync with an added or removed connection table."""
        semantic = self.effective_semantic
        if (
            semantic.geom_options.connectivity == enabled
            and sum(token.key == "geom" for token in semantic.tokens) <= 1
        ):
            return self
        parts: list[str] = []
        options: list[str] = []
        position = None
        for token in semantic.tokens:
            if token.key != "geom":
                parts.append(token.raw)
                continue
            if position is None:
                position = len(parts)
            options.extend(
                key if value is None else f"{key}={value}"
                for key, value in (token.param_map or {}).items()
                if key != "connectivity"
            )
            if token.scalar_value and token.scalar_value != "connectivity":
                options.append(token.scalar_value)
        if enabled:
            options.append("Connectivity")
        if options:
            value = "Connectivity" if options == ["Connectivity"] else f"({','.join(options)})"
            parts.insert(position if position is not None else len(parts), f"Geom={value}")
        return GJFRouteSection.from_str(" ".join(parts) or "#")

    def to_dict(self) -> dict[str, Any]:
        return self.semantic_route.to_route_dict()

    def dieze_tag(self) -> str | None:
        return self.semantic_route.dieze_tag

    @property
    def effective_semantic(self) -> GaussianRouteSemantic:
        if self.route and self.route != self.semantic_route.raw_route:
            return GJFRouteSection.from_str(self.route).semantic_route
        return self.semantic_route

    @property
    def coordinate_units(self) -> GJFCoordinateUnits:
        option = self.effective_semantic.option_maps.get("units")
        if option is None:
            return GJFCoordinateUnits()
        names = set(option.params)
        if option.scalar_value:
            names.add(option.scalar_value)
        return GJFCoordinateUnits(
            length=atom_ureg.Quantity(1, "bohr").m_as("angstrom")
            if names & {"au", "bohr", "bohrs"}
            else 1.0,
            angle=degrees(1) if names & {"rad", "radians"} else 1.0,
        )


class GJFTitleCard(BaseDataClassWithUnit):
    # follow G16 manual (https://gaussian.com/input/)
    INVALID_CHARS: ClassVar[list[str]] = ["@", "#", "!", "-", "_", r"\\"]

    title_card: str = Field(default="", description="Title card")

    @classmethod
    def from_str(cls, data: str) -> GJFTitleCard:
        from molop.io.logic.gaussian.input.GaussianInputParsing import (
            parse_gjf_title_card,
        )

        return parse_gjf_title_card(data)

    @classmethod
    def cleaned_text(cls, text: str) -> str:
        for char in cls.INVALID_CHARS:
            text = text.replace(char, " ")
        # Blank lines end the title section. Separator comments from other
        # formats (e.g. "# ------") can become entirely blank after cleanup.
        return "\n".join(line for line in text.splitlines() if line.strip())

    @model_validator(mode="after")
    def validate_title_card(self):
        self.title_card = self.cleaned_text(self.title_card)
        if self.title_card:
            line_count = len(self.title_card.splitlines())
            if line_count > 5:
                raise ValueError("Title card cannot exceed 5 lines")
        return self

    def checked_title(self) -> str:
        if "\0" in self.title_card:
            raise ValueError("A Gaussian title card cannot contain a null character")
        return self.title_card

    def _render(self, **kwargs) -> str:
        return self.checked_title() + "\n\n"


class GJFAtomSpecification(BaseDataClassWithUnit):
    element_label: str = Field(description="Element label")
    atom_type: str | None = Field(default=None, description="Atom type")
    charge: float | None = Field(default=None, allow_inf_nan=False, description="Atom charge")
    params: dict[str, str] = Field(default={}, description="Atom parameters")
    frozen_tag: str | None = Field(default=None, description="Frozen tag")
    coords_part: str = Field(
        description="Atom coordinates part, may be cartesian or internal coordinates"
    )

    @classmethod
    def from_str(cls, data: str) -> GJFAtomSpecification:
        from molop.io.logic.gaussian.input.GaussianInputParsing import (
            parse_gjf_atom_specification,
        )

        return parse_gjf_atom_specification(data)

    def _render(
        self, *, coordinate_units: GJFCoordinateUnits = GJFCoordinateUnits(), **kwargs
    ) -> str:
        atom_part = (
            f"{self.element_label}"
            + (f"-{self.atom_type}" if self.atom_type is not None else "")
            + (f"-{self.charge}" if self.charge is not None else "")
            + (
                "(" + ",".join([f"{k}={v}" for k, v in self.params.items()]) + ")"
                if self.params
                else ""
            )
            + (f" {self.frozen_tag}" if self.frozen_tag is not None else "")
        )
        if self.is_cartesian_coords():
            coord_part = "".join(
                f" {_coordinate_text(float(coord) / coordinate_units.length):>14}"
                for coord in self.coords_part.split()
            )
        elif self.is_internal_coords():
            values = self.coords_part.split()
            format_flag: int | None = None
            if len(values) % 2 == 1 and len(values) >= 3 and values[-1] in {"0", "1"}:
                format_flag = int(values[-1])
                values = values[:-1]

            pair_count = len(values) // 2
            pairs: list[tuple[int, float]] = []
            for pair_idx in range(pair_count):
                idx_val = int(values[pair_idx * 2])
                number_val = float(values[pair_idx * 2 + 1])
                factor = coordinate_units.length if pair_idx == 0 else coordinate_units.angle
                pairs.append((idx_val, number_val / factor))

            coord_part = "".join(f" {idx:4d} {_coordinate_text(value):>14}" for idx, value in pairs)
            if format_flag is not None:
                coord_part += f"{format_flag:5d}"
        else:
            coord_part = self.coords_part
        return f"{atom_part:6s}{coord_part}\n"

    def get_fragment_id(self) -> int:
        if self.params is None:
            return 0
        return int(self.params.get("fragment", "0"))

    def is_cartesian_coords(self) -> bool:
        return len(self.coords_part.split()) == 3

    def is_internal_coords(self) -> bool:
        values = self.coords_part.split()
        return len(values) in {2, 4, 6} or (len(values) in {5, 7} and values[-1] in {"0", "1"})

    @property
    def symbol(self) -> str:
        return _gaussian_element_symbol_from_label(self.element_label)

    @property
    def cartesian_coords(self) -> NumpyQuantity:
        if not self.is_cartesian_coords():
            raise ValueError("Atom coordinates must be cartesian coordinates")
        return np.array([float(coord) for coord in self.coords_part.split()]) * atom_ureg.angstrom

    @property
    def internal_coords(self) -> tuple[int, int, int, PlainQuantity, PlainQuantity, PlainQuantity]:
        if not self.is_internal_coords():
            raise ValueError("Atom coordinates must be internal coordinates")
        raw_values = self.coords_part.split()
        format_flag = (
            int(raw_values[-1]) if len(raw_values) % 2 == 1 and raw_values[-1] in {"0", "1"} else 0
        )
        values = (
            raw_values[:-1] if format_flag in {0, 1} and len(raw_values) % 2 == 1 else raw_values
        )
        pair_count = len(values) // 2
        indices = [int(values[i]) if i < len(values) else 0 for i in (0, 2, 4)]
        distance = float(values[1])
        angle = float(values[3]) if pair_count >= 2 else 0.0
        dihedral = float(values[5]) if pair_count >= 3 else 0.0

        if distance <= 0:
            raise ValueError("Z-matrix bond length must be positive")
        if pair_count >= 2 and not 0 < angle < 180:
            raise ValueError("Z-matrix bond angle must be between 0 and 180 degrees")
        if pair_count >= 3 and format_flag == 1 and not 0 < dihedral < 180:
            raise ValueError("Alternate Z-matrix second angle must be between 0 and 180 degrees")
        return (
            indices[0],
            indices[1],
            indices[2],
            atom_ureg.Quantity(distance, "angstrom"),
            atom_ureg.Quantity(angle, "degree"),
            atom_ureg.Quantity(dihedral, "degree"),
        )

    @property
    def is_dummy(self) -> bool:
        return self.symbol == "X"

    @property
    def is_ghost(self) -> bool:
        return self.symbol == "Bq" or (self.atom_type or "").upper() == "BQ"

    def to_atom_in_internal_coordinates_coords(self) -> AtomInInternalCoords:
        if not self.coords_part.strip():
            return AtomInInternalCoords(
                symbol=self.element_label,
                is_dummy=self.is_dummy,
                is_ghost=self.is_ghost,
            )

        internal_coords = self.internal_coords
        values = self.coords_part.split()
        zmat_format = int(values[-1]) if len(values) % 2 == 1 and values[-1] in {"0", "1"} else 0

        def _to_zero_based(index: int) -> int:
            return max(index - 1, 0) if index > 0 else 0

        return AtomInInternalCoords(
            symbol=self.element_label,
            distance_to_index=_to_zero_based(internal_coords[0]),
            distance=internal_coords[3],
            angle_to_index=_to_zero_based(internal_coords[1]),
            angle=internal_coords[4],
            dihedral_to_index=_to_zero_based(internal_coords[2]),
            dihedral=internal_coords[5],
            zmat_format=zmat_format,
            is_dummy=self.is_dummy,
            is_ghost=self.is_ghost,
        )

    @property
    def atomic_number(self) -> int:
        return atomic_number(self.symbol)


class GJFMoleculeSpecificationsFragment(BaseDataClassWithUnit):
    fragment_id: int = Field(default=0, description="Fragment ID")
    total_charge: int = Field(default=0, description="Total charge")
    spin_multiplicity: int = Field(default=1, description="Spin multiplicity")
    atom_specifications: list[GJFAtomSpecification] = Field(
        default_factory=list, description="Atom specifications"
    )

    def _all_atoms_cartesian(self) -> bool:
        return all(atom_spec.is_cartesian_coords() for atom_spec in self.atom_specifications)

    def _all_atoms_internal(self) -> bool:
        return all(
            (not atom_spec.coords_part.strip()) or atom_spec.is_internal_coords()
            for atom_spec in self.atom_specifications
        )

    def _deferred_coordinates(self) -> Callable[[], PintArrayNx3]:
        """Share one Z-matrix conversion between inference and Cartesian output."""
        coordinates: PintArrayNx3 | None = None

        def resolve() -> PintArrayNx3:
            nonlocal coordinates
            if coordinates is None:
                coordinates = self.coords()
            return coordinates

        return resolve

    def _render_cartesian(
        self, *, resolve_coordinates: Callable[[], PintArrayNx3] | None = None, **kwargs
    ) -> str:
        coords = (resolve_coordinates or self.coords)().to(atom_ureg.angstrom).magnitude
        rendered_lines: list[str] = []
        # The first Z-matrix row has no references but still represents an atom.
        for atom_spec, (x, y, z) in zip(self.atom_specifications, coords, strict=True):
            rendered_atom = atom_spec.model_copy(
                update={"coords_part": " ".join(map(_coordinate_text, (x, y, z)))}
            )
            rendered_lines.append(rendered_atom._render(**kwargs))
        return "".join(rendered_lines)

    def _render_internal(self, *, edited_positions: PintArrayNx3 | None = None, **kwargs) -> str:
        internal = InternalCoords.from_cartesian_coords(
            self.symbols(), self.coords() if edited_positions is None else edited_positions
        )
        rendered_lines: list[str] = []
        for internal_idx, (atom_spec, atom_internal) in enumerate(
            zip(self.atom_specifications, internal, strict=True), start=1
        ):
            tokens: list[str] = []
            if internal_idx >= 2:
                distance = atom_internal.distance.m_as("angstrom")
                if round(distance, 6) <= 0:
                    raise ValueError(f"Z-matrix bond length rounds to zero at atom {internal_idx}")
                tokens.extend(
                    [
                        str(atom_internal.distance_to_index + 1),
                        _coordinate_text(distance),
                    ]
                )
            if internal_idx >= 3:
                angle = atom_internal.angle.m_as("degree")
                if not 0 < round(angle, 6) < 180:
                    raise ValueError(
                        f"Cannot write a Gaussian Z-matrix with collinear references at atom {internal_idx}"
                    )
                tokens.extend(
                    [
                        str(atom_internal.angle_to_index + 1),
                        _coordinate_text(angle),
                    ]
                )
            if internal_idx >= 4:
                tokens.extend(
                    [
                        str(atom_internal.dihedral_to_index + 1),
                        _coordinate_text(atom_internal.dihedral.m_as("degree")),
                    ]
                )
                if atom_internal.zmat_format in {0, 1}:
                    tokens.append(str(atom_internal.zmat_format))

            rendered_atom = atom_spec.model_copy(
                update={"coords_part": " ".join(tokens), "frozen_tag": None}
            )
            rendered_lines.append(rendered_atom._render(**kwargs))
        return "".join(rendered_lines)

    def _prepare_coordinates(
        self, *, edited_positions: PintArrayNx3 | None = None, **kwargs: Any
    ) -> Callable[[], str]:
        coords_type = kwargs.get("coords_type", "auto")
        if edited_positions is not None and coords_type != "internal":
            # A common coordinate edit replaces real sites only. Keep the
            # native labels, frozen flags, fragments and ghost positions.
            def render_edited() -> str:
                rows = iter(edited_positions.m_as("angstrom"))
                lines = []
                for atom in self.atom_specifications:
                    if not atom.is_dummy and not atom.is_ghost:
                        text = " ".join(str(float(value)) for value in next(rows))
                        atom = atom.model_copy(update={"coords_part": text})
                    lines.append(atom._render(**kwargs))
                return "".join(lines)

            return render_edited
        if coords_type == "cartesian" and not self._all_atoms_cartesian():
            if any(atom.is_dummy or atom.is_ghost for atom in self.atom_specifications):
                raise ValueError(
                    "coords_type='cartesian' cannot convert internal coordinates when dummy or ghost atoms are present"
                )
            return lambda: self._render_cartesian(**kwargs)
        if coords_type == "internal" and (
            edited_positions is not None or not self._all_atoms_internal()
        ):
            if any(atom.is_dummy or atom.is_ghost for atom in self.atom_specifications):
                raise ValueError(
                    "coords_type='internal' cannot convert cartesian coordinates when dummy or ghost atoms are present"
                )
            if any(atom.frozen_tag == "-1" for atom in self.atom_specifications):
                raise ValueError("Cannot preserve frozen Cartesian atoms in a Gaussian Z-matrix")
            return lambda: self._render_internal(edited_positions=edited_positions, **kwargs)
        return lambda: "".join(atom._render(**kwargs) for atom in self.atom_specifications)

    def _render(self, **kwargs) -> str:
        return self._prepare_coordinates(**kwargs)()

    def to_internal_coords(self) -> InternalCoords:
        return InternalCoords(
            items=[
                atom_spec.to_atom_in_internal_coordinates_coords()
                for atom_spec in self.atom_specifications
            ]
        )

    def fragment_molecule(self, *, xyz: str | None = None) -> Chem.rdchem.Mol | None:
        try:
            return reconstruct_single_topology(
                xyz if xyz is not None else self.to_XYZ_block(),
                total_charge=self.total_charge,
                spin_multiplicity=self.spin_multiplicity,
                backend=molopconfig.graph_reconstruction_backend,
                make_dative_bonds=molopconfig.make_dative_bonds,
                make_stereochemistry=molopconfig.make_stereochemistry,
                config=config_for_policy(MOLGR_CONFIG, molopconfig.reconstruction_failure_policy),
            )
        except NativeReconstructionConcurrencyError:
            # A concurrency boundary violation must reach the caller.  Turning
            # it into an empty fragment would silently produce an incomplete
            # Gaussian graph and hide an unsafe scheduling decision.
            raise
        except Exception as e:
            moloplogger.error(f"{e}")
            return None

    def symbols(self) -> list[str]:
        return [
            atom_spec.symbol
            for atom_spec in self.atom_specifications
            if not atom_spec.is_dummy and not atom_spec.is_ghost
        ]

    def atomic_numbers(self) -> list[int]:
        return [
            atom_spec.atomic_number
            for atom_spec in self.atom_specifications
            if not atom_spec.is_dummy and not atom_spec.is_ghost
        ]

    def coords(self) -> PintArrayNx3:
        if not self.atom_specifications:
            return np.zeros((0, 3)) * atom_ureg.angstrom
        if self.atom_specifications[0].is_cartesian_coords():
            return (
                np.array(
                    [
                        atom_spec.cartesian_coords.magnitude
                        for atom_spec in self.atom_specifications
                        if not atom_spec.is_dummy and not atom_spec.is_ghost
                    ]
                ).reshape(-1, 3)
                * atom_ureg.angstrom
            )
        else:
            return self.to_internal_coords().to_cartesian_coords()

    def to_XYZ_block(self) -> str:
        from molop.io.logic.coords.frame_models._xyz import render_internal_xyz

        return render_internal_xyz(self.symbols(), self.coords().magnitude)


class GJFMoleculeSpecifications(BaseDataClassWithUnit):
    total_charge: int = Field(default=0, description="Total charge")
    spin_multiplicity: int = Field(default=1, description="Spin multiplicity")
    single_fragment_state: bool = Field(
        default=False,
        description="The charge line explicitly includes a single fragment charge and spin pair",
        exclude_if=lambda value: not value,
    )

    molecule_fragments: list[GJFMoleculeSpecificationsFragment] = Field(
        default_factory=list, description="Molecule fragments"
    )
    atom_order: list[int] = Field(
        default_factory=list,
        description="Indices into the flattened fragments in original atom order, if interleaved",
        exclude_if=lambda value: not value,
    )

    @classmethod
    def from_str(
        cls, data: str, *, coordinate_units: GJFCoordinateUnits = GJFCoordinateUnits()
    ) -> GJFMoleculeSpecifications:
        from molop.io.logic.gaussian.input.GaussianInputParsing import (
            parse_gjf_molecule_specifications,
        )

        return parse_gjf_molecule_specifications(data, coordinate_units=coordinate_units)

    def _combined_geometry(self) -> GJFMoleculeSpecificationsFragment:
        # Z-matrix references span the whole molecule, including fragment boundaries.
        if len(self.molecule_fragments) == 1:
            return self.molecule_fragments[0]
        atoms = [atom for frag in self.molecule_fragments for atom in frag.atom_specifications]
        if self.atom_order:
            if sorted(self.atom_order) != list(range(len(atoms))):
                raise ValueError("Atom order does not match the Gaussian fragment atoms")
            atoms = [atoms[index] for index in self.atom_order]
        return GJFMoleculeSpecificationsFragment(
            total_charge=self.total_charge,
            spin_multiplicity=self.spin_multiplicity,
            atom_specifications=atoms,
        )

    def check_site_records(self) -> None:
        """Check edited section models without constructing Cartesian positions."""
        from molop.io.logic.gaussian.input.GaussianInputParsing import (
            _validate_internal_coordinate_references,
        )

        records = self._combined_geometry().atom_specifications
        _validate_internal_coordinate_references(records)
        for atom in records:
            if not (atom.is_dummy or atom.is_ghost):
                _ = atom.atomic_number
            if atom.is_cartesian_coords():
                if not all(isfinite(float(v)) for v in atom.coords_part.split()):
                    raise ValueError("Gaussian coordinates must be finite")
            elif atom.coords_part.strip() and not all(
                isfinite(x.m) for x in atom.internal_coords[3:]
            ):
                raise ValueError("Gaussian internal coordinates must be finite")

    def charge_multiplicity_line(self) -> str:
        line = f"{self.total_charge} {self.spin_multiplicity}"
        if (
            self.single_fragment_state
            or len(self.molecule_fragments) > 1
            or (self.molecule_fragments and not self.molecule_fragments[0].atom_specifications)
        ):
            line += "".join(
                f" {frag.total_charge} {frag.spin_multiplicity}" for frag in self.molecule_fragments
            )
        return line

    def _render(
        self,
        add_gjf_connectivity: bool = False,
        connectivity_text: str | None = None,
        **kwargs: Any,
    ) -> str:
        render = self._prepare_specification(add_gjf_connectivity, **kwargs)
        return render(connectivity_text)

    def _prepare_specification(
        self, add_gjf_connectivity: bool, **kwargs: Any
    ) -> Callable[[str | None], str]:
        if not self.molecule_fragments:
            return lambda _: ""
        render_coordinates = self._combined_geometry()._prepare_coordinates(**kwargs)

        def render(connectivity_text: str | None) -> str:
            specification = self.charge_multiplicity_line() + "\n" + render_coordinates() + "\n"
            if add_gjf_connectivity:
                specification += (
                    connectivity_text if connectivity_text is not None else self.connectivity()
                ) + "\n\n"
            return specification

        return render

    def symbols(self) -> list[str]:
        return self._combined_geometry().symbols()

    def atomic_numbers(self) -> list[int]:
        return self._combined_geometry().atomic_numbers()

    def connectivity_centers(self) -> list[int]:
        """Keep non-real centers in their original positions for table validation only."""
        return [
            0 if atom.is_dummy or atom.is_ghost else atom.atomic_number
            for atom in self._combined_geometry().atom_specifications
        ]

    def coords(self) -> PintArrayNx3:
        if len(self.molecule_fragments) == 0:
            return np.zeros((0, 3)) * atom_ureg.angstrom
        return self._combined_geometry().coords()

    def to_XYZ_block(self) -> str:
        from molop.io.logic.coords.frame_models._xyz import render_internal_xyz

        return render_internal_xyz(self.symbols(), self.coords().magnitude)

    def _real_atom_order(self) -> list[int]:
        atoms = [atom for frag in self.molecule_fragments for atom in frag.atom_specifications]
        real = [i for i, atom in enumerate(atoms) if not atom.is_dummy and not atom.is_ghost]
        indices = {index: position for position, index in enumerate(real)}
        return [indices[i] for i in self.atom_order if i in indices]

    @property
    def rdmol_fragments(self) -> list[Chem.rdchem.Mol]:
        # Resolve cross-fragment Z-matrix references before separating fragments.
        grouped_coords = self.coords().m_as("angstrom")
        if self.atom_order:
            grouped_coords = grouped_coords[np.argsort(self._real_atom_order())]
        fragments = []
        start = 0
        for index, frag in enumerate(self.molecule_fragments, start=1):
            symbols = frag.symbols()
            if not symbols:
                continue
            end = start + len(symbols)
            xyz = xyz_block(symbols, grouped_coords[start:end])
            rdmol = frag.fragment_molecule(xyz=xyz)
            if (
                rdmol is None
                or is_suspicious_graph(rdmol)
                or [a.GetAtomicNum() for a in rdmol.GetAtoms()] != frag.atomic_numbers()
            ):
                raise ValueError(
                    f"Cannot reconstruct a complete graph for Gaussian fragment {index}"
                )
            fragments.append(rdmol)
            start = end
        return fragments

    @property
    def rdmol(self) -> Chem.rdchem.Mol:
        merged = merge_mols_directly(self.rdmol_fragments)
        if not self.atom_order:
            return merged
        order = self._real_atom_order()
        if merged.GetNumAtoms() != len(order):
            raise ValueError("Cannot restore atom order after incomplete fragment reconstruction")
        return Chem.RenumberAtoms(merged, order)

    def connectivity(self) -> str:
        return rdmol_to_gjf_connectivity(self.rdmol)


def build_gjf_molecule_specifications_from_frame_payload(
    payload: Mapping[str, Any],
) -> GJFMoleculeSpecifications | None:
    atoms = payload.get("atoms")
    coords = payload.get("coords")
    if not isinstance(atoms, Sequence) or isinstance(atoms, (str, bytes)) or not atoms:
        return None

    coord_values: list[list[float]] | None = None
    if hasattr(coords, "m_as"):
        coord_values = np.asarray(cast(Any, coords).m_as("angstrom")).tolist()
    elif isinstance(coords, np.ndarray):
        coord_values = coords.tolist()
    elif coords is not None and hasattr(coords, "magnitude"):
        coord_values = np.asarray(cast(Any, coords).magnitude).tolist()
    elif isinstance(coords, list):
        coord_values = coords

    if not isinstance(coord_values, list) or len(coord_values) != len(atoms):
        return None

    atom_specifications: list[GJFAtomSpecification] = []
    for atom, row in zip(atoms, coord_values, strict=True):
        if not isinstance(row, list) or len(row) < 3:
            return None
        try:
            x, y, z = float(row[0]), float(row[1]), float(row[2])
        except Exception:
            return None

        if isinstance(atom, str):
            symbol = atom
        else:
            try:
                symbol = pt.GetElementSymbol(int(atom))
            except Exception:
                return None
        if symbol == "*":
            raise ValueError("Replace wildcard atoms before generating Gaussian input")
        if not all(isfinite(value) for value in (x, y, z)):
            raise ValueError("Gaussian coordinates must be finite")
        atom_specifications.append(
            GJFAtomSpecification(
                element_label=symbol,
                coords_part=" ".join(map(_coordinate_text, (x, y, z))),
            )
        )

    total_charge = int(payload.get("charge", 0) or 0)
    spin_multiplicity = int(payload.get("multiplicity", 1) or 1)
    return GJFMoleculeSpecifications(
        total_charge=total_charge,
        spin_multiplicity=spin_multiplicity,
        molecule_fragments=[
            GJFMoleculeSpecificationsFragment(
                fragment_id=0,
                total_charge=total_charge,
                spin_multiplicity=spin_multiplicity,
                atom_specifications=atom_specifications,
            )
        ],
    )


def normalize_gjf_frame_geometry_payload(payload: Mapping[str, Any]) -> dict[str, Any]:
    normalized = dict(payload)
    if normalized.get("molecule_specifications") is not None:
        return normalized

    built = build_gjf_molecule_specifications_from_frame_payload(normalized)
    if built is None:
        return normalized

    normalized["molecule_specifications"] = built
    coords = normalized.get("coords")
    if isinstance(coords, np.ndarray):
        normalized["coords"] = coords * atom_ureg.angstrom
    elif isinstance(coords, list):
        normalized["coords"] = np.asarray(coords, dtype=float) * atom_ureg.angstrom
    return normalized


def _apply_gjf_geometry_edits(
    specifications: GJFMoleculeSpecifications, edits: Mapping[str, Any], *, defer_render: bool
) -> None:
    if "charge" in edits:
        specifications.total_charge = edits["charge"]
    if "multiplicity" in edits:
        specifications.spin_multiplicity = edits["multiplicity"]
    if "atoms" in edits and edits["atoms"] != specifications.atomic_numbers():
        raise ValueError("Edited atom identities require updated Gaussian molecule specifications")
    if "coords" not in edits:
        return
    geometry = specifications._combined_geometry()
    count = sum(not atom.is_ghost and not atom.is_dummy for atom in geometry.atom_specifications)
    if count != len(geometry.atom_specifications) and not geometry._all_atoms_cartesian():
        raise ValueError(
            "Cannot update a Z-matrix with dummy or ghost centers from real atoms alone"
        )
    coords = edits["coords"]
    if coords.shape != (count, 3) or not (defer_render or all_finite(coords.m)):
        raise ValueError("Edited coordinates must contain three finite values per Gaussian atom")
    if defer_render:
        return
    atoms = (
        atom for atom in geometry.atom_specifications if not atom.is_ghost and not atom.is_dummy
    )
    for atom, row in zip(atoms, coords.m_as("angstrom"), strict=True):
        atom.coords_part = " ".join(str(float(value)) for value in row)


def _route_for_explicit_geometry(route: GJFRouteSection) -> GJFRouteSection:
    """Keep the selected output frame instead of retrieving geometry from a checkpoint."""
    semantic = route.effective_semantic
    if not semantic.checkpoint_geometry_mode:
        return route
    parts = []
    for token in semantic.tokens:
        if token.key != "geom":
            parts.append(token.raw)
            continue
        remaining = [
            key if value is None else f"{key}={value}"
            for key, value in (token.param_map or {}).items()
            if key not in {"allcheck", "check", "checkpoint", "step", "ngeom"}
        ]
        if remaining:
            parts.append(f"Geom=({','.join(remaining)})")
    return GJFRouteSection.from_str(" ".join(parts) or "#")


def gaussian_route_text(payload: Mapping[str, Any]) -> str | None:
    """Read Gaussian route text without reinterpreting other programs' keywords."""
    software = str(payload.get("qm_software") or "").strip().lower()
    keywords = payload.get("keywords")
    if not isinstance(keywords, str) or not keywords.strip():
        return None
    if software == "gaussian" or (not software and keywords.lstrip().startswith("#")):
        return keywords
    return None


def _writer_molecule_block(raw: str, route: GJFRouteSection) -> GJFMoleculeSpecifications:
    """A checkpoint job can supply just the Gaussian state line."""
    from molop.io.logic.gaussian.input.GaussianInputParsing import parse_gjf_molecule_specifications

    geom = route.effective_semantic.geom_options
    # The checkpoint parser only consumes the state line. Never let that
    # hide additional coordinates or a malformed second line.
    state_only = (geom.check or geom.checkpoint) and sum(
        bool(line.partition("!")[0].strip()) for line in raw.splitlines()
    ) == 1
    return parse_gjf_molecule_specifications(
        raw, coordinate_units=route.coordinate_units, checkpoint=state_only
    )


def adapt_gjf_writer_payload(
    data: Mapping[str, Any],
    *,
    geometry_edits: Mapping[str, Any] | None = None,
    defer_render: bool = False,
) -> dict[str, Any]:
    payload = dict(data)
    keywords = gaussian_route_text(payload)

    link0_commands = payload.get("link0_commands")
    if link0_commands is not None:
        payload["link0_commands"] = GJFLink0Commands.from_writer_value(link0_commands)
    elif keywords or str(payload.get("qm_software") or "").strip().lower() == "gaussian":
        resources_raw = payload.get("resources_raw")
        if isinstance(resources_raw, str) and resources_raw.strip():
            payload["link0_commands"] = GJFLink0Commands.from_str(resources_raw)

    route_section = payload.get("route_section")
    if isinstance(route_section, str):
        payload["route_section"] = GJFRouteSection.from_str(route_section.strip() or "#")
    elif route_section is None and keywords:
        route = GJFRouteSection.from_str(keywords)
        if payload.get("atoms") and payload.get("molecule_specifications") is None:
            route = _route_for_explicit_geometry(route)
            if (
                payload.get("gaussian_connectivity") is None
                and not payload.get("additional_sections")
                and not payload.get("parsed_additional_sections")
            ):
                # A log may echo the input route but omit the original bond table.
                route = route.with_connectivity(False)
        payload["route_section"] = route
    elif route_section is None:
        # A file export always includes a route, even for the empty template.
        # Only a direct section preview may omit its molecule specification.
        payload["route_section"] = GJFRouteSection.from_str("#")
    elif isinstance(route_section, Mapping):
        route = GJFRouteSection.model_validate(route_section)
        if not route.route:
            route.route = "#"
        payload["route_section"] = route
    elif isinstance(route_section, GJFRouteSection) and not (
        route_section.route and route_section.route.startswith("#")
    ):
        # Validation supplies a missing route marker on the writer's own section.
        payload["route_section"] = route_section.model_copy(
            update={"route": route_section.route or "#"}
        )

    title_card = payload.get("title_card")
    if isinstance(title_card, str):
        payload["title_card"] = GJFTitleCard.from_str(title_card)
    elif isinstance(title_card, GJFTitleCard):
        # The nested model validator cleans edited text in place.
        payload["title_card"] = title_card.model_copy()

    molecule_specifications = payload.get("molecule_specifications")
    if isinstance(molecule_specifications, str):
        if molecule_specifications.strip():
            section = payload.get("route_section")
            payload["molecule_specifications"] = _writer_molecule_block(
                molecule_specifications,
                section if isinstance(section, GJFRouteSection) else GJFRouteSection(),
            )
        else:
            payload.pop("molecule_specifications", None)

    if (
        payload.get("molecule_specifications") is None
        and (not payload.get("atoms") or payload.get("coords") is None)
        and payload.get("charge") is not None
        and payload.get("multiplicity") is not None
    ):
        # Geom=Check still writes the charge and spin even without a coordinate table.
        payload["molecule_specifications"] = GJFMoleculeSpecifications(
            total_charge=payload["charge"], spin_multiplicity=payload["multiplicity"]
        )
    if geometry_edits and (specifications := payload.get("molecule_specifications")) is not None:
        model = GJFMoleculeSpecifications.model_validate(specifications)
        if model is specifications:
            model = model.model_copy(deep=not defer_render and "coords" in geometry_edits)
        _apply_gjf_geometry_edits(model, geometry_edits, defer_render=defer_render)
        payload["molecule_specifications"] = model
    if (
        defer_render
        and payload.get("molecule_specifications") is not None
        and not (geometry_edits and "coords" in geometry_edits)
    ):
        # A native block owns its geometry unless the common positions changed.
        payload.pop("atoms", None)
        payload.pop("coords", None)
    return payload


@dataclass(frozen=True, slots=True)
class GJFRenderParts:
    link0_commands: GJFLink0Commands
    route_section: GJFRouteSection
    title_card: GJFTitleCard
    molecule_specifications: GJFMoleculeSpecifications


def resolve_gjf_render_parts(
    *,
    link0_commands: str | GJFLink0Commands | dict[str, str | None] | None,
    route_section: str | GJFRouteSection | None,
    title_card: str | GJFTitleCard | None,
    molecule_specifications: str | GJFMoleculeSpecifications | None,
    fallback_link0_commands: GJFLink0Commands,
    fallback_route_section: GJFRouteSection,
    fallback_title_card: GJFTitleCard,
    fallback_molecule_specifications: GJFMoleculeSpecifications,
) -> GJFRenderParts:
    link0_commands_to_use = (
        fallback_link0_commands
        if link0_commands is None
        else GJFLink0Commands.from_writer_value(link0_commands)
    )

    if isinstance(route_section, str):
        route_section_to_use = GJFRouteSection.from_str(route_section)
    elif isinstance(route_section, GJFRouteSection):
        route_section_to_use = route_section
    elif route_section is None:
        route_section_to_use = fallback_route_section
    else:
        raise ValueError(f"Invalid type for route_section: {type(route_section)}")

    if isinstance(title_card, str):
        title_card_to_use = GJFTitleCard.from_str(title_card)
    elif isinstance(title_card, GJFTitleCard):
        title_card_to_use = title_card
    elif title_card is None:
        title_card_to_use = fallback_title_card
    else:
        raise ValueError(f"Invalid type for title_card: {type(title_card)}")

    if isinstance(molecule_specifications, str):
        molecule_specifications_to_use = _writer_molecule_block(
            molecule_specifications, route_section_to_use
        )
    elif isinstance(molecule_specifications, GJFMoleculeSpecifications):
        molecule_specifications_to_use = molecule_specifications
    elif molecule_specifications is None:
        molecule_specifications_to_use = fallback_molecule_specifications
    else:
        raise ValueError(
            f"Invalid type for molecule_specifications: {type(molecule_specifications)}"
        )

    if molecule_specifications is not None and any(
        fragment.atom_specifications
        for fragment in molecule_specifications_to_use.molecule_fragments
    ):
        # A saved checkpoint directive would discard the replacement geometry.
        if route_section is None:
            route_section_to_use = _route_for_explicit_geometry(route_section_to_use)
        elif route_section_to_use.effective_semantic.checkpoint_geometry_mode:
            raise ValueError(
                "Cannot combine explicit molecular coordinates with a checkpoint geometry route"
            )

    return GJFRenderParts(
        link0_commands=link0_commands_to_use,
        route_section=route_section_to_use,
        title_card=title_card_to_use,
        molecule_specifications=molecule_specifications_to_use,
    )


class GJFSectionParsingDiagnostic(BaseDataClassWithUnit):
    section_type: str = Field(description="Detected additional section type")
    message: str = Field(description="Diagnostic message")
    section_index: int = Field(description="0-based additional section index")


class GJFGICOption(BaseDataClassWithUnit):
    raw: str = Field(description="Raw option token")
    key: str = Field(description="Normalized option key")
    value: str | None = Field(default=None, description="Optional option value")
    is_flag: bool = Field(default=True, description="Whether the option is a bare flag")


class GJFGICLine(BaseDataClassWithUnit):
    raw_line: str = Field(description="Original GIC line")
    label: str | None = Field(default=None, description="Optional coordinate label")
    label_options: list[str] = Field(default_factory=list, description="Label options")
    expression: str = Field(default="", description="Raw GIC expression")
    is_standalone_option: bool = Field(default=False, description="Standalone global option")
    expression_kind: str = Field(default="raw", description="Parsed expression kind")
    function_name: str | None = Field(default=None, description="Function-like expression name")
    function_args: list[str] = Field(
        default_factory=list, description="Function-like expression args"
    )
    standalone_keyword: str | None = Field(default=None, description="Standalone option keyword")
    standalone_args: list[str] = Field(default_factory=list, description="Standalone option args")
    parsed_label_options: list[GJFGICOption] = Field(
        default_factory=list, description="Structured label options"
    )
    standalone_action: str | None = Field(default=None, description="Normalized standalone action")
    standalone_target: str | None = Field(default=None, description="Standalone target identifier")
    normalized_state: str | None = Field(default=None, description="Normalized semantic state")
    option_values: dict[str, str] = Field(
        default_factory=dict, description="Normalized key/value options"
    )

    @classmethod
    def from_str(cls, data: str) -> GJFGICLine:
        from molop.io.logic.gaussian.input.GaussianInputParsing import parse_gjf_gic_line

        return parse_gjf_gic_line(data)

    def _render(self, **kwargs) -> str:
        _ = kwargs
        if self.is_standalone_option:
            tokens = []
            if self.standalone_keyword:
                tokens.append(self.standalone_keyword)
            tokens.extend(self.standalone_args)
            return " ".join(tokens) if tokens else self.expression

        if self.function_name is not None:
            expression = f"{self.function_name}({', '.join(self.function_args)})"
        else:
            expression = self.expression

        if self.label is None:
            return expression

        option_tokens = [opt.raw for opt in self.parsed_label_options] or self.label_options
        if option_tokens:
            return f"{self.label}({', '.join(option_tokens)})={expression}"
        return f"{self.label}={expression}"


class GJFGICSection(BaseDataClassWithUnit):
    section_type: Literal["gic"] = Field(default="gic", description="Additional section type")
    raw: str = Field(description="Raw GIC section")
    lines: list[GJFGICLine] = Field(default_factory=list, description="Parsed GIC lines")

    @classmethod
    def from_str(cls, data: str) -> GJFGICSection:
        from molop.io.logic.gaussian.input.GaussianInputParsing import parse_gjf_gic_section

        return parse_gjf_gic_section(data)

    def _render(self, **kwargs) -> str:
        if self.lines:
            return "\n".join(line._render(**kwargs) for line in self.lines)
        _ = kwargs
        return self.raw


class GJFModRedundantLine(BaseDataClassWithUnit):
    raw_line: str = Field(description="Original ModRedundant line")
    coordinate_type: str | None = Field(default=None, description="Coordinate descriptor")
    atom_refs: list[str] = Field(default_factory=list, description="Atom references")
    action: str | None = Field(default=None, description="ModRedundant action")
    parameters: list[str] = Field(default_factory=list, description="Remaining parameters")

    @classmethod
    def from_str(cls, data: str) -> GJFModRedundantLine:
        from molop.io.logic.gaussian.input.GaussianInputParsing import (
            parse_gjf_modredundant_line,
        )

        return parse_gjf_modredundant_line(data)

    def _render(self, **kwargs) -> str:
        _ = kwargs
        tokens = []
        if self.coordinate_type is not None:
            tokens.append(self.coordinate_type)
        tokens.extend(self.atom_refs)
        if self.action is not None:
            tokens.append(self.action)
        tokens.extend(self.parameters)
        return " ".join(tokens) if tokens else self.raw_line


class GJFModRedundantSection(BaseDataClassWithUnit):
    section_type: Literal["modredundant"] = Field(
        default="modredundant", description="Additional section type"
    )
    raw: str = Field(description="Raw ModRedundant section")
    lines: list[GJFModRedundantLine] = Field(
        default_factory=list, description="Parsed ModRedundant lines"
    )

    @classmethod
    def from_str(cls, data: str) -> GJFModRedundantSection:
        from molop.io.logic.gaussian.input.GaussianInputParsing import (
            parse_gjf_modredundant_section,
        )

        return parse_gjf_modredundant_section(data)

    def _render(self, **kwargs) -> str:
        if self.lines:
            return "\n".join(line._render(**kwargs) for line in self.lines)
        _ = kwargs
        return self.raw


class GJFUnknownSection(BaseDataClassWithUnit):
    section_type: Literal["unknown", "connectivity"] = Field(
        default="unknown", description="Additional section type"
    )
    raw: str = Field(description="Raw section text")

    @classmethod
    def from_str(cls, data: str) -> GJFUnknownSection:
        return cls(raw=data)

    def _render(self, **kwargs) -> str:
        _ = kwargs
        return self.raw


def check_gjf_connectivity_section(
    raw: str | None, parsed: Sequence[Any] | None, atoms: Sequence[int]
) -> bool:
    """Validate an existing table before considering graph reconstruction."""
    from molop.io.logic.gaussian.input.GaussianInputParsing import (
        find_gjf_connectivity,
        parse_gjf_connectivity,
        split_gjf_additional_sections,
    )

    sections = (
        split_gjf_additional_sections(raw)
        if raw is not None
        else [getattr(section, "raw", "") for section in parsed or ()]
    )
    index = find_gjf_connectivity(sections)
    if index is None:
        return False
    parse_gjf_connectivity(sections[index], atoms)
    return True


class GJFNBOSection(BaseDataClassWithUnit):
    section_type: Literal["nbo"] = Field(default="nbo", description="Additional section type")
    raw: str = Field(description="Raw NBO section")
    header: str = Field(default="$nbo", description="NBO section header")
    commands: list[str] = Field(default_factory=list, description="NBO command lines")
    footer: str = Field(default="$end", description="NBO section footer")

    @classmethod
    def from_str(cls, data: str) -> GJFNBOSection:
        from molop.io.logic.gaussian.input.GaussianInputParsing import parse_gjf_nbo_section

        return parse_gjf_nbo_section(data)

    def _render(self, **kwargs) -> str:
        _ = kwargs
        parts = [self.header]
        parts.extend(self.commands)
        parts.append(self.footer)
        return "\n".join(parts)
