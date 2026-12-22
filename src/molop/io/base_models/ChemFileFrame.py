"""
Author: TMJ
Date: 2025-07-28 18:43:45
LastEditors: TMJ
LastEditTime: 2026-08-30 23:26:00
Description: 请填写简介
"""

from __future__ import annotations

import os
from collections.abc import Iterator, Sequence
from pathlib import Path
from typing import Any, ClassVar, Generic, Literal, Protocol, TypeVar

import numpy as np
import numpy.typing as npt
from pint._typing import UnitLike
from pint.facets.plain import PlainQuantity
from pydantic import Field, PrivateAttr, computed_field, model_validator
from rdkit import Chem
from rdkit.Chem import rdChemReactions
from typing_extensions import Self

from molop.config import molopconfig, moloplogger
from molop.io._output_paths import check_model_output_paths, write_rendered_files
from molop.io.base_models.data_classes.thermochemistry import RotationalConstants
from molop.io.base_models.data_classes.vibrations import compatible_mode_count
from molop.io.base_models.DataClasses import (
    NMR,
    BondOrders,
    ChargeSpinPopulations,
    Comment,
    CommentContainer,
    ElectronicStates,
    Energies,
    ExcitedStateRequest,
    GeometryOptimizationStatus,
    ImplicitSolvation,
    MolecularOrbitals,
    MultireferenceRequest,
    MultireferenceResult,
    PathPoint,
    Polarizability,
    QMModelChemistry,
    QMResourceRequest,
    QMTaskRequest,
    ScalarGrid,
    SinglePointProperties,
    Status,
    ThermalInformations,
    TotalSpin,
    Vibration,
    Vibrations,
    Wavefunction,
)
from molop.io.base_models.Molecule import Molecule, reconstruct_topologies_batch
from molop.io.base_models.source import (
    ParseCompleteness,
    ParseDiagnostic,
    ParsePresence,
    SidecarSource,
    SourceSpan,
)
from molop.io.base_models.summary import SummaryDict, summary_column, summary_item
from molop.io.base_models.timing import WallTimeAliasMixin, resolve_wall_time
from molop.structure.serialization import create_bond_double_property_list, rdmol_to_xyz, sdf_block
from molop.structure.ts_analysis import (
    VibrationSamplingMethod,
    generate_vibration_geometries,
    infer_additional_ts_endpoints,
    infer_possible_ts_endpoints,
    resample_ts_endpoint_side,
)
from molop.structure.ts_analysis import (
    bond_change_pairs as _bond_change_pairs,
)
from molop.structure.ts_export import endpoint_paths, export_ts_endpoints
from molop.structure.validation import check_crowding
from molop.unit import atom_ureg
from molop.utils.progressbar import NativeReconstructionConcurrencyError
from molop.utils.types import OMol, PintArrayN, PintArrayNx3, PintSquareMatrix, RdMol
from molop.visualization.animation import (
    AnimationFormat,
    render_molecule_animation,
    render_vibration_animation,
    vibration_animation_legends,
)


class _HasCoords(Protocol):
    frame_id: int
    atoms: list[int]

    @property
    def atom_symbols(self) -> list[str]: ...

    coords: PintArrayNx3
    charge: int
    multiplicity: int
    _default_units: dict[str, UnitLike]

    @property
    def rdmol(self) -> RdMol | None: ...

    @property
    def omol(self) -> OMol | None: ...

    def to_SMILES(self) -> str: ...

    def to_canonical_SMILES(self) -> str: ...


class _HasKeywords(_HasCoords):
    keywords: str
    basis_set: str
    functional: str
    method: str


class _HasVibrations(_HasKeywords):
    vibrations: Vibrations | None


def _legacy_method_from_model_chemistry(model: QMModelChemistry) -> str:
    if model.method_family:
        if model.method:
            if model.method.lower() == model.method_family.lower():
                return model.method_family
            if model.method_family.upper() == "DFT":
                return "DFT"
            return model.method
        return model.method_family
    if model.functional:
        return "DFT"
    if model.method:
        return model.method
    return ""


def _canonical_smiles_from_rdmol(rdmol: RdMol | None) -> str:
    if rdmol is None:
        return ""
    smiles = Chem.MolToSmiles(rdmol)
    if not smiles:
        return ""
    try:
        return Chem.CanonSmiles(smiles)
    except Exception:
        return smiles


def _mapped_rdmol_from_rdmol(rdmol: RdMol) -> RdMol:
    """Copy an RDKit molecule and assign source-order atom maps."""

    mapped = Chem.Mol(rdmol)
    for atom_index, atom in enumerate(mapped.GetAtoms(), start=1):
        atom.SetAtomMapNum(atom_index)
    return mapped


def _method_family_allows_functional(method_family: str | None) -> bool:
    if method_family is None:
        return False
    normalized = method_family.upper().replace("_", "-").replace(" ", "-")
    return normalized in {"DFT", "DOUBLE-HYBRID", "DOUBLE-HYBRID-DFT"}


def _legacy_functional_can_backfill(
    model: QMModelChemistry,
    legacy_method: str,
) -> bool:
    if _method_family_allows_functional(model.method_family):
        return True
    if model.method_family is not None:
        return False
    return _method_family_allows_functional(legacy_method)


def _backfill_common_qm_containers_from_legacy(target: Any) -> None:
    model = target.model_chemistry
    legacy_method = getattr(target, "method", "")
    legacy_functional = getattr(target, "functional", "")
    legacy_basis_set = getattr(target, "basis_set", "")
    legacy_keywords = getattr(target, "keywords", "")

    if legacy_method:
        if model.method is None:
            model.method = legacy_method
        if model.method_family is None and legacy_method.upper() in {
            "DFT",
            "HF",
            "MP2",
            "CCSD",
        }:
            model.method_family = legacy_method.upper()
    if (
        legacy_functional
        and model.functional is None
        and _legacy_functional_can_backfill(model, legacy_method)
    ):
        model.functional = legacy_functional
    if legacy_basis_set and model.basis_set is None:
        model.basis_set = legacy_basis_set
    if legacy_keywords and not model.raw_keywords:
        model.raw_keywords = legacy_keywords

    auxiliary_basis_set = getattr(target, "auxiliary_basis_set", "")
    if auxiliary_basis_set and model.auxiliary_basis_set is None:
        model.auxiliary_basis_set = auxiliary_basis_set

    dispersion_correction = getattr(target, "dispersion_correction", "")
    if dispersion_correction and model.dispersion_correction is None:
        model.dispersion_correction = dispersion_correction

    resource = target.resource_request
    if getattr(target, "request_num_cpu", None) is not None and resource.num_cpu is None:
        resource.num_cpu = target.request_num_cpu
    if getattr(target, "request_memory", None) is not None and resource.memory is None:
        resource.memory = target.request_memory
    resources_raw = getattr(target, "resources_raw", "")
    if resources_raw and not resource.raw:
        resource.raw = resources_raw


def _project_common_qm_fields(target: Any) -> None:
    model = target.model_chemistry
    # Structured containers are authoritative, including their explicit empty
    # values.  Assigning an empty raw field clears a stale compatibility value
    # instead of leaving two conflicting representations behind.
    target.keywords = model.raw_keywords or ""
    target.method = _legacy_method_from_model_chemistry(model)
    target.functional = model.functional or ""
    target.basis_set = model.basis_set or ""

    if hasattr(target, "auxiliary_basis_set"):
        target.auxiliary_basis_set = model.auxiliary_basis_set or ""
    if hasattr(target, "dispersion_correction"):
        target.dispersion_correction = model.dispersion_correction or ""

    resource = target.resource_request
    target.request_num_cpu = resource.num_cpu
    target.request_memory = resource.memory
    target.resources_raw = resource.raw or ""


ChemFileFrame = TypeVar("ChemFileFrame", bound="BaseChemFileFrame")


class BaseChemFileFrame(Molecule, Generic[ChemFileFrame]):
    frame_id: int = Field(default=0, description="Frame ID")
    frame_content: str = Field(default="", repr=False, exclude=True)
    comments: CommentContainer = Field(
        default_factory=CommentContainer,
        description="Frame-level comments and annotations",
    )
    source_span: SourceSpan | None = Field(
        default=None,
        description="Optional half-open source byte, character, and line offsets",
        exclude_if=lambda value: value is None,
    )
    source_block_sha256: str | None = Field(
        default=None,
        pattern=r"^[0-9a-f]{64}$",
        description="Optional SHA-256 digest of the source block",
        exclude_if=lambda value: value is None,
    )
    segment_index: int | None = Field(
        default=None,
        ge=0,
        exclude_if=lambda value: value is None,
    )
    segment_frame_index: int | None = Field(
        default=None,
        ge=0,
        exclude_if=lambda value: value is None,
    )
    file_frame_index: int | None = Field(
        default=None,
        ge=0,
        description="Stable frame ordinal in the complete located source artifact",
        exclude_if=lambda value: value is None,
    )
    parse_presence: dict[str, ParsePresence] = Field(
        default_factory=dict,
        description="Presence state for optional scientific fields assessed during parsing",
        exclude_if=lambda value: len(value) == 0,
    )
    parse_diagnostics: list[ParseDiagnostic] = Field(
        default_factory=list,
        description="Structured frame-scoped parser diagnostics",
        exclude_if=lambda value: len(value) == 0,
    )
    parse_completeness: ParseCompleteness = Field(
        default=ParseCompleteness.NOT_ASSESSED,
        description="Completeness of the requested scientific parsing work for this frame",
        exclude_if=lambda value: value is ParseCompleteness.NOT_ASSESSED,
    )
    _frame_type: str = PrivateAttr(default="")
    _source_frame_index: int | None = PrivateAttr(default=None)
    _source_segment_index: int | None = PrivateAttr(default=None)
    _next_frame: ChemFileFrame | None = PrivateAttr(default=None)
    _prev_frame: ChemFileFrame | None = PrivateAttr(default=None)
    _attached_to_file: bool = PrivateAttr(default=False)

    @property
    def next(self) -> ChemFileFrame | None:
        return self._next_frame

    @property
    def prev(self) -> ChemFileFrame | None:
        return self._prev_frame

    def __getstate__(self) -> dict[str, Any]:
        """Exclude derived frame links from serialization recursion."""

        state = super().__getstate__()
        private = state.get("__pydantic_private__")
        if isinstance(private, dict):
            private = dict(private)
            private.pop("_next_frame", None)
            private.pop("_prev_frame", None)
            private.pop("_attached_to_file", None)
            state["__pydantic_private__"] = private
        return state

    def __setstate__(self, state: dict[str, Any]) -> None:
        super().__setstate__(state)
        self._prev_frame = None
        self._next_frame = None
        self._attached_to_file = False

    @property
    def is_error(self) -> bool | None:
        """
        Abstrcact method to check if the current frame is an error.
        The details are implemented in the derived classes.
        """

    @property
    def is_normal(self) -> bool | None: ...

    @property
    def is_TS(self) -> bool | None:
        """
        Check if the molecule is a TS. Can not check if the molecule
        is a TS without frequency information. Thus this function returns False.
        """

    @property
    def is_optimized(self) -> bool | None:
        """
        Check if the molecule is optimized.
        """

    def to_summary_dict(self, brief: bool = True, **kwargs) -> SummaryDict:
        return {
            **super().to_summary_dict(brief=brief, **kwargs),
            summary_column("General", "FrameID"): self.frame_id,
        }

    def log_with_file_info(self, content: str, level: str = "info"):
        if file_name := getattr(self, "filename", None):
            getattr(moloplogger, level)(f"{file_name} - Frame {self.frame_id}: {content}")

    def release_frame_content(self) -> None:
        self.frame_content = ""

    def iter_comments(self) -> Iterator[Comment]:
        """Iterate frame-level comments through the common interface."""

        yield from self.comments


class BaseCoordsFrame(BaseChemFileFrame[ChemFileFrame]):
    coordinate_source: str | None = Field(default=None, exclude_if=lambda value: value is None)
    coordinate_provenance: str | None = Field(
        default=None,
        exclude_if=lambda value: value is None,
    )
    coordinate_decimal_places: int | None = Field(
        default=None,
        ge=0,
        le=18,
        exclude_if=lambda value: value is None,
    )


class BaseQMInputFrame(BaseCoordsFrame[ChemFileFrame]):
    """Frame type for *QM input* files that contain coordinates + input metadata.

    This sits conceptually between `BaseCoordsFrame` and `BaseCalcFrame`:
    - Has coordinates (like coords formats)
    - Carries lightweight method/keyword/resource metadata (like QM calculations)
    - Does NOT imply that QM output properties (energies/forces/vibrations/...) exist
    """

    # Keep the original projection separate from topology cache invalidation.
    # A writer must preserve edits to the structured input when the common
    # fields have not changed, and honor overrides made after parsing.
    _input_projection: tuple[Any, ...] | None = PrivateAttr(default=None)

    def _remember_input_projection(self) -> None:
        self._input_projection = self._structure_state()[0]

    def _input_geometry_edits(self) -> dict[str, Any]:
        if self._input_projection is None:
            return {}
        return self._geometry_edits(self._input_projection, self._structure_state()[0])

    # QM software
    qm_software: str = Field(
        default="",
        description="QM software used for this input (e.g., gaussian/orca)",
    )
    qm_software_version: str = Field(
        default="",
        description="QM software version (if known)",
    )

    # QM input parameters
    keywords: str = Field(
        default="",
        description="Input keywords / route section (raw or normalized)",
    )
    method: str = Field(
        default="",
        description="QM method (best-effort, may be empty for raw-only inputs)",
    )
    basis_set: str = Field(
        default="",
        description="Basis set (best-effort, may be empty for raw-only inputs)",
    )
    functional: str = Field(
        default="",
        description="Functional (best-effort, may be empty for raw-only inputs)",
    )
    model_chemistry: QMModelChemistry = Field(
        default_factory=QMModelChemistry,
        description="Structured model chemistry information",
    )
    task_requests: list[QMTaskRequest] = Field(
        default_factory=list,
        description="Structured calculation task requests",
    )
    excited_state_requests: list[ExcitedStateRequest] = Field(
        default_factory=list,
        description="Structured excited-state task requests",
    )
    multireference_requests: list[MultireferenceRequest] = Field(
        default_factory=list,
        description="Structured multi-reference task requests",
    )

    # Resources
    resources_raw: str = Field(
        default="",
        description="Raw resource directives from the input (preservation-only)",
    )
    request_num_cpu: int | None = Field(
        default=None,
        description="Number of CPUs requested for the QM calculation",
    )
    request_memory: PlainQuantity | None = Field(
        default=None,
        description="Total memory requested for the job, projected from resource_request.memory",
    )
    resource_request: QMResourceRequest = Field(
        default_factory=QMResourceRequest,
        description="Structured resource request",
    )

    def backfill_common_qm_containers_from_legacy(self) -> None:
        """Fill structured QM containers from legacy flat fields when they are empty."""
        _backfill_common_qm_containers_from_legacy(self)

    def project_common_qm_fields(self) -> None:
        """Project authoritative structured QM containers onto legacy flat fields."""
        _project_common_qm_fields(self)

    def refresh_common_qm_containers(self) -> None:
        """Backfill compatibility data, then restore its authoritative projection.

        This method remains for older callers that used ``refresh`` as a
        synchronization point.  New parser code should write structured
        containers directly and call :meth:`project_common_qm_fields`.
        Compatibility fields are never treated as an overwrite of populated
        structured semantics here.
        """
        self.backfill_common_qm_containers_from_legacy()
        self.project_common_qm_fields()


class BaseCalcFrame(WallTimeAliasMixin, BaseQMInputFrame[ChemFileFrame]):
    default_units: ClassVar[dict[str, UnitLike]] = {
        "coords": atom_ureg.angstrom,
        "forces": atom_ureg.Unit("hartree / bohr"),
        "rotation_constants": atom_ureg.Unit("gigahertz"),
        "running_time": atom_ureg.Unit("second"),
        "cpu_time": atom_ureg.second,
        "wall_time": atom_ureg.second,
        "temperature": atom_ureg.Unit("K"),
        "electron_temperature": atom_ureg.Unit("K"),
        "atomic_masses": atom_ureg.amu,
    }
    # Note: QM input metadata (keywords/method/basis_set/functional/resources_raw)
    # lives on BaseQMInputFrame.
    # solvation
    solvent: ImplicitSolvation | None = Field(
        default=None,
        description="Solvent used in the QM calculation",
    )
    # physical settings
    temperature: PlainQuantity | None = Field(
        default=None,
        description="Temperature used in the QM calculation, unit is `K`",
    )
    pressure: PlainQuantity | None = Field(
        default=None,
        description="Pressure used in the QM calculation, unit is `atm`",
    )
    atomic_masses: PintArrayN | None = Field(
        default=None,
        description="Per-atom masses used by the calculation, unit is `amu`, in source atom order",
        exclude_if=lambda value: value is None,
    )
    atomic_masses_source: str | None = Field(
        default=None,
        description="Source record used to obtain `atomic_masses`",
        exclude_if=lambda value: value is None,
    )
    # QM properties
    forces: PintArrayNx3 | None = Field(
        default=None,
        description="Forces of each atom, unit is `hartree/bohr`.\n"
        "In Gaussian, the extracted forces data are all calculated using the "
        "input coordinates as a reference.",
    )
    hessian: PintSquareMatrix | None = Field(
        default=None,
        description="Hessian matrix of the QM calculation, unit is `hartree/bohr^2`.\n"
        "In Gaussian, the extracted hessian data are all calculated using the "
        "input coordinates as a reference.",
    )
    forces_axis_order: tuple[Literal["atom"], Literal["cartesian"]] | None = Field(
        default=None,
        description="Axis order of forces, with Cartesian components ordered x, y, z",
        exclude_if=lambda value: value is None,
    )
    forces_atom_order: Literal["source"] | None = Field(
        default=None,
        description="Atom ordering used by forces",
        exclude_if=lambda value: value is None,
    )
    forces_orientation: Literal["input", "standard", "source", "unknown"] | None = Field(
        default=None,
        description="Cartesian orientation used by forces",
        exclude_if=lambda value: value is None,
    )
    hessian_axis_order: tuple[Literal["atom_cartesian"], Literal["atom_cartesian"]] | None = Field(
        default=None,
        description="Axis order of the flattened atom-major Cartesian Hessian",
        exclude_if=lambda value: value is None,
    )
    hessian_atom_order: Literal["source"] | None = Field(
        default=None,
        description="Atom ordering used by the Hessian",
        exclude_if=lambda value: value is None,
    )
    hessian_orientation: Literal["input", "standard", "source", "unknown"] | None = Field(
        default=None,
        description="Cartesian orientation used by the Hessian",
        exclude_if=lambda value: value is None,
    )
    rotation_constants: RotationalConstants | None = Field(
        default=np.array([]) * atom_ureg.gigahertz,
        description="Rotational constants, unit is `gigahertz`",
    )
    energies: Energies | None = Field(
        default=None,
        description="Energies",
    )
    thermal_informations: ThermalInformations | None = Field(
        default=None,
        description="Thermal Energies",
    )
    thermal_variants: list[ThermalInformations] = Field(
        default_factory=list,
        description="Additional reported thermal models or conditions in source order",
        exclude_if=lambda variants: not variants,
    )
    molecular_orbitals: MolecularOrbitals | None = Field(
        default=None,
        description="Molecular Orbitals",
    )
    sidecar_sources: list[SidecarSource] = Field(
        default_factory=list,
        exclude_if=lambda sources: not sources,
        description="Companion files read for this frame, in merge order",
    )
    wavefunction: Wavefunction | None = Field(
        default=None,
        description="Gaussian basis and orbital coefficients in source order",
        exclude_if=lambda value: value is None,
    )
    grid: ScalarGrid | None = Field(
        default=None,
        description="Sampled real-space scalar field in the indicated molecular orientation",
        exclude_if=lambda value: value is None,
    )
    vibrations: Vibrations | None = Field(default=None, description="vibrations")
    charge_spin_populations: ChargeSpinPopulations | None = Field(
        default=None, description="Charge and spin populations"
    )
    polarizability: Polarizability | None = Field(
        default=None,
        description="Polarizability of the molecule.\n"
        "In Gaussian, the extracted polarization-related data are all calculated using the "
        "input coordinates as a reference.",
    )
    nmr: NMR | None = Field(default=None, description="NMR shielding and coupling properties")
    bond_orders: BondOrders | None = Field(default=None, description="Bond orders of the molecule")
    total_spin: TotalSpin | None = Field(default=None, description="Total spin of the molecule")
    single_point_properties: SinglePointProperties | None = Field(
        default=None,
        description="Single point properties of the molecule",
    )
    electronic_states: ElectronicStates | None = Field(
        default=None,
        description="Electronic-state resolved properties",
    )
    path_point: PathPoint | None = Field(
        default=None,
        exclude_if=lambda point: point is None,
        description="Accepted IRC step or reported PES scan point for this geometry",
    )
    multireference_result: MultireferenceResult | None = Field(
        default=None,
        description="Multi-reference calculation results",
    )
    status: Status | None = Field(default=None, description="Status of the frame")
    geometry_optimization_status: GeometryOptimizationStatus | None = Field(
        default=None,
        description="Geometry optimization status",
    )
    running_time: PlainQuantity | None = Field(
        default=None,
        description="Wall-clock duration, alias of wall_time, unit is `second`",
    )
    cpu_time: PlainQuantity | None = Field(
        default=None,
        description="CPU duration of the QM calculation, unit is `second`",
        exclude_if=lambda value: value is None,
    )
    cpu_time_source: Literal["observed", "estimated"] | None = Field(
        default=None,
        description="Whether CPU duration is observed or estimated",
        exclude_if=lambda value: value is None,
    )
    cpu_time_num_processes: int | None = Field(
        default=None,
        ge=1,
        description="Process count used to estimate CPU duration",
        exclude_if=lambda value: value is None,
    )
    wall_time: PlainQuantity | None = Field(
        default=None,
        description="Wall-clock duration of the QM calculation, unit is `second`",
        exclude_if=lambda value: value is None,
    )
    frame_role: str | None = Field(default=None, exclude_if=lambda value: value is None)
    force_source_field: str | None = Field(default=None, exclude_if=lambda value: value is None)
    force_transformation: str | None = Field(default=None, exclude_if=lambda value: value is None)

    def model_post_init(self, __context: Any) -> None:
        super().model_post_init(__context)
        # Resolve conflicting inputs before default unit conversion assigns either alias.
        self.wall_time = resolve_wall_time(self.running_time, self.wall_time)

    def _hessian_atom_count(self) -> int:
        """Number of source atoms on the Cartesian Hessian axes."""
        return len(self.atoms)

    @model_validator(mode="after")
    def validate_cartesian_array_conventions(self) -> Self:
        atom_count = len(self.atoms)
        if self.wavefunction is not None and len(self.wavefunction.nuclear_charges) != atom_count:
            raise ValueError("Wavefunction centers must match the frame atom count")
        if self.atomic_masses is not None:
            if tuple(self.atomic_masses.shape) != (atom_count,):
                raise ValueError("atomic_masses must have shape (N,) in source atom order")
        elif self.atomic_masses_source is not None:
            raise ValueError("atomic_masses_source requires atomic_masses")

        force_metadata = (
            self.forces_axis_order,
            self.forces_atom_order,
            self.forces_orientation,
        )
        if self.forces is None:
            if any(value is not None for value in force_metadata):
                raise ValueError("forces convention metadata require forces")
        else:
            if tuple(self.forces.shape) != (atom_count, 3):
                raise ValueError("forces must have shape (N, 3) in source atom order")
            self.forces_axis_order = self.forces_axis_order or ("atom", "cartesian")
            self.forces_atom_order = self.forces_atom_order or "source"
            self.forces_orientation = self.forces_orientation or "unknown"

        hessian_metadata = (
            self.hessian_axis_order,
            self.hessian_atom_order,
            self.hessian_orientation,
        )
        if self.hessian is None:
            if any(value is not None for value in hessian_metadata):
                raise ValueError("Hessian convention metadata require hessian")
        else:
            cartesian_size = self._hessian_atom_count() * 3
            if tuple(self.hessian.shape) != (cartesian_size, cartesian_size):
                raise ValueError("hessian must have shape (3N, 3N) in source atom order")
            self.hessian_axis_order = self.hessian_axis_order or (
                "atom_cartesian",
                "atom_cartesian",
            )
            self.hessian_atom_order = self.hessian_atom_order or "source"
            self.hessian_orientation = self.hessian_orientation or "unknown"

        if self.bond_orders is not None and atom_count:
            for name, record in self.bond_orders.bond_order_items():
                if record.values.shape != (atom_count, atom_count):
                    raise ValueError(f"Bond-order matrix {name!r} must match the frame atom count")

        if self.charge_spin_populations is not None and atom_count:
            for name, series in self.charge_spin_populations.population_items():
                if len(series.values) != atom_count:
                    raise ValueError(f"Population {name!r} must match the frame atom count")

        if self.single_point_properties is not None and atom_count:
            for name in self.single_point_properties.atomic_property_names:
                if len(getattr(self.single_point_properties, name)) != atom_count:
                    raise ValueError(f"Atomic property {name!r} must match the frame atom count")

        if (
            self.vibrations is not None
            and atom_count
            and any(mode.shape != (atom_count, 3) for mode in self.vibrations.vibration_modes)
        ):
            raise ValueError("vibration_modes must match the frame atom count")

        if self.nmr is not None:
            for shielding in self.nmr.shielding_tensors:
                if shielding.atom_index >= atom_count:
                    raise ValueError("NMR shielding atom index is outside the frame atom range")
                expected_symbol = self.atom_symbols[shielding.atom_index]
                if shielding.atom_symbol != expected_symbol:
                    raise ValueError(
                        "NMR shielding atom symbol does not match the frame source atom order"
                    )
            for atom_index in self.nmr.coupling_atom_indices:
                if atom_index < 0 or atom_index >= atom_count:
                    raise ValueError("NMR coupling atom index is outside the frame atom range")
            if atom_count and not self.nmr.coupling_atom_indices:
                for matrix in (
                    self.nmr.spin_spin_coupling_k,
                    self.nmr.spin_spin_coupling_j,
                    *self.nmr.spin_spin_coupling_k_components.values(),
                    *self.nmr.spin_spin_coupling_j_components.values(),
                ):
                    if matrix is not None and matrix.shape[0] != atom_count:
                        raise ValueError("NMR submatrices require explicit coupling_atom_indices")
        return self

    def qm_embedded_rdmol(
        self,
        embed_populations: bool = True,
        embed_bond_orders: bool = True,
        embed_nmr: bool = True,
    ) -> RdMol | None:
        """
        Store atom- and bond-resolved QM properties in an RDKit molecule.

        Follow the guide in https://greglandrum.github.io/rdkit-blog/posts/2025-07-24-writing-partial-charges-to-sd-files.html

        If `embed_populations` is True, this function will use all population properties in the `charge_spin_populations` field
        to generate the population embedded rdkit molecule object.
        If `embed_bond_orders` is True, this function will use all bond order properties in the `bond_orders` field
        to annotate existing chemical bonds. Nonbonded atom-pair values remain frame-level data;
        a numerical bond order does not create a chemical bond in the molecular graph.
        If `embed_nmr` is True, per-atom shielding scalars, principal values, and tensor components
        are embedded in ppm. Spin-spin coupling matrices remain frame-level atom-pair data.

        Parameters:
            embed_populations (bool): If True, embed the population properties. Defaults to True.
            embed_bond_orders (bool): If True, embed the bond order properties. Defaults to True.
            embed_nmr (bool): If True, embed per-atom NMR shielding properties. Defaults to True.

        Returns:
            Optional[RdMol]: The population embedded rdkit molecule object.

        Raises:
            ValueError: If source atom order cannot be verified for the requested properties.
        """
        graph = self._usable_rdmol()
        if graph is None:
            return None
        if self.source_to_topology_atom_permutation != list(range(len(self.atoms))) and (
            (embed_populations and self.charge_spin_populations)
            or (embed_bond_orders and self.bond_orders)
            or (embed_nmr and self.nmr is not None and self.nmr.shielding_tensors)
        ):
            raise ValueError("Embedding QM properties requires verified source atom order")
        rwmol = Chem.RWMol(graph)
        if embed_populations and self.charge_spin_populations is not None:
            for population, series in self.charge_spin_populations.population_items():
                for atom_idx, pop in enumerate(series.values):
                    rwmol.GetAtomWithIdx(atom_idx).SetDoubleProp(
                        f"{population}_by_{self.qm_software}".upper(), pop
                    )
                Chem.CreateAtomDoublePropertyList(
                    rwmol, f"{population}_by_{self.qm_software}".upper()
                )
        if embed_bond_orders and self.bond_orders is not None:
            for bond_order, record in self.bond_orders.bond_order_items():
                name = f"{bond_order}_by_{self.qm_software}".upper()
                for bond in rwmol.GetBonds():
                    val = float(record.values[bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()])
                    if np.isfinite(val):
                        bond.SetDoubleProp(name, val)
                    elif bond.HasProp(name):
                        bond.ClearProp(name)
                create_bond_double_property_list(rwmol, name)
        if embed_nmr and self.nmr is not None and self.nmr.shielding_tensors:
            software_label = self.qm_software or "UNKNOWN"
            property_suffix = f"BY_{software_label}".upper()
            numeric_property_names: set[str] = set()
            string_property_names: set[str] = set()
            tensor_labels = (
                ("XX", "XY", "XZ"),
                ("YX", "YY", "YZ"),
                ("ZX", "ZY", "ZZ"),
            )

            if self.nmr.gauge:
                rwmol.SetProp(f"NMR_GAUGE_{property_suffix}", self.nmr.gauge)

            for shielding in self.nmr.shielding_tensors:
                atom = rwmol.GetAtomWithIdx(shielding.atom_index)
                numeric_properties: dict[str, float] = {}
                if shielding.isotropic is not None:
                    numeric_properties["NMR_SHIELDING_ISOTROPIC_PPM"] = float(
                        shielding.isotropic.m_as("ppm")
                    )
                if shielding.anisotropy is not None:
                    numeric_properties["NMR_SHIELDING_ANISOTROPY_PPM"] = float(
                        shielding.anisotropy.m_as("ppm")
                    )
                if shielding.principal_values is not None:
                    for principal_index, value in enumerate(
                        shielding.principal_values.m_as("ppm"), start=1
                    ):
                        numeric_properties[
                            f"NMR_SHIELDING_PRINCIPAL_VALUE_{principal_index}_PPM"
                        ] = float(value)
                tensor = np.asarray(shielding.shielding_tensor.m_as("ppm"), dtype=float)
                for row_index, row_labels in enumerate(tensor_labels):
                    for column_index, component_label in enumerate(row_labels):
                        numeric_properties[f"NMR_SHIELDING_TENSOR_{component_label}_PPM"] = float(
                            tensor[row_index, column_index]
                        )

                for property_name, value in numeric_properties.items():
                    full_name = f"{property_name}_{property_suffix}"
                    atom.SetDoubleProp(full_name, value)
                    numeric_property_names.add(full_name)

                string_properties = {
                    "NMR_SHIELDING_ANISOTROPY_CONVENTION": shielding.anisotropy_convention,
                    "NMR_SHIELDING_ORIENTATION": shielding.orientation,
                }
                for property_name, value in string_properties.items():
                    if value is None:
                        continue
                    full_name = f"{property_name}_{property_suffix}"
                    atom.SetProp(full_name, value)
                    string_property_names.add(full_name)

            for property_name in sorted(numeric_property_names):
                Chem.CreateAtomDoublePropertyList(rwmol, property_name)
            for property_name in sorted(string_property_names):
                Chem.CreateAtomStringPropertyList(rwmol, property_name)
        return rwmol.GetMol()

    def to_population_embedded_SDF_block(
        self,
        embed_populations: bool = True,
        embed_bond_orders: bool = True,
        embed_nmr: bool = True,
    ) -> str:
        """
        Write the SDF block with population embedded properties.

        Follow the guide in https://greglandrum.github.io/rdkit-blog/posts/2025-07-24-writing-partial-charges-to-sd-files.html

        If `embed_populations` is True, this function will use all population properties in the `charge_spin_populations` field
        to generate the population embedded rdkit molecule object.
        If `embed_bond_orders` is True, this function will use all bond order properties in the `bond_orders` field
        to generate the bond order embedded rdkit molecule object.
        If `embed_nmr` is True, per-atom NMR shielding properties are included.

        Parameters:
            embed_populations (bool): If True, embed the population properties. Defaults to True.
            embed_bond_orders (bool): If True, embed the bond order properties. Defaults to True.
            embed_nmr (bool): If True, embed per-atom NMR shielding properties. Defaults to True.

        Returns:
            str: The SDF block with population embedded properties.
        """
        graph = self.qm_embedded_rdmol(embed_populations, embed_bond_orders, embed_nmr)
        if graph is None:
            return ""
        return sdf_block(graph, reconstructed=self.topology_reconstruction_status == "succeeded")

    def to_population_embedded_SDF_file(
        self,
        filepath: os.PathLike | str,
        embed_populations: bool = True,
        embed_bond_orders: bool = True,
        embed_nmr: bool = True,
    ):
        """
        Write the SDF block to a file with population embedded properties.

        Follow the guide in https://greglandrum.github.io/rdkit-blog/posts/2025-07-24-writing-partial-charges-to-sd-files.html

        Parameters:
            filepath (os.PathLike| str): The path to the output file.
            embed_populations (bool): If True, embed the population properties. Defaults to True.
            embed_bond_orders (bool): If True, embed the bond order properties. Defaults to True.
            embed_nmr (bool): If True, embed per-atom NMR shielding properties. Defaults to True.
        """
        check_model_output_paths(self, [filepath])
        block = self.to_population_embedded_SDF_block(
            embed_populations, embed_bond_orders, embed_nmr
        )
        if not block:
            raise ValueError("Cannot write an SDF without a molecular graph.")
        write_rendered_files([(Path(filepath), block.encode("utf-8"))])

    def vibrate(
        self,
        vibration_id: int | None = None,
        vibration: Vibration | None = None,
        *,
        ratio: float = 1.75,
        steps: int = 7,
    ) -> list[Molecule]:
        """
        Generate a list of base block parsers for vibration calculations.

        Parameters:
            vibration_id (Union[int, None]):
                The index of the vibration to be calculated. If not specified, the first vibration will be used.
            vibration (Union[Vibration, None]):
                The Vibration object to be calculated. If not specified, the first vibration will be used.
            ratio (float):
                The ratio to force the geometry to vibrate.
            steps (int):
                The number of steps to generate.

        Returns:
            List[BaseMolFrameParser]: A list of base block parsers for vibration calculations.
        """

        return generate_vibration_geometries(
            self,
            vibration_id=vibration_id,
            vibration=vibration,
            ratio=ratio,
            steps=steps,
            molecule_factory=Molecule.from_coords,
            crowding_checker=check_crowding,
        )

    def draw_vibration_animation(
        self,
        vibration_id: int | None = None,
        vibration: Vibration | None = None,
        *,
        ratio: float = 1.75,
        steps: int = 7,
        image_format: AnimationFormat = "gif",
        file_path: os.PathLike[str] | str | None = None,
        duration: int | Sequence[int] = 200,
        loop: int = 0,
        legends: Sequence[str | None] | None = None,
        **kwargs: Any,
    ) -> Any:
        """Render structures displaced along one normal mode as an animation."""
        if file_path is not None:
            check_model_output_paths(self, [file_path])
        return render_vibration_animation(
            self.vibrate,
            vibration_id=vibration_id,
            vibration=vibration,
            vibrations=self.vibrations,
            ratio=ratio,
            steps=steps,
            image_format=image_format,
            file_path=file_path,
            duration=duration,
            loop=loop,
            legends=legends,
            prewarm=(reconstruct_topologies_batch if molopconfig.prewarm_topologies else None),
            legend_builder=self._vibration_animation_legends,
            renderer=render_molecule_animation,
            **kwargs,
        )

    def _vibration_animation_legends(
        self,
        candidates: Sequence[Molecule],
        *,
        vibration_id: int | None,
        vibration: Vibration | None,
    ) -> list[str]:
        return vibration_animation_legends(
            candidates,
            vibration_id=vibration_id,
            vibration=vibration,
            vibrations=self.vibrations,
        )

    def get_QRC(self, ratio: float = 1.75, vibration_id: int | None = None) -> list[Molecule]:
        """Displace by minus and plus the given ratio along an imaginary mode.

        Without a zero-based index, the frame must have exactly one imaginary
        mode. Both endpoints must survive the crowding check.
        """
        if self.vibrations is None:
            raise ValueError("Must be an imaginary vibration")
        if vibration_id is None:
            indices = self.vibrations.imaginary_idxs
            if len(indices) != 1:
                raise ValueError("Expected one imaginary vibration or an explicit vibration_id")
            vibration_id = indices[0]
        if not self.vibrations[vibration_id].is_imaginary:
            raise ValueError("Must be an imaginary vibration")
        # vibrate normalizes the scale to float before sampling from +ratio
        # to -ratio. Negating an unsigned NumPy scalar first would wrap.
        ends = self.vibrate(vibration_id=vibration_id, ratio=ratio, steps=2)
        if len(ends) != 2 or np.array_equal(ends[0].coords.magnitude, ends[1].coords.magnitude):
            raise ValueError("QRC requires two distinct geometries that pass the crowding check")
        return ends[::-1]

    def ts_vibration(self, ratio: float = 1.75, steps: int = 7) -> list[Molecule]:
        """
        Generate a list of base block parsers for transition state vibration calculations.

        Parameters:
            ratio (float):
                The ratio to force the geometry to vibrate.
            steps (int):
                The number of steps to generate.

        Returns:
            List[BaseMolFrameParser]: A list of base block parsers for transition state vibration calculations.
        """
        return self.vibrate(vibration_id=self._ts_vibration_id(), ratio=ratio, steps=steps)

    def draw_ts_vibration_animation(
        self,
        *,
        ratio: float = 1.75,
        steps: int = 7,
        image_format: AnimationFormat = "gif",
        file_path: os.PathLike[str] | str | None = None,
        duration: int | Sequence[int] = 200,
        loop: int = 0,
        legends: Sequence[str | None] | None = None,
        **kwargs: Any,
    ) -> Any:
        """Render the unique imaginary mode of a transition-state frame."""

        return self.draw_vibration_animation(
            vibration_id=self._ts_vibration_id(),
            ratio=ratio,
            steps=steps,
            image_format=image_format,
            file_path=file_path,
            duration=duration,
            loop=loop,
            legends=legends,
            **kwargs,
        )

    def _ts_vibration_id(self) -> int:
        if not self.is_TS:
            raise ValueError("Must be a TS frame")
        assert self.vibrations is not None
        imaginary_idxs = self.vibrations.imaginary_idxs
        if len(imaginary_idxs) != 1:
            raise ValueError("A TS frame must have exactly one imaginary vibration")
        return imaginary_idxs[0]

    def possible_pre_post_ts(
        self,
        show_3D: bool = False,
        *,
        min_ratio: float = 0.6,
        max_ratio: float = 1.4,
        steps: int = 8,
        sampling_method: VibrationSamplingMethod = "harmonic_potential",
    ) -> tuple[Chem.rdchem.Mol, Chem.rdchem.Mol]:
        """Infer possible pre- and post-TS molecules from stable side topologies.

        Parameters:
            show_3D (bool):
                Whether to show 3D coordinates. Defaults to False.
            min_ratio (float):
                The smallest displacement amplitude to sample. Defaults to 0.6.
            max_ratio (float):
                The largest displacement amplitude to sample. Defaults to 1.4.
            steps (int):
                The number of amplitudes sampled on each side. Defaults to 8.
            sampling_method (VibrationSamplingMethod):
                Amplitude sampling strategy. ``"amplitude"`` spaces amplitudes
                linearly; ``"harmonic_potential"`` spaces the harmonic
                potential-energy magnitude linearly. Defaults to
                ``"harmonic_potential"``.

        Returns:
            Tuple[Chem.rdchem.Mol, Chem.rdchem.Mol]: A tuple containing the possible pre- and post-transition state molecules.
        """
        return infer_possible_ts_endpoints(
            self,
            show_3D=show_3D,
            min_ratio=min_ratio,
            max_ratio=max_ratio,
            steps=steps,
            sampling_method=sampling_method,
            vibration_runner=self.ts_vibration,
        )

    def _additional_pre_post_ts_side(
        self,
        *,
        side: str,
        direction: float,
        endpoint: RdMol,
        fixed_atom_indices: set[int],
        amplitudes: npt.NDArray[np.floating[Any]],
    ) -> RdMol | None:
        """Resample one mode direction while holding reaction-center atoms fixed."""
        return resample_ts_endpoint_side(
            self,
            side=side,
            direction=direction,
            endpoint=endpoint,
            fixed_atom_indices=fixed_atom_indices,
            amplitudes=amplitudes,
            vibration_id_resolver=self._ts_vibration_id,
            molecule_factory=Molecule.from_coords,
            crowding_checker=check_crowding,
        )

    def additional_pre_post_ts(
        self,
        pre_rdmol: RdMol,
        post_rdmol: RdMol,
        *,
        min_ratio: float = 0.6,
        max_ratio: float = 1.4,
        steps: int = 8,
        sampling_method: VibrationSamplingMethod = "harmonic_potential",
    ) -> tuple[RdMol, RdMol]:
        """Generate an additional-sampling TS endpoint representation.

        Atoms incident to bonds that differ between ``pre_rdmol`` and ``post_rdmol``
        retain their endpoint coordinates. The remaining atoms are resampled along
        the imaginary mode, and the resulting side-wise topology modes are returned.
        The standard :meth:`possible_pre_post_ts` result is never replaced or mutated.
        If no bond-change atoms are present, the input endpoints are returned directly.

        The input endpoints must retain 3D conformers, for example by calling
        ``possible_pre_post_ts(show_3D=True)``.
        """

        return infer_additional_ts_endpoints(
            self,
            pre_rdmol,
            post_rdmol,
            min_ratio=min_ratio,
            max_ratio=max_ratio,
            steps=steps,
            sampling_method=sampling_method,
            vibration_id_resolver=self._ts_vibration_id,
            side_sampler=self._additional_pre_post_ts_side,
        )

    def _validate_endpoint_order(self, reactant_rdmol: RdMol, product_rdmol: RdMol) -> None:
        endpoint_atom_count = reactant_rdmol.GetNumAtoms()
        if endpoint_atom_count == 0:
            raise ValueError("TS endpoints must contain at least one atom")
        if product_rdmol.GetNumAtoms() != endpoint_atom_count:
            raise ValueError("TS endpoints must contain the same number of atoms")

        reactant_atomic_numbers = [atom.GetAtomicNum() for atom in reactant_rdmol.GetAtoms()]
        product_atomic_numbers = [atom.GetAtomicNum() for atom in product_rdmol.GetAtoms()]
        if reactant_atomic_numbers != product_atomic_numbers:
            raise ValueError("TS endpoints must preserve the same atom order")
        if self.atoms and reactant_atomic_numbers != self.atoms:
            raise ValueError("TS endpoints must preserve the source frame atom order")

    def to_reaction(
        self,
        *,
        additional: bool = False,
        min_ratio: float = 0.6,
        max_ratio: float = 1.4,
        steps: int = 8,
        sampling_method: VibrationSamplingMethod = "harmonic_potential",
    ) -> rdChemReactions.ChemicalReaction:
        """Build a source-order-preserving, atom-mapped RDKit reaction.

        Endpoints are always obtained from :meth:`possible_pre_post_ts`. Set
        ``additional=True`` to retain endpoint conformers and run
        :meth:`additional_pre_post_ts` before building the reaction.
        Every endpoint atom receives the map number ``atom_index + 1`` on a
        copied molecule, so the input RDKit molecules are not modified. The
        mapped copies are then added to a RDKit ``ChemicalReaction`` (one
        template per disconnected fragment). The returned reaction can be
        serialized directly through ``ReactionToSmiles``.

        The two endpoint molecules must have the same atom count and atom
        order. Each disconnected endpoint fragment is added as an individual
        reactant or product template.
        """

        endpoints = self.possible_pre_post_ts(
            show_3D=additional,
            min_ratio=min_ratio,
            max_ratio=max_ratio,
            steps=steps,
            sampling_method=sampling_method,
        )

        if additional:
            endpoints = self.additional_pre_post_ts(
                endpoints[0],
                endpoints[1],
                min_ratio=min_ratio,
                max_ratio=max_ratio,
                steps=steps,
                sampling_method=sampling_method,
            )

        reactant_rdmol, product_rdmol = endpoints
        self._validate_endpoint_order(reactant_rdmol, product_rdmol)

        reaction = rdChemReactions.ChemicalReaction()
        mapped_reactant = _mapped_rdmol_from_rdmol(reactant_rdmol)
        mapped_product = _mapped_rdmol_from_rdmol(product_rdmol)
        for fragment in Chem.GetMolFrags(mapped_reactant, asMols=True, sanitizeFrags=False):
            reaction.AddReactantTemplate(fragment)
        for fragment in Chem.GetMolFrags(mapped_product, asMols=True, sanitizeFrags=False):
            reaction.AddProductTemplate(fragment)

        return reaction

    def to_mapped_rxn_smiles(
        self,
        *,
        additional: bool = False,
        min_ratio: float = 0.6,
        max_ratio: float = 1.4,
        steps: int = 8,
        sampling_method: VibrationSamplingMethod = "harmonic_potential",
    ) -> str:
        """Build this frame's reaction and export its mapped RXN SMILES."""

        reaction = self.to_reaction(
            additional=additional,
            min_ratio=min_ratio,
            max_ratio=max_ratio,
            steps=steps,
            sampling_method=sampling_method,
        )
        return rdChemReactions.ReactionToSmiles(reaction, canonical=False)

    def _ts_endpoint_prefix(self) -> str:
        source_prefix = getattr(self, "pure_filename", None)
        if not source_prefix:
            filename = getattr(self, "filename", None)
            if filename:
                source_prefix = Path(str(filename)).stem
        if not source_prefix:
            file_path = getattr(self, "file_path", None)
            if file_path:
                source_prefix = Path(str(file_path)).stem
        return (
            f"{source_prefix}_frame_{self.frame_id:03d}"
            if source_prefix
            else f"ts_frame_{self.frame_id:03d}"
        )

    def save_pre_post_ts(
        self,
        output_dir: os.PathLike[str] | str,
        *,
        prefix: str | None = None,
        format: Literal["xyz", "sdf"] = "xyz",
        min_ratio: float = 0.6,
        max_ratio: float = 1.4,
        steps: int = 8,
        sampling_method: VibrationSamplingMethod = "harmonic_potential",
    ) -> tuple[Path, Path]:
        """Save inferred pre- and post-TS endpoint candidates.

        The endpoints are geometric candidates from :meth:`possible_pre_post_ts`,
        not separately optimized reactant and product structures.

        Parameters:
            output_dir: Directory for the exported endpoint files.
            prefix: Filename prefix. Defaults to the source filename stem and
                frame ID when the frame has file metadata, otherwise the frame ID.
            format: Endpoint format, either ``"xyz"`` or ``"sdf"``. SDF
                preserves the reconstructed molecular graph and 3D conformer.
            min_ratio: Smallest displacement amplitude to sample. Defaults to 0.6.
            max_ratio: Largest displacement amplitude to sample. Defaults to 1.4.
            steps: Number of amplitudes sampled on each side. Defaults to 8.
            sampling_method: Amplitude sampling strategy. See
                :meth:`possible_pre_post_ts`.
        """

        name_prefix = prefix or self._ts_endpoint_prefix()
        check_model_output_paths(self, endpoint_paths(output_dir, name_prefix, format))
        pre_rdmol, post_rdmol = self.possible_pre_post_ts(
            show_3D=True,
            min_ratio=min_ratio,
            max_ratio=max_ratio,
            steps=steps,
            sampling_method=sampling_method,
        )
        return export_ts_endpoints(
            output_dir,
            pre_rdmol,
            post_rdmol,
            prefix=name_prefix,
            format=format,
            xyz_serializer=rdmol_to_xyz,
        )

    def to_diff_rdmol(
        self,
        *,
        min_ratio: float = 0.6,
        max_ratio: float = 1.4,
        steps: int = 8,
        sampling_method: VibrationSamplingMethod = "harmonic_potential",
    ) -> RdMol | None:
        """
        Mark changed bond pairs on a copy of the first endpoint using zero-order bonds.

        Parameters:
            min_ratio (float):
                The smallest displacement amplitude to sample. Defaults to 0.6.
            max_ratio (float):
                The largest displacement amplitude to sample. Defaults to 1.4.
            steps (int):
                The number of amplitudes sampled on each side. Defaults to 8.
            sampling_method (VibrationSamplingMethod):
                Amplitude sampling strategy. See :meth:`possible_pre_post_ts`.

        Returns:
            Optional[RdMol]: The difference graph, or None if there is no supported change.
        """
        try:
            if not self.is_TS:
                raise ValueError("Must be a TS frame")

            reactant_rdmol, product_rdmol = self.possible_pre_post_ts(
                show_3D=True,
                min_ratio=min_ratio,
                max_ratio=max_ratio,
                steps=steps,
                sampling_method=sampling_method,
            )
            self._validate_endpoint_order(reactant_rdmol, product_rdmol)
            # A graph can be a substructure of the other after a single bond
            # forms or breaks. Compare pairs at their source atom indices.
            changes = _bond_change_pairs(reactant_rdmol, product_rdmol)
            if not changes:
                return None
            rwmol = Chem.RWMol(reactant_rdmol)
            for start, end in sorted(changes):
                bond = rwmol.GetBondBetweenAtoms(start, end)
                if bond is None:
                    rwmol.AddBond(start, end, Chem.BondType.ZERO)
                else:
                    bond.SetBondType(Chem.BondType.ZERO)
                    bond.SetIsAromatic(False)
                    bond.SetStereo(Chem.BondStereo.STEREONONE)
                    bond.SetBondDir(Chem.BondDir.NONE)
            for atom_idx in range(rwmol.GetNumAtoms()):
                atom = rwmol.GetAtomWithIdx(atom_idx)
                atom.SetNoImplicit(True)
                atom.SetNumExplicitHs(0)
            return rwmol.GetMol()

        except Exception as e:
            moloplogger.error(f"TS bond inference failed: {e}")
            return None

    @computed_field()  # type: ignore[prop-decorator]
    @property
    def is_error(self) -> bool | None:
        """Use frame-local status evidence. A skipped energy is not a failure."""
        if self.status is None:
            return None
        if self.status.scf_converged is False or self.status.normal_terminated is False:
            return True
        if self.status.scf_converged is True or self.status.normal_terminated is True:
            return False
        return None

    @computed_field()  # type: ignore[prop-decorator]
    @property
    def is_normal(self) -> bool | None:
        is_error = self.is_error
        return None if is_error is None else not is_error

    @computed_field()  # type: ignore[prop-decorator]
    @property
    def is_TS(self) -> bool | None:
        """
        Abstract method to check if the current frame is a transition state. The details are implemented in the derived classes.
        """
        if self.is_error:
            return False
        if self.vibrations is None:
            return False
        if len(self.vibrations.frequencies) == 0:
            return False
        return len(self.vibrations.imaginary_idxs) == 1

    @computed_field()  # type: ignore[prop-decorator]
    @property
    def is_optimized(self) -> bool | None:
        """
        Check if the molecule is optimized.
        """
        if self.geometry_optimization_status is None:
            return False
        if not self.geometry_optimization_status.geometry_optimized:
            return False
        return self.vibrations is None or self.vibrations.num_imaginary <= 1

    def to_summary_dict(self, brief: bool = True, **kwargs) -> SummaryDict:
        brief_dict = super().to_summary_dict(brief=brief, **kwargs) | {
            summary_column("Calc Parameter", "Software"): self.qm_software,
            summary_column("Calc Parameter", "Version"): self.qm_software_version,
            summary_column("Calc Parameter", "Method"): self.method,
            summary_column("Calc Parameter", "BasisSet"): self.basis_set,
            summary_column("Calc Parameter", "Functional"): self.functional,
            summary_column("Calc Parameter", "Keywords"): self.keywords,
            summary_column("Environment", "SolventModel"): (
                self.solvent.solvent_model if self.solvent else None
            ),
            summary_column("Environment", "Solvent"): (
                self.solvent.solvent if self.solvent else None
            ),
            summary_column("Status", "IsError"): self.is_error,
            summary_column("Status", "IsNormal"): self.is_normal,
            summary_column("Status", "IsTS"): self.is_TS,
            summary_column("Status", "IsOptimized"): self.is_optimized,
        }
        if self.is_TS:
            try:
                pre, post = self.possible_pre_post_ts()
                pre_smiles = _canonical_smiles_from_rdmol(pre)
                post_smiles = _canonical_smiles_from_rdmol(post)
            except NativeReconstructionConcurrencyError:
                raise
            except Exception as e:
                moloplogger.error(f"Error in possible_pre_post_ts: {e}")
                pre_smiles, post_smiles = "", ""
            brief_dict |= {
                summary_column("General", "PreCanonicalSMILES"): pre_smiles,
                summary_column("General", "PostCanonicalSMILES"): post_smiles,
            }
        if self.temperature is not None:
            item = summary_item("Environment", "Temperature", self.temperature)
            if item is not None:
                column, value = item
                brief_dict[column] = value
        if self.pressure is not None:
            item = summary_item("Environment", "Pressure", self.pressure)
            if item is not None:
                column, value = item
                brief_dict[column] = value

        if not brief:
            brief_dict |= self.energies.to_summary_dict() if self.energies else {}
            brief_dict |= (
                self.thermal_informations.to_summary_dict() if self.thermal_informations else {}
            )
            brief_dict |= (
                self.geometry_optimization_status.to_summary_dict()
                if self.geometry_optimization_status
                else {}
            )
            brief_dict |= self.vibrations.to_summary_dict() if self.vibrations else {}
            if self.path_point is not None:
                brief_dict |= self.path_point.to_summary_dict()

        return brief_dict

    @model_validator(mode="after")
    def physical_check(self) -> Self:
        num_atoms = len(self.atoms)
        if self.vibrations and not compatible_mode_count(num_atoms, len(self.vibrations)):
            raise ValueError(
                f"Invalid vibrational mode count: {len(self.vibrations)} for {num_atoms} atoms"
            )
        return self


calc_frame = TypeVar("calc_frame", bound="BaseCalcFrame")
coords_frame = TypeVar("coords_frame", bound="BaseCoordsFrame")
