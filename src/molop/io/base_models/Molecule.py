"""
Author: TMJ
Date: 2024-06-17 20:42:47
LastEditors: TMJ
LastEditTime: 2026-05-05 19:33:30
Description: 请填写简介
"""

import json
import sys
import threading
import weakref
from collections.abc import Iterable, Iterator, Mapping, Sequence
from contextlib import ExitStack, contextmanager
from copy import deepcopy
from dataclasses import asdict, dataclass
from itertools import islice
from numbers import Real
from operator import eq
from typing import Annotated, Any, ClassVar, Literal, Optional, SupportsIndex, overload

import numpy as np
from molgr.config import CONFIG as MOLGR_CONFIG
from openbabel import pybel
from pint._typing import UnitLike
from pint.facets.numpy.quantity import NumpyQuantity
from pydantic import (
    BeforeValidator,
    Field,
    ModelWrapValidatorHandler,
    PrivateAttr,
    SerializationInfo,
    SerializerFunctionWrapHandler,
    TypeAdapter,
    ValidationInfo,
    ValidatorFunctionWrapHandler,
    computed_field,
    field_validator,
    model_serializer,
    model_validator,
)
from rdkit import Chem
from rdkit.Chem.rdMolAlign import GetBestRMS
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
from typing_extensions import Self

from molop.config import molopconfig, moloplogger
from molop.io.base_models._export_tracking import RevisionArray, RevisionList
from molop.io.base_models._format_transform import (
    FrameFormatTransformMixin,  # pyright: ignore[reportAttributeAccessIssue]
)
from molop.io.base_models.summary import SummaryDict, summary_column
from molop.io.codec_types import FileBundle
from molop.structure.editing import replace_substituent
from molop.structure.FormatConverter import rdmol_to_omol
from molop.structure.GeometryTransformation import (
    _conformer,
    get_geometry_info,
    set_conformer_position,
    standard_orient,
)
from molop.structure.serialization import (
    smiles_graph,
    topology_from_v3000_block,
    topology_v3000_block,
)
from molop.structure.substitution_models import StereoPolicy
from molop.structure.topology import (
    checked_bond_records,
    get_bond_pairs,
    get_formal_charges,
    get_formal_num_radicals,
    get_total_charge,
    get_total_multiplicity,
    record_coupled_spin,
    reset_atom_index,
)
from molop.structure.topology_reconstruction import (
    NativeReconstructionConcurrencyError,
    ReconstructionBatchResult,
    ReconstructionDiagnostics,
    ReconstructionError,
    ReconstructionFailureCode,
    ReconstructionOptions,
    TopologyReconstructionTask,
    config_for_policy,
    is_loky_worker,
    is_suspicious_graph,
    iter_reconstruct_topology_tasks,
    iter_xyz_to_rdmol_batch,
    materialize_topology_from_fields,
    native_reconstruction_guard,
    reconstruct_single_topology,
    recover_hydride_radical_cation,
    xyz_to_rdmol,
)
from molop.structure.utils import atomic_number, canonical_smiles
from molop.unit import atom_ureg
from molop.utils.arrays import all_finite, arrays_equal, iter_array_pairs
from molop.utils.functions import integer_index
from molop.utils.types import Integer, PintArrayNx3, RdMol

from .Bases import BaseDataClassWithUnit
from .DataClasses import InternalCoords
from .source import canonical_json_sha256


pt = Chem.GetPeriodicTable()


def _rmsd_atom_maps(
    mapping: Sequence[tuple[int, int]] | Sequence[Sequence[tuple[int, int]]] | None,
    probe_size: int,
    reference_size: int,
) -> list[list[tuple[int, int]]] | None:
    """Normalize one mapping or a set of candidate mappings for GetBestRMS."""
    if mapping is None or len(mapping) == 0:
        return None
    # Keep the original scalar types so that a boolean cannot become an atom ID.
    pairs = np.asarray(mapping, dtype=object)
    if pairs.ndim == 2:
        pairs = pairs[None, ...]
    if pairs.ndim != 3 or pairs.shape[1] == 0 or pairs.shape[2] != 2:
        raise ValueError("Each RMSD atom map must contain pairs of atom indices")
    result = []
    for candidate in pairs:
        indices = [
            (
                integer_index(i, message="Invalid probe atom index"),
                integer_index(j, message="Invalid reference atom index"),
            )
            for i, j in candidate
        ]
        if any(not 0 <= i < probe_size or not 0 <= j < reference_size for i, j in indices):
            raise ValueError("RMSD atom map index is out of range")
        if any(len(set(column)) != len(indices) for column in zip(*indices, strict=True)):
            raise ValueError("An RMSD atom map must be one-to-one")
        result.append(indices)
    return result


_FormalCharge = Annotated[Integer, Field(ge=-128, le=127)]
_RadicalCount = Annotated[Integer, Field(ge=0, le=255)]
_ATOM_VALUES = {
    "formal_charges": TypeAdapter(list[_FormalCharge]),
    "formal_num_radicals": TypeAdapter(list[_RadicalCount]),
}


def _structure_list(field: str, values: Iterable[Any], owner: "Molecule | None") -> list[Any]:
    """Normalize a proposed edit before changing any of the stored values."""
    if field == "atoms":
        atoms = [atomic_number(atom) for atom in values]
        if owner is not None:
            _check_coordinates(owner.coords, len(atoms))
        return atoms
    count = len(owner.atoms) if owner is not None else None
    if field == "bonds" and count is not None:
        return checked_bond_records(list(values), count)
    if field in _ATOM_VALUES:
        normalized = _ATOM_VALUES[field].validate_python(values)
        if count is not None and normalized and len(normalized) != count:
            raise ValueError(f"{field} must have the same length as atoms")
        return normalized
    return list(values)


def _check_coordinates(coords: Any, count: int, *, checked_values: bool = False) -> None:
    if not isinstance(coords, NumpyQuantity) or not coords.check("[length]"):
        raise ValueError("Coordinates must carry length units")
    if coords.shape not in {(count, 3), (0, 3)}:
        raise ValueError("Coordinates must contain one finite vector per atom")
    if not checked_values:
        _check_coordinate_values(coords.magnitude)


def _check_coordinate_values(values: Any) -> None:
    array = np.asarray(values)
    if array.dtype.kind not in "iuf" or not all_finite(array):
        raise ValueError("Atom coordinates must be finite real numbers")


class _TrackedList(RevisionList):
    """A list field that invalidates its owning molecule after in-place edits.

    Pydantic validates construction, but it cannot observe ``atoms[0] = ...`` or
    ``bonds.clear()``.  Keeping the tracking wrapper private preserves the
    existing list-shaped public API while closing that mutation gap.
    """

    __slots__ = ("_owner_ref", "_field")

    def __init__(
        self,
        values: Iterable[Any] = (),
        owner: Any | None = None,
        field: str = "",
    ) -> None:
        super().__init__(values)
        try:
            self._owner_ref = weakref.ref(owner) if owner is not None else None
        except TypeError:
            self._owner_ref = None
        self._field = field

    def _changed(self) -> None:
        self._written()
        owner_ref = self._owner_ref
        owner = owner_ref() if owner_ref is not None else None
        if owner is not None and object.__getattribute__(owner, self._field) is self:
            owner._on_structure_input_mutated(self._field)

    def _replace(self, proposed: list[Any]) -> None:
        owner = self._owner_ref() if self._owner_ref is not None else None
        if owner is not None and object.__getattribute__(owner, self._field) is not self:
            owner = None
        super().__setitem__(slice(None), _structure_list(self._field, proposed, owner))
        self._changed()

    @overload
    def __setitem__(self, index: SupportsIndex, value: Any) -> None: ...

    @overload
    def __setitem__(self, index: slice, value: Iterable[Any]) -> None: ...

    def __setitem__(self, index: SupportsIndex | slice, value: Any) -> None:
        proposed = list(self)
        proposed[index] = value
        self._replace(proposed)

    def __delitem__(self, index: SupportsIndex | slice) -> None:
        proposed = list(self)
        del proposed[index]
        self._replace(proposed)

    def append(self, value: Any) -> None:
        self._replace([*self, value])

    def extend(self, values: Iterable[Any]) -> None:
        # Resolve the full iterable first so a bad later item cannot leave a
        # partially changed graph with a still-valid topology cache.
        self._replace([*self, *values])

    def insert(self, index: SupportsIndex, value: Any) -> None:
        proposed = list(self)
        proposed.insert(index, value)
        self._replace(proposed)

    def pop(self, index: SupportsIndex = -1) -> Any:
        proposed = list(self)
        value = proposed.pop(index)
        self._replace(proposed)
        return value

    def remove(self, value: Any) -> None:
        proposed = list(self)
        proposed.remove(value)
        self._replace(proposed)

    def clear(self) -> None:
        self._replace([])

    def reverse(self) -> None:
        super().reverse()
        self._changed()

    def sort(self, *args: Any, **kwargs: Any) -> None:
        proposed = list(self)
        proposed.sort(*args, **kwargs)
        self._replace(proposed)

    def __iadd__(self, values: Iterable[Any]) -> "_TrackedList":  # type: ignore[misc]
        self.extend(values)
        return self

    def __imul__(self, value: SupportsIndex) -> "_TrackedList":
        self._replace(list(self) * value)
        return self

    def __copy__(self) -> "_TrackedList":
        return _TrackedList(self, field=self._field)

    def __deepcopy__(self, memo: dict[int, Any]) -> "_TrackedList":
        import copy

        copied = _TrackedList(copy.deepcopy(list(self), memo), field=self._field)
        memo[id(self)] = copied
        return copied

    def __reduce_ex__(self, protocol: SupportsIndex) -> tuple[Any, tuple[Any, ...]]:
        _ = protocol
        return type(self), (list(self), None, self._field)


class _TrackedArray(RevisionArray):
    """An ndarray view that reports coordinate edits to its owning molecule."""

    __slots__ = ("_owner_ref", "_field")

    def __new__(
        cls,
        values: Any,
        owner: Any | None = None,
        field: str = "coords",
    ) -> "_TrackedArray":
        array = np.asarray(values).view(cls)
        try:
            array._owner_ref = weakref.ref(owner) if owner is not None else None
        except TypeError:
            array._owner_ref = None
        array._field = field
        return array

    def __array_finalize__(self, source: Any) -> None:
        super().__array_finalize__(source)
        if source is None:
            return
        self._owner_ref = getattr(source, "_owner_ref", None)
        self._field = getattr(source, "_field", "coords")

    def _owner(self) -> Any | None:
        owner_ref = getattr(self, "_owner_ref", None)
        owner = owner_ref() if owner_ref is not None else None
        # NumPy copies, advanced indexing and unit conversions inherit ndarray
        # subclass attributes too. Only writes into the current storage count.
        return owner if owner is not None and np.shares_memory(self, owner.coords.m) else None

    def _check_edit(self, values: Any) -> None:
        if self._owner() is not None:
            _check_coordinate_values(values)

    def _changed(self) -> None:
        if (owner := self._owner()) is not None:
            owner._on_structure_input_mutated("coords")

    def __setitem__(self, index: Any, value: Any) -> None:
        self._check_edit(value)
        super().__setitem__(index, value)
        self._changed()

    def fill(self, value: Any) -> None:
        self._check_edit(value)
        super().fill(value)
        self._changed()

    def put(
        self,
        indices: Any,
        values: Any,
        mode: Literal["raise", "wrap", "clip"] = "raise",
    ) -> None:
        self._check_edit(values)
        if mode == "raise" and self._owner() is not None:
            # NumPy put can modify earlier entries before raising on a bad index.
            proposed = np.array(self, copy=True)
            proposed.put(indices, values, mode=mode)
            super().__setitem__(Ellipsis, proposed)
        else:
            super().put(indices, values, mode=mode)
        self._changed()


def _reconstruction_config_hash(options: ReconstructionOptions) -> str:
    return canonical_json_sha256(
        {
            "backend": options.backend,
            "reconstruction_failure_policy": options.failure_policy,
            "make_dative_bonds": options.make_dative_bonds,
            "make_stereochemistry": options.make_stereochemistry,
            "molgr": asdict(config_for_policy(MOLGR_CONFIG, options.failure_policy)),
        }
    )


def _reconstruction_diagnostics_dict(status: object | None) -> dict[str, Any] | None:
    """Return MolGR diagnostics as JSON-compatible model evidence."""

    if status is None:
        return None
    as_dict = getattr(status, "as_dict", None)
    serialized = as_dict() if callable(as_dict) else status
    if isinstance(serialized, Mapping):
        return {str(key): value for key, value in serialized.items()}
    return {"message": str(status)}


class _PickleSafeRLock:
    """A per-molecule lock that is recreated when a model crosses loky."""

    __slots__ = ("_lock",)

    def __init__(self) -> None:
        self._lock = threading.RLock()

    def __enter__(self) -> "_PickleSafeRLock":
        self._lock.acquire()
        return self

    def __exit__(self, exc_type: object, exc_value: object, traceback: object) -> None:
        self._lock.release()

    def __getstate__(self) -> dict[str, object]:
        return {}

    def __setstate__(self, _state: dict[str, object]) -> None:
        self._lock = threading.RLock()


GRAPH_IDENTIFIERS = ("smiles", "canonical_smiles")
EXCLUDE_FIELDS_IF_NO_BOND = {
    *GRAPH_IDENTIFIERS,
    "bonds",
    "formal_charges",
    "formal_num_radicals",
}


@dataclass(slots=True)
class _StructureView:
    """Validated fields a short-lived, read-only model may borrow from its owner."""

    target: type
    atoms: Sequence[int] | None = None
    coords: NumpyQuantity | None = None

    @classmethod
    def for_model(cls, context: Any, target: type) -> Optional["_StructureView"]:
        view = context.get("structure_view") if isinstance(context, dict) else None
        return view if isinstance(view, cls) and view.target is target else None


class Molecule(FrameFormatTransformMixin, BaseDataClassWithUnit):
    _STRUCTURE_INPUT_FIELDS: ClassVar[frozenset[str]] = frozenset(
        {
            "atoms",
            "coords",
            "charge",
            "multiplicity",
            "bonds",
            "formal_charges",
            "formal_num_radicals",
        }
    )
    _TOPOLOGY_VIEW_FIELDS: ClassVar[frozenset[str]] = frozenset(
        {
            "bonds",
            "formal_charges",
            "formal_num_radicals",
            "source_to_topology_atom_permutation",
            "topology_reconstruction_status",
            "topology_reconstruction_diagnostics",
            "topology_reconstruction_config_sha256",
        }
    )
    # Periodic bonds use edit detection without requesting a molecular graph.
    _TRACKED_VIEW_FIELDS: ClassVar[frozenset[str]] = _TOPOLOGY_VIEW_FIELDS
    default_units: ClassVar[dict[str, UnitLike]] = {"coords": atom_ureg.angstrom}
    atoms: list[Annotated[int, BeforeValidator(atomic_number)]] = Field(
        default_factory=list, description="atom numbers", title="Atom numbers"
    )
    coords: PintArrayNx3 = Field(
        default=np.zeros((0, 3)) * atom_ureg.angstrom,
        description="Atom coordinates, unit is `angstrom`",
        title="Atom coordinates",
    )
    charge: Integer = Field(default=0, description="Molecule total charge")
    multiplicity: Integer = Field(default=1, ge=1, description="Molecule total multiplicity")

    @computed_field()  # type: ignore[prop-decorator]
    @property
    def smiles(self) -> str:
        return self.to_SMILES()

    @computed_field()  # type: ignore[prop-decorator]
    @property
    def canonical_smiles(self) -> str:
        return self.to_canonical_SMILES()

    @computed_field()  # type: ignore[prop-decorator]
    @property
    def topology_v3000_molblock(self) -> str | None:
        """Return a map-free V3000 graph carrier for a trusted topology."""

        topology = self.rdmol
        if (
            topology is None
            or self.source_to_topology_atom_permutation is None
            or self.topology_reconstruction_status in {"failed", "suspicious_fallback"}
        ):
            return None
        return topology_v3000_block(topology)

    bonds: list[tuple[Integer, Integer, Integer, Integer]] = Field(
        default_factory=list,
        description="Bond information, each bond is represented by a tuple of four integers, "
        "where the first two integers represent the indices of the two atoms involved in the bond, "
        "the third integer represents the bond order (follow the RDKit convention)"
        "the fourth integer represents the stereo configuration (follow the RDKit convention)",
    )
    formal_charges: list[_FormalCharge] = Field(
        default_factory=list,
        description="Formal charges of each atom",
    )
    formal_num_radicals: list[_RadicalCount] = Field(
        default_factory=list,
        description="Unpaired electrons per atom, including MolGR metal spin assignments",
    )
    source_to_topology_atom_permutation: list[Integer] | None = Field(
        default=None,
        description=(
            "Mapping from each source atom index to its topology atom index; identity is "
            "recorded only after source-order verification"
        ),
        exclude_if=lambda value: value is None,
    )
    topology_reconstruction_backend: Literal["cpp", "python"] | None = Field(
        default=None,
        exclude_if=lambda value: value is None,
    )
    topology_reconstruction_failure_policy: Literal["raise", "return_suspicious"] | None = Field(
        default=None,
        exclude_if=lambda value: value is None,
    )
    topology_make_dative_bonds: bool | None = Field(
        default=None,
        exclude_if=lambda value: value is None,
    )
    topology_make_stereochemistry: bool | None = Field(
        default=None,
        exclude_if=lambda value: value is None,
    )
    topology_reconstruction_diagnostics: dict[str, Any] | None = Field(
        default=None,
        description="Structured diagnostics for failed, suspicious or recovered topologies",
        exclude_if=lambda value: value is None,
    )
    topology_reconstruction_config_sha256: str | None = Field(
        default=None,
        pattern=r"^[0-9a-f]{64}$",
        exclude_if=lambda value: value is None,
    )
    topology_reconstruction_status: (
        Literal["provided", "succeeded", "failed", "suspicious_fallback"] | None
    ) = Field(
        default=None,
        exclude_if=lambda value: value is None,
    )
    _rdmol: RdMol | None = PrivateAttr(default=None)
    _smiles_cache: str | None = PrivateAttr(default=None)
    _canonical_smiles_cache: str | None = PrivateAttr(default=None)
    _topology_lock: _PickleSafeRLock = PrivateAttr()
    _structure_state_signature: tuple[Any, ...] | None = PrivateAttr(default=None)
    _structure_tracking_ready: bool = PrivateAttr(default=False)
    _structure_tracking_suspended: int = PrivateAttr(default=0)

    @field_validator("atoms", mode="wrap")
    @classmethod
    def _validated_atoms(
        cls, value: Any, handler: ValidatorFunctionWrapHandler, info: ValidationInfo
    ) -> Any:
        view = _StructureView.for_model(info.context, cls)
        if view is not None and value is not None and value is view.atoms:
            return value
        return handler(value)

    def model_post_init(self, __context: Any) -> None:
        super().model_post_init(__context)
        self._topology_lock = _PickleSafeRLock()
        if _StructureView.for_model(__context, type(self)) is not None:
            # A read-only projection borrows the owner's arrays. Mutable
            # molecules still own their inputs and track edits independently.
            return
        self._structure_tracking_ready = True
        self._bind_structure_trackers()
        self._remember_structure_state()

    def _transform_units(self, unit_dict: Mapping[str, UnitLike]) -> None:
        # Unit normalization during validation leaves the physical structure intact.
        if not self._structure_tracking_ready:
            super()._transform_units(unit_dict)
            return
        self._ensure_structure_state_current()
        with self._suspend_structure_tracking():
            super()._transform_units(unit_dict)
        self._bind_structure_tracker("coords")
        self._remember_structure_state()

    def __deepcopy__(self, memo: dict[int, Any] | None = None) -> Self:
        # Reuse the graph snapshot and omit cyclic links between adjacent frames.
        if memo is None:
            memo = {}
        copied = type(self).__new__(type(self))
        memo[id(self)] = copied
        copied.__setstate__(deepcopy(self.__getstate__(), memo))
        return copied

    @model_serializer(mode="wrap")
    def _serialize_current_structure(
        self, handler: SerializerFunctionWrapHandler, info: SerializationInfo
    ) -> dict[str, Any]:
        # Pydantic can read __dict__ directly, bypassing tracked attributes.
        previous_status = self.topology_reconstruction_status
        dumped = handler(self)
        # Computed SMILES/CTAB fields run after the stored fields. Only repeat
        # the snapshot when this particular selection triggered lazy inference.
        if previous_status is None and self.topology_reconstruction_status is not None:
            return handler(self)
        # With complete per-atom records, an explicit [] means disconnected
        # atoms. Do not turn an omitted bond table into that declaration.
        if (
            previous_status is None
            and "bonds" not in self.model_fields_set
            and dumped.get("formal_charges")
            and dumped.get("formal_num_radicals")
        ):
            dumped.pop("bonds", None)
        # Pydantic omits computed fields in round-trip mode. Bond tuples
        # alone cannot restore isotopes, atom chirality or stereo references.
        # Only carry a trusted graph that is already present.
        key = "topology_v3000_molblock"
        if (
            info.round_trip
            and not info.exclude_computed_fields
            and (info.include is None or key in info.include)
            and (info.exclude is None or key not in info.exclude)
            and previous_status in {"provided", "succeeded"}
            and self._rdmol is not None
            and self.source_to_topology_atom_permutation == list(range(len(self.atoms)))
        ):
            dumped[key] = topology_v3000_block(self._rdmol)
        return dumped

    def model_dump(self, **kwargs: Any) -> dict[str, Any]:
        pending = kwargs.get("exclude_defaults") and self.topology_reconstruction_status is None
        dumped = super().model_dump(**kwargs)
        if pending and self.topology_reconstruction_status is not None:
            # Computed fields may have populated previously empty bond arrays.
            return super().model_dump(**kwargs)
        return dumped

    @model_validator(mode="wrap")
    @classmethod
    def _restore_serialized_topology(
        cls, data: Any, handler: ModelWrapValidatorHandler[Self]
    ) -> Self:
        model = handler(data)
        block = data.get("topology_v3000_molblock") if isinstance(data, Mapping) else None
        if (
            isinstance(block, str)
            and model.topology_reconstruction_status in {"provided", "succeeded"}
            and model.source_to_topology_atom_permutation == list(range(len(model.atoms)))
        ):
            graph = topology_from_v3000_block(
                block,
                atoms=model.atoms,
                bonds=model.bonds,
                formal_charges=model.formal_charges,
                formal_num_radicals=model.formal_num_radicals,
                coords=model.coords.m_as("angstrom"),
                explicit_hydrogens=model.topology_reconstruction_status == "succeeded",
            )
            if graph is not None:
                model._rdmol = graph
        return model

    def __getstate__(self) -> dict[str, Any]:
        """Serialize a materialized graph with its properties and double-precision coordinates."""
        with self._topology_lock:
            self._ensure_structure_state_current()
            state = super().__getstate__()
            private = state["__pydantic_private__"]
            graph = private.pop("_rdmol", None)
            if graph is not None:
                options = Chem.PropertyPickleOptions
                private["_topology_binary"] = graph.ToBinary(
                    options.AllProps | options.CoordsAsDouble
                )
            return state

    def __setstate__(self, state: dict[str, Any]) -> None:
        """Restore the local RDKit cache and rebind the field trackers."""
        private = dict(state.get("__pydantic_private__") or {})
        snapshot = private.pop("_topology_binary", None)
        if snapshot is not None:
            private["_rdmol"] = Chem.Mol(snapshot)
        else:
            private.setdefault("_rdmol", None)  # Older pickles can carry the Mol itself.
        super().__setstate__({**state, "__pydantic_private__": private})
        # Use Pydantic's private-attribute assignment here.  ``object.__setattr__``
        # would create shadowing entries in ``__dict__`` after unpickling, so
        # later reads would see stale values instead of the private store.
        self._structure_tracking_ready = False
        self._structure_tracking_suspended = 0
        # Older pickles may carry the verdict only on the RDKit molecule.
        # Never reuse identifiers or bond fields derived from that candidate.
        if self._rdmol is not None and is_suspicious_graph(self._rdmol):
            self._smiles_cache = self._canonical_smiles_cache = None
            self.bonds = []
            self.formal_charges = []
            self.formal_num_radicals = []
            self.source_to_topology_atom_permutation = None
            self.topology_reconstruction_status = "suspicious_fallback"
            if diagnostics := self._rdmol_reconstruction_diagnostics(self._rdmol):
                self.topology_reconstruction_diagnostics = diagnostics
        self._bind_structure_trackers()
        self._structure_tracking_ready = True
        self._remember_structure_state()

    def __setattr__(self, name: str, value: Any) -> None:
        structural = name in self._STRUCTURE_INPUT_FIELDS and getattr(
            self, "_structure_tracking_ready", False
        )
        track = structural and not self._structure_tracking_suspended
        if track:
            if name in self._TOPOLOGY_VIEW_FIELDS:
                # Flush pending coordinate aliases before accepting *new*
                # records. Otherwise they get mixed with the old atom data.
                self._ensure_structure_state_current()
            if name == "coords":
                _check_coordinates(value, len(self.atoms))
            elif name in {"charge", "multiplicity"}:
                value = integer_index(value, message=f"{name} must be an integer")
                if name == "multiplicity" and value < 1:
                    raise ValueError("multiplicity must be positive")
            else:
                value = _structure_list(name, value, self)
        super().__setattr__(name, value)
        if structural:
            # Internally populated bond and charge lists need the same trackers
            # as user-provided values even while invalidation is suspended.
            self._bind_structure_tracker(name)
        if track:
            self._on_structure_input_mutated(name)

    def __getattribute__(self, name: str) -> Any:
        # Coordinate arrays can be mutated through an alias obtained from
        # ``coords.m``.  Synchronize before exposing topology-derived fields so
        # callers cannot observe the old graph after such an edit.
        if name in type(self)._TRACKED_VIEW_FIELDS:
            try:
                private = object.__getattribute__(self, "__pydantic_private__")
            except AttributeError:
                private = None
            if (
                private
                and private.get("_structure_tracking_ready")
                and not private.get("_structure_tracking_suspended")
            ):
                object.__getattribute__(self, "_ensure_structure_state_current")()
        return super().__getattribute__(name)

    @contextmanager
    def _suspend_structure_tracking(self) -> Iterator[None]:
        self._structure_tracking_suspended += 1
        try:
            yield
        finally:
            self._structure_tracking_suspended -= 1

    @staticmethod
    def _list_signature(value: Any, previous: tuple[Any, ...] = ()) -> tuple[Any, ...]:
        if value is None:
            return ()
        try:
            if len(value) == 0:
                return ()
            if len(value) == len(previous) and all(map(eq, value, previous)):
                return previous
            return tuple(tuple(item) if isinstance(item, (list, tuple)) else item for item in value)
        except TypeError:
            return (repr(value),)

    @staticmethod
    def _coords_signature(value: Any, previous: tuple[Any, ...] = ()) -> tuple[Any, ...]:
        if value is None:
            return ()
        try:
            magnitude = np.asarray(getattr(value, "magnitude", getattr(value, "m", value)))
            # Pint units are immutable. Formatting them as strings on every
            # read dominates the comparison for small structures.
            header = getattr(value, "units", ""), magnitude.shape, magnitude.dtype.str
            if len(previous) == 4 and header == previous[:3]:
                # Compare raw representations, as tobytes() did, without
                # materializing a new byte string on every topology read.
                raw = np.uint64 if magnitude.itemsize == 8 else np.dtype(f"V{magnitude.itemsize}")
                stored = np.frombuffer(previous[3], dtype=raw).reshape(magnitude.shape)
                if arrays_equal(magnitude.view(raw), stored):
                    return previous
            return (*header, magnitude.tobytes())
        except (AttributeError, TypeError, ValueError):
            return (repr(value),)

    def _structure_state(self) -> tuple[Any, ...]:
        get = object.__getattribute__
        state = self._structure_state_signature
        geometry, topology = state if state is not None else (((), ()), ((), (), ()))
        return (
            (
                self._list_signature(get(self, "atoms"), geometry[0]),
                self._coords_signature(get(self, "coords"), geometry[1]),
                get(self, "charge"),
                get(self, "multiplicity"),
            ),
            (
                self._list_signature(get(self, "bonds"), topology[0]),
                self._list_signature(get(self, "formal_charges"), topology[1]),
                self._list_signature(get(self, "formal_num_radicals"), topology[2]),
            ),
        )

    def _remember_structure_state(self) -> None:
        if not getattr(self, "_structure_tracking_ready", False):
            return
        self._structure_state_signature = self._structure_state()
        # A supplied empty graph has no bond tuples to distinguish it from
        # lazy geometry. Preserve the intent even in compact model dumps.
        bonds, charges, radicals = self._structure_state_signature[1]
        if (
            not bonds
            and charges
            and radicals
            and "bonds" in self.model_fields_set
            and self.topology_reconstruction_status is None
        ):
            self.topology_reconstruction_status = "provided"

    def _geometry_edits(
        self, previous: tuple[Any, ...], current: tuple[Any, ...]
    ) -> dict[str, Any]:
        """Compare atom identities, physical positions, charge and multiplicity."""
        edits = {
            name: getattr(self, name)
            for name, old, new in zip(
                ("atoms", "coords", "charge", "multiplicity"), previous, current, strict=True
            )
            if old != new
        }
        if "coords" in edits and len(previous[1]) == 4:
            # Pint's in-place conversions bypass __setattr__. A round trip
            # can also change a few low bits even with the original units.
            unit, shape, dtype, data = previous[1]
            if self.coords.shape == shape:
                original = np.frombuffer(data, dtype=dtype).reshape(shape)
                if all(
                    np.allclose(
                        type(self.coords)(new, self.coords.units).m_as(unit),
                        old,
                        rtol=8 * np.finfo(float).eps,
                        atol=0,
                    )
                    for new, old in iter_array_pairs(self.coords.m, original)
                ):
                    del edits["coords"]
        return edits

    def _bind_structure_tracker(self, field_name: str) -> None:
        if field_name in {"atoms", "bonds", "formal_charges", "formal_num_radicals"}:
            try:
                value = object.__getattribute__(self, field_name)
            except AttributeError:
                return
            if isinstance(value, _TrackedList):
                owner_ref = value._owner_ref
                if owner_ref is not None and owner_ref() is self and value._field == field_name:
                    return
            object.__setattr__(self, field_name, _TrackedList(value, self, field_name))
            return

        if field_name != "coords":
            return
        try:
            coords = object.__getattribute__(self, "coords")
            magnitude = coords._magnitude
        except (AttributeError, TypeError):
            return
        if isinstance(magnitude, _TrackedArray):
            owner_ref = getattr(magnitude, "_owner_ref", None)
            if owner_ref is not None and owner_ref() is self:
                return
        # Own both the quantity and its array. Replacing the magnitude on a
        # shared caller quantity would transfer another molecule's tracker.
        if np.asarray(magnitude).dtype.kind not in "iuf":
            raise ValueError("Atom coordinates must be real numbers")
        tracked = _TrackedArray(np.array(magnitude, dtype=float, copy=True), self, "coords")
        object.__setattr__(self, "coords", type(coords)(tracked, coords.units))

    def _bind_structure_trackers(self) -> None:
        for field_name in ("atoms", "bonds", "formal_charges", "formal_num_radicals", "coords"):
            self._bind_structure_tracker(field_name)

    def _on_structure_input_mutated(self, field_name: str) -> None:
        if getattr(self, "_structure_tracking_suspended", 0):
            return
        # Rebuilding an unchanged graph from coordinates can lose supplied
        # stereochemistry, isotopes and properties absent from the geometry.
        previous = self._structure_state_signature
        geometry_changed = field_name in {"atoms", "coords", "charge", "multiplicity"}
        if previous is not None:
            current = self._structure_state()
            if current == previous:
                if field_name == "bonds" and not current[1][0]:
                    self._remember_structure_state()
                return
            # A list alias may have been edited after an untracked NumPy
            # view changed the geometry. Account for both edits together.
            geometry_changed = bool(self._geometry_edits(previous[0], current[0]))
            if previous[1] == current[1] and not geometry_changed:
                self._structure_state_signature = current
                return
        with self._suspend_structure_tracking():
            self._rdmol = None
            self._smiles_cache = None
            self._canonical_smiles_cache = None
            self.source_to_topology_atom_permutation = None
            self.topology_reconstruction_status = None
            self.topology_reconstruction_diagnostics = None
            self.topology_reconstruction_config_sha256 = None
            if geometry_changed:
                self.bonds = []
                self.model_fields_set.discard("bonds")
                self.formal_charges = []
                self.formal_num_radicals = []
        self._remember_structure_state()

    def _ensure_structure_state_current(self) -> None:
        if not getattr(self, "_structure_tracking_ready", False):
            return
        current = self._structure_state()
        previous = self._structure_state_signature
        if previous is None:
            self._structure_state_signature = current
            return
        if current == previous:
            return
        self._on_structure_input_mutated("coords" if current[0] != previous[0] else "bonds")

    def _current_structure_fields(self) -> Mapping[str, Any]:
        """Synchronize once before reading several stored topology fields together.

        The mapping borrows live fields. Do not retain it across updates or
        operations that can materialize a graph.
        """
        if self._structure_tracking_ready and not self._structure_tracking_suspended:
            self._ensure_structure_state_current()
        return self.__dict__

    @model_validator(mode="after")
    def _validate_structure(self, info: ValidationInfo) -> "Molecule":
        view = _StructureView.for_model(info.context, type(self))
        if view is not None and self.coords is view.coords:
            return self._check_atom_alignment(checked_values=True)
        return self.validate_atom_alignment()

    def validate_atom_alignment(self) -> "Molecule":
        return self._check_atom_alignment(checked_values=False)

    def _check_atom_alignment(self, *, checked_values: bool) -> "Molecule":
        count = len(self.atoms)
        _check_coordinates(self.coords, count, checked_values=checked_values)
        fields = self._current_structure_fields()
        charges = fields["formal_charges"]
        radicals = fields["formal_num_radicals"]
        bonds = fields["bonds"]
        if charges and len(charges) != count:
            raise ValueError("formal_charges must have the same length as atoms")
        if radicals and len(radicals) != count:
            raise ValueError("formal_num_radicals must contain one non-negative count per atom")
        if bonds:
            checked_bond_records(bonds, count)
        permutation = fields["source_to_topology_atom_permutation"]
        if permutation is not None and sorted(permutation) != list(range(count)):
            raise ValueError(
                "source_to_topology_atom_permutation must be a permutation of atom indices"
            )
        return self

    @property
    def atom_symbols(self) -> list[str]:
        """
        Get the atom symbols.

        Returns:
            List[str]: A list of atom symbols.
        """
        return [Chem.Atom(atom).GetSymbol() for atom in self.atoms]

    @property
    def total_electrons(self) -> int:
        """
        Get the total electrons.

        Returns:
            int: The total electrons.
        """
        return sum(self.atoms) - self.charge

    @property
    def elements(self) -> list[str]:
        """
        Get the elements set.

        Returns:
            List[str]: A list of element symbols dropped duplicates.
        """
        return list(set(self.atom_symbols))

    @property
    def formula(self) -> str:
        """
        Get the formula.

        Returns:
            str: The formula.
        """
        if self.rdmol:
            return CalcMolFormula(self.rdmol)
        return "".join(
            [
                f"{pt.GetElementSymbol(i)}{self.atoms.count(i)}"
                for i in range(1, 119)
                if self.atoms.count(i) != 0
            ]
        )

    def _resolve_reconstruction_options(
        self,
        *,
        backend: Literal["cpp", "python"] | None = None,
        reconstruction_failure_policy: Literal["raise", "return_suspicious"] | None = None,
        make_dative_bonds: bool | None = None,
        make_stereochemistry: bool | None = None,
    ) -> ReconstructionOptions:
        resolved_backend = (
            backend
            or self.topology_reconstruction_backend
            or molopconfig.graph_reconstruction_backend
        )
        resolved_failure_policy = (
            reconstruction_failure_policy
            or self.topology_reconstruction_failure_policy
            or molopconfig.reconstruction_failure_policy
        )
        resolved_dative_bonds = (
            make_dative_bonds if make_dative_bonds is not None else self.topology_make_dative_bonds
        )
        if resolved_dative_bonds is None:
            resolved_dative_bonds = molopconfig.make_dative_bonds
        resolved_stereochemistry = (
            make_stereochemistry
            if make_stereochemistry is not None
            else self.topology_make_stereochemistry
        )
        if resolved_stereochemistry is None:
            resolved_stereochemistry = molopconfig.make_stereochemistry
        return ReconstructionOptions(
            resolved_backend,
            resolved_failure_policy,
            resolved_dative_bonds,
            resolved_stereochemistry,
        )

    def _record_topology_reconstruction_provenance(
        self, options: ReconstructionOptions, config_hash: str | None = None
    ) -> None:
        self.topology_reconstruction_backend = options.backend
        self.topology_reconstruction_failure_policy = options.failure_policy
        self.topology_make_dative_bonds = options.make_dative_bonds
        self.topology_make_stereochemistry = options.make_stereochemistry
        self.topology_reconstruction_config_sha256 = config_hash or _reconstruction_config_hash(
            options
        )

    @staticmethod
    def _rdmol_reconstruction_diagnostics(rdmol: RdMol) -> dict[str, Any] | None:
        key = "_MolGRReconstructionDiagnostics"
        if not rdmol.HasProp(key):
            return None
        raw_diagnostics = rdmol.GetProp(key)
        try:
            diagnostics = json.loads(raw_diagnostics)
        except (TypeError, ValueError):
            diagnostics = {"message": raw_diagnostics}
        return diagnostics if isinstance(diagnostics, dict) else None

    def _record_topology_failure(
        self,
        *,
        status: object | None = None,
        error: BaseException | None = None,
        stage: str = "reconstruction",
        message: str = "MolGR returned no molecule.",
    ) -> None:
        """Keep native evidence and a stable failure state even on missing results."""
        diagnostics = getattr(error, "diagnostics", None) or status
        if diagnostics is None:
            diagnostics = ReconstructionDiagnostics(
                code=(
                    ReconstructionFailureCode.NO_VALID_RECONSTRUCTION
                    if error is None
                    else ReconstructionFailureCode.BACKEND_EXCEPTION
                ),
                backend=self.topology_reconstruction_backend
                or molopconfig.graph_reconstruction_backend,
                stage=stage,
                message=str(error) if error is not None and str(error) else message,
                cause_type=type(error).__name__ if error is not None else "",
                cause_message=str(error) if error is not None else "",
            )
        evidence = _reconstruction_diagnostics_dict(diagnostics) or {}
        self._rdmol = None
        self._smiles_cache = self._canonical_smiles_cache = None
        self.source_to_topology_atom_permutation = None
        self.topology_reconstruction_status = "failed"
        self.topology_reconstruction_diagnostics = evidence
        location = getattr(self, "file_path", None) or type(self).__name__
        index = getattr(self, "frame_id", None)
        if index is not None:
            location = f"{location} [frame {index}]"
        moloplogger.warning(
            f"{location} [{evidence.get('code', 'reconstruction')}] {evidence.get('message', message)}"
        )

    def _apply_reconstruction_result(
        self,
        reconstructed: RdMol | None,
        *,
        status: object | None = None,
        error: BaseException | None = None,
    ) -> RdMol | None:
        diagnostics: dict[str, Any] | None
        if reconstructed is None:
            rejection = getattr(error, "diagnostics", None) or status
            if (
                isinstance(rejection, ReconstructionDiagnostics)
                and rejection.code == ReconstructionFailureCode.NO_VALID_ORGANIC_CANDIDATE
                and self.topology_reconstruction_failure_policy == "raise"
                and getattr(self, "cell", None) is None
                and not any(getattr(self, "pbc", None) or ())
                and not self.formal_charges
                and not self.formal_num_radicals
            ):
                reconstructed = recover_hydride_radical_cation(
                    self.atoms, self.coords.m_as("angstrom"), self.charge, self.multiplicity
                )
            if reconstructed is None:
                self._record_topology_failure(status=status, error=error)
                return None
            diagnostics = {
                "recovery": "hydride_radical_cation",
                "molgr_failure": _reconstruction_diagnostics_dict(rejection),
            }
            status = None
        else:
            diagnostics = _reconstruction_diagnostics_dict(
                status
            ) or self._rdmol_reconstruction_diagnostics(reconstructed)
        self.topology_reconstruction_diagnostics = diagnostics
        self.topology_reconstruction_status = (
            "suspicious_fallback"
            if status is not None or is_suspicious_graph(reconstructed)
            else "succeeded"
        )
        self.__get_topology(reconstructed)
        self._rdmol = Chem.Mol(reconstructed)
        return reconstructed

    def _materialize_topology_from_fields(
        self,
        status: Literal["provided", "succeeded"],
    ) -> RdMol:
        rdmol = materialize_topology_from_fields(
            self.atoms,
            self.bonds,
            self.formal_charges,
            self.formal_num_radicals,
            coords=self.coords.m_as("angstrom") if len(self.coords) else None,
            perceive_chemistry=status != "succeeded",
        )
        self._rdmol = rdmol
        self.topology_reconstruction_status = status
        self.__get_topology(rdmol)
        return Chem.Mol(rdmol)

    def _record_source_to_topology_atom_permutation(self, rdmol: RdMol) -> None:
        self.source_to_topology_atom_permutation = None
        status = self.topology_reconstruction_status
        if status == "suspicious_fallback":
            return
        topology_atoms = [atom.GetAtomicNum() for atom in rdmol.GetAtoms()]
        if topology_atoms != self.atoms:
            return
        if rdmol.GetNumConformers() == 0:
            # A provided graph without a conformer defines its own atom order.
            if not len(self.coords) and status == "provided":
                self.source_to_topology_atom_permutation = list(range(len(self.atoms)))
            return
        source_coords = np.asarray(
            self.coords.to(atom_ureg.angstrom).magnitude,
            dtype=float,
        )
        topology_coords = np.asarray(rdmol.GetConformer().GetPositions(), dtype=float)
        # The Python MolGR backend round-trips coordinates through five-decimal XYZ text.
        if source_coords.shape != topology_coords.shape or not np.allclose(
            source_coords,
            topology_coords,
            rtol=0.0,
            atol=1e-5,
        ):
            return
        self.source_to_topology_atom_permutation = list(range(len(self.atoms)))
        # A verified reconstruction supplies the bonds. Keep the source
        # precision in both the returned conformer and its cached snapshot.
        if status == "succeeded" and not np.array_equal(source_coords, topology_coords):
            set_conformer_position(rdmol, source_coords, conformer_id=-1)

    def __get_topology(self, rdmol: RdMol) -> None:
        self._record_source_to_topology_atom_permutation(rdmol)
        if self.source_to_topology_atom_permutation is None:
            return
        with self._suspend_structure_tracking():
            self.bonds = get_bond_pairs(rdmol)
            self.formal_charges = get_formal_charges(rdmol)
            self.formal_num_radicals = get_formal_num_radicals(rdmol)
        self._remember_structure_state()

    def _materialize_unitless_dump_with_unit_keys(self, **kwargs: Any) -> None:
        """Resolve only the stored topology fields requested for export."""
        include = kwargs.get("include")
        exclude = kwargs.get("exclude")
        fields = self._TOPOLOGY_VIEW_FIELDS
        if include is not None:
            fields = fields.intersection(include)
        if isinstance(exclude, Mapping):
            # A nested selection removes only part of a field.
            fields = fields.difference(
                name for name, flag in exclude.items() if flag is True or flag is Ellipsis
            )
        elif exclude is not None:
            fields = fields.difference(exclude)
        if fields:
            _ = self.rdmol

    @property
    def omol(self) -> pybel.Molecule | None:
        """
        Get the openbabel molecule object.

        Returns:
            An Open Babel molecule, or None if topology reconstruction failed.
        """
        graph = self._usable_rdmol()
        return rdmol_to_omol(graph) if graph is not None else None

    @property
    def rdmol(self) -> Chem.rdchem.Mol | None:
        """
        Get the rdkit molecule object.

        If reconstruction failed, return None.

        Returns:
            Union[Chem.rdchem.Mol,None]:
                The rdkit molecule object. If reconstruction failed, return None.
        """
        with self._topology_lock:
            self._ensure_structure_state_current()
            graph = self._topology_snapshot()
            if graph is not None:
                record_coupled_spin(graph, self.multiplicity, sum(self.formal_num_radicals))
            return graph

    def _topology_snapshot(self) -> RdMol | None:
        if self._rdmol is not None:
            return Chem.Mol(self._rdmol)
        if not self.atoms:
            return None
        # rdmol has just synchronized the structure under the topology lock.
        status = self.__dict__["topology_reconstruction_status"]
        if status in {"failed", "suspicious_fallback"}:
            return None
        if self.__dict__["bonds"] and status != "succeeded":
            return self._materialize_topology_from_fields("provided")
        if status == "provided" or status == "succeeded":
            try:
                # Legacy records can lack the full graph, including for unbonded atoms.
                return self._materialize_topology_from_fields(status)
            except Exception as error:
                self._apply_reconstruction_result(None, error=error)
                return None
        return self._reconstruct_single_topology()

    def _reconstruct_single_topology(self) -> RdMol | None:
        options = self._resolve_reconstruction_options()
        try:
            reconstructed = reconstruct_single_topology(
                self.to_XYZ(),
                self.charge,
                self.multiplicity,
                backend=options.backend,
                make_dative_bonds=options.make_dative_bonds,
                make_stereochemistry=options.make_stereochemistry,
                config=config_for_policy(MOLGR_CONFIG, options.failure_policy),
                reconstructor=xyz_to_rdmol,
                native_guard=native_reconstruction_guard,
                on_reconstruction_started=lambda: self._record_topology_reconstruction_provenance(
                    options
                ),
            )
            self._apply_reconstruction_result(reconstructed)
            return reconstructed
        except NativeReconstructionConcurrencyError:
            raise
        except Exception as error:
            return self._apply_reconstruction_result(None, error=error)
        except BaseException:
            # Keep the historical fail-closed behavior for cancellation or
            # interruption after the native boundary has started.  Guard
            # acquisition errors are raised as NativeReconstruction... above
            # and leave a lazy molecule retryable.
            if self._rdmol is None and self.topology_reconstruction_status is None:
                self.topology_reconstruction_status = "failed"
            raise

    def _apply_batch_reconstruction_result(
        self,
        result: ReconstructionBatchResult,
    ) -> ReconstructionBatchResult:
        """Apply one MolGR batch result to this molecule's lazy topology state."""
        graph = self._apply_reconstruction_result(
            result.result,
            status=getattr(result, "status", None),
        )
        if result.result is None and graph is not None:
            return ReconstructionBatchResult(result.input, graph)
        return result

    def _usable_rdmol(self) -> RdMol | None:
        """Reserve unverified candidates for explicit inspection via rdmol."""
        graph = self.rdmol
        return None if self.topology_reconstruction_status == "suspicious_fallback" else graph

    def _require_rdmol(self) -> RdMol:
        graph = self._usable_rdmol()
        if graph is None:
            evidence = self.topology_reconstruction_diagnostics or {}
            detail = f" [{evidence['code']}]" if "code" in evidence else ""
            raise ValueError(f"No trusted RDKit molecule available.{detail}")
        return graph

    @property
    def rdmol_no_conformer(self) -> Chem.rdchem.Mol:
        """
        Get the rdkit molecule object without conformer.

        Returns:
            Chem.rdchem.Mol: The rdkit molecule object without conformer.
        """
        rdmol = Chem.RWMol(self._require_rdmol())
        rdmol.RemoveAllConformers()
        return rdmol.GetMol()

    def to_SMILES(self) -> str:
        """
        Get the SMILES with explicit hydrogens.

        Returns:
            str: The SMILES.
        """
        rdmol = self._usable_rdmol()
        if self._smiles_cache is not None:
            return self._smiles_cache
        if rdmol is None:
            return ""
        if smi := Chem.MolToSmiles(smiles_graph(rdmol)):
            self._smiles_cache = smi
            return smi
        moloplogger.error("SMILES building failed.")
        return ""

    def to_canonical_SMILES(self) -> str:
        """
        Get the SMILES with standardization.

        Returns:
            str: The standard SMILES.
        """
        self._ensure_structure_state_current()
        if self._canonical_smiles_cache is not None:
            return self._canonical_smiles_cache
        smi = self.to_SMILES()
        if not smi:
            return ""
        try:
            canonical = canonical_smiles(smi)
        except Exception as e:
            # RDKit's CanonSmiles reparses the string and may pass None to
            # MolToSmiles when the reconstructed graph is not sanitizable.
            moloplogger.error(f"Canonical SMILES building failed: {e}")
            self._canonical_smiles_cache = ""
            return ""
        self._canonical_smiles_cache = canonical
        return canonical

    def to_InChI(self) -> str:
        """
        Get the InChI.

        Returns:
            str: The InChI.
        """
        rdmol = self._usable_rdmol()
        if rdmol is None:
            return ""
        if inchi := Chem.MolToInchi(rdmol):
            return inchi  # type: ignore
        moloplogger.error("InChI building failed.")
        return ""

    def __hash__(self) -> int:
        # Equal shallow copies share this identity through Pydantic's private
        # state. It survives edits and hashing never computes SMILES or bonds.
        return hash(self._topology_lock)

    def __len__(self) -> int:
        return len(self.atoms)

    def geometry_analysis(self, atom_idxs: Sequence[int], one_start=False) -> float:
        """
        Get the geometry infos among the atoms

        Parameters:
            atom_idxs (Sequence[int]):
                A Sequence of index of the atoms, starts from 0
            one_start (bool):
                If true, consider atom index starts from 1, so let index value subtracts 1 for all the atoms

        Returns:
            float:
                - If the length of atom_idxs is 2, the bond length with unit Angstrom between the two atoms will be returned.
                - If the length of atom_idxs is 3, the angle with unit degree between  the three atoms will be returned.
                - If the length of atom_idxs is 4, the dihedral angle with unit degree between the four atoms will be returned.
        """
        if one_start:
            atom_idxs = [
                integer_index(i, message="Atom indices must be integers") - 1 for i in atom_idxs
            ]
        # Distances and angles are properties of the original coordinates.
        # They remain available even when no valid molecular graph exists.
        coords = self.coords.m_as("angstrom")
        conformer = Chem.Conformer(len(coords))
        for i, position in enumerate(coords):
            conformer.SetAtomPosition(i, position)
        return get_geometry_info(conformer, atom_idxs)

    def compare_rmsd(
        self,
        other: "Molecule",
        *,
        ignore_H: bool = False,
        prbId: int = -1,
        refId: int = -1,
        map: Sequence[tuple[int, int]] | Sequence[Sequence[tuple[int, int]]] | None = None,
        maxMatches: int = 1000000,
        symmetrizeConjugatedTerminalGroups: bool = True,
        weights: Sequence[float] = (),
        numThreads: int = 1,
    ) -> float:
        """
        Calculate the RMSD between two molecules.

        Parameters:
            other (BaseMolFrame):
                The other molecule to compare.
            ignore_H (bool):
                If True, ignore the H atoms in the calculation. Default is False.
            prbId (int):
                The probe(self) molecule id. Default is -1.
            refId (int):
                The reference(other) molecule id. Default is -1.
            map:
                One sequence of (probeAtomId, refAtomId) pairs or several candidate mappings.
                Indices refer to the graphs after hydrogen removal when ignore_H is true.
                If not provided, these will be generated using a substructure search.
            maxMatches (int):
                if map isn't specified, this will be the max number of matches found in a SubstructMatch()
            symmetrizeConjugatedTerminalGroups (bool):
                if set, conjugated terminal functional groups (like nitro or carboxylate) will be considered symmetrically
            weights (Sequence[float]):
                weights for mapping
            numThreads (int):
                number of threads to use
        Returns:
            float: The RMSD value.
        """
        if not isinstance(other, Molecule):
            raise TypeError("RMSD comparison requires another Molecule")

        if not isinstance(ignore_H, (bool, np.bool_)):
            raise TypeError("ignore_H must be a boolean")
        if not isinstance(symmetrizeConjugatedTerminalGroups, (bool, np.bool_)):
            raise TypeError("symmetrizeConjugatedTerminalGroups must be a boolean")
        maxMatches = integer_index(maxMatches, message="maxMatches must be an integer")
        numThreads = integer_index(numThreads, message="numThreads must be an integer")
        if not 0 <= maxMatches < 2**31:
            raise ValueError("maxMatches must be a non-negative RDKit integer")
        if not -(2**31) <= numThreads < 2**31:
            raise ValueError("numThreads must fit a signed 32-bit integer")

        probe = self._require_rdmol()
        reference = other._require_rdmol()
        prbId = _conformer(probe, prbId).GetId()
        refId = _conformer(reference, refId).GetId()
        if ignore_H:
            probe, reference = Chem.RemoveHs(probe), Chem.RemoveHs(reference)
        mappings = _rmsd_atom_maps(map, probe.GetNumAtoms(), reference.GetNumAtoms())
        raw_weights = np.asarray(weights, dtype=object)
        if any(not isinstance(w, Real) or isinstance(w, bool) for w in raw_weights.flat):
            raise ValueError("RMSD weights must be real numbers")
        weight_array = np.asarray(raw_weights, dtype=float)
        count = len(mappings[0]) if mappings else probe.GetNumAtoms()
        if (
            weight_array.shape not in ((0,), (count,))
            or not np.isfinite(weight_array).all()
            or np.any(weight_array <= 0)
        ):
            raise ValueError("RMSD weights must be finite and positive, one per mapped atom")
        return GetBestRMS(
            probe,
            reference,
            prbId=prbId,
            refId=refId,
            map=mappings,
            maxMatches=maxMatches,
            symmetrizeConjugatedTerminalGroups=bool(symmetrizeConjugatedTerminalGroups),
            weights=weight_array.tolist(),
            numThreads=numThreads,
        )

    def _set_provided_topology(self, rdmol: RdMol) -> None:
        """Keep graph details that atom numbers and bond tuples cannot express."""
        if is_suspicious_graph(rdmol):
            self._apply_reconstruction_result(rdmol)
            return
        self._rdmol = Chem.Mol(rdmol)
        self.topology_reconstruction_status = "provided"
        self.__get_topology(rdmol)

    @staticmethod
    def from_rdmol(rdmol: RdMol) -> "Molecule":
        """Copy the graph and its first conformer, leaving absent coordinates empty."""
        return Molecule._from_graph_state(
            rdmol, get_total_charge(rdmol), get_total_multiplicity(rdmol)
        )

    @staticmethod
    def _from_graph_state(rdmol: RdMol, charge: int, multiplicity: int) -> "Molecule":
        molecule = Molecule.model_validate(
            {
                "atoms": [atom.GetAtomicNum() for atom in rdmol.GetAtoms()],
                "coords": (
                    rdmol.GetConformer().GetPositions()
                    if rdmol.GetNumConformers()
                    else np.empty((0, 3))
                )
                * atom_ureg.angstrom,
                "charge": charge,
                "multiplicity": multiplicity,
            }
        )

        molecule._set_provided_topology(rdmol)
        return molecule

    @staticmethod
    def from_coords(
        atom_symbols: Sequence[str | int],
        coords: np.ndarray,
        charge: int = 0,
        multiplicity: int = 1,
        bonds: list[tuple[int, int, int, int]] | None = None,
        formal_charges: list[int] | None = None,
        formal_num_radicals: list[int] | None = None,
    ) -> "Molecule":
        if np.shape(coords) != (len(atom_symbols), 3):
            raise ValueError("Expected one row of coordinates per atom")
        return Molecule.model_validate(
            {
                "atoms": atom_symbols,
                "coords": coords * atom_ureg.angstrom,
                "charge": charge,
                "multiplicity": multiplicity,
            }
            | ({"bonds": bonds} if bonds is not None else {})
            | ({"formal_charges": formal_charges} if formal_charges is not None else {})
            | (
                {"formal_num_radicals": formal_num_radicals}
                if formal_num_radicals is not None
                else {}
            )
        )

    def replace_substituent(
        self,
        query: str | RdMol,
        replacement: str | RdMol,
        bind_idx: int | None = None,
        replace_all=False,
        attempt_num=10,
        crowding_threshold=0.75,
        angle_split=10,
        randomSeed=114514,
        start_idx: int | None = None,
        end_idx: int | None = None,
        *,
        stereo_policy: StereoPolicy = "preserve",
    ) -> "Molecule":
        """
        Replace the substituent with the given SMARTS. The substituent is defined by the query_smi,
        and the new substituent is defined by the replacement_smi.

        Parameters:
            query (str | RdMol):
                The SMARTS or Mol object to query the substituent in the original molecule.
            replacement (str | RdMol):
                The SMILES or Mol object of the new substituent. It must
                contain one RDKit ``[*]`` attachment marker.
            bind_idx (int):
                The atom index on the retained scaffold to which the substituent is attached.
                Use it to disambiguate multiple pendant matches.
            replace_all (bool):
                If True, replace all the substituent queried in the original molecule.
            attempt_num (int):
                Max attempt times to replace the substituent. Each time a new substituent conformation
                will be used for substitution.
            crowding_threshold (float):
                The threshold of crowding. If the new substituent is too crowded
                `d(a-b) < threshold * (R(a)+R(b))`, the substitution will be rejected.
            angle_split (int):
                Decide how many equal parts of 360° you want to divide. The larger the number the finer
                the rotation will be attempted but the slower the calculation will be.
            randomSeed (int):
                The random seed.
            start_idx (int):
                If both `start_idx` and `end_idx` are specified, simply ignore the `query`, break the
                key between `start_idx` and `end_idx` and replace the base group where `end_idx` is located
            end_idx (int):
                If both `start_idx` and `end_idx` are specified, simply ignore the `query`, break the
                key between `start_idx` and `end_idx` and replace the base group where `end_idx` is located
            stereo_policy (str):
                Double-bond stereo policy: "preserve", "E", "Z", or "any".

        Returns:
            Molecule: The new molecule with the substituent replaced.
        """
        new_mol = replace_substituent(
            self._require_rdmol(),
            query=query,
            replacement=replacement,
            bind_idx=bind_idx,
            replace_all=replace_all,
            attempt_num=attempt_num,
            crowding_threshold=crowding_threshold,
            angle_split=angle_split,
            randomSeed=randomSeed,
            start_idx=start_idx,
            end_idx=end_idx,
            stereo_policy=stereo_policy,
        )
        return self.from_rdmol(new_mol)

    def reset_atom_index(
        self,
        mapping_smarts: str | None = None,
        *,
        mapping_indice: Sequence[int] | None = None,
    ) -> Optional["Molecule"]:
        """
        Reset the atom index of the molecule according to the mapping SMARTS.

        Parameters:
            mapping_smarts (str):
                The SMARTS to query the molecule substructure.
                The queried atoms will be renumbered and placed at the beginning of all atoms according
                to the order of the atoms in SMARTS. The relative order of the remaining atoms remains unchanged.
            mapping_indice (Sequence[int]):
                The indices of the atoms to be renumbered. The relative order of the remaining atoms
                remains unchanged.
                e.g. atoms = [0, 1, 2, 3, 4, 5]; mapping = [3, 5, 4] means the first atom in the new
                molecule is mapped to the third atom in the original molecule,
                the second atom is mapped to the first atom, and the third atom is mapped to the second
                atom. Result is [3, 5, 4, 0, 1, 2].
        Returns:
            Molecule: The new Molecule with the atom index reset.
        """
        graph = self._require_rdmol()
        if mapping_smarts is not None:
            smarts = Chem.MolFromSmarts(mapping_smarts)
            if smarts is None or not graph.HasSubstructMatch(smarts):
                raise ValueError(
                    f"Failed to match {self.to_canonical_SMILES()} with {mapping_smarts}"
                )
            mappings: list[Sequence[int]] = graph.GetSubstructMatches(smarts)
            if len(mappings) > 1:
                moloplogger.warning(
                    f"Multiple matches found in {self.to_canonical_SMILES()} with {mapping_smarts}, using the first one"
                )
            mapping = mappings[0]
        elif mapping_indice is not None:
            mapping = mapping_indice
        else:
            return None
        return self._from_graph_state(
            reset_atom_index(graph, mapping), self.charge, self.multiplicity
        )

    def standard_orient(
        self,
        anchor_list: Sequence[int],
    ) -> "Molecule":
        """
        Depending on the input `idx_list`, `translate_anchor`, `rotate_anchor_to_axis`, and
        `rotate_anchor_to_plane` are executed in order to obtain the normalized oriented molecule.

        Sub-functions:
            - `translate_anchor`: Translate the entire molecule so that the specified atom reaches
                the origin.
            - `rotate_anchor_to_axis`: Rotate the specified second atom along the axis passing through
                the origin so that it reaches the positive half-axis of the X-axis.
            - `rotate_anchor_to_plane`: Rotate along the axis passing through the origin so that the
                specified third atom reaches quadrant 1 or 2 of the XY plane.

        Parameters:
            anchor_list (Sequence[int]):
                A Sequence of indices of the atoms to be translated to origin, rotated to X axis,
                    and rotated again to XY face:

            - If length is 1, execute `translate_anchor`
            - If length is 2, execute `translate_anchor` and `rotate_anchor_to_axis`
            - If length is 3, execute `translate_anchor`, `rotate_anchor_to_axis` and `rotate_anchor_to_plane`
            - If the length of the input `anchor_list` is greater than 3, subsequent atomic numbers are not considered.
        Returns:
            BaseMolFrameParser: The new parser.
        """
        mol = Chem.RWMol(self._require_rdmol())
        standard_orient(mol, anchor_list, conformer_id=-1)
        return self._from_graph_state(mol, self.charge, self.multiplicity)

    def to_summary_dict(self, brief: bool = True, **kwargs) -> SummaryDict:
        return {
            summary_column("General", "Charge"): self.charge,
            summary_column("General", "Multiplicity"): self.multiplicity,
            summary_column("General", "CanonicalSMILES"): self.to_canonical_SMILES(),
            summary_column("General", "NumAtoms"): len(self.atoms),
        }

    def _render(self, **kwargs) -> str | FileBundle:
        """Render one record. A bare molecule defaults to canonical SMILES."""
        return self.to_canonical_SMILES()

    def to_internal_coords(self) -> InternalCoords:
        """
        Convert the cartesian coordinates to internal coordinates.

        Returns:
            Molecule: The new Molecule with internal coordinates.
        """
        return InternalCoords.from_cartesian_coords(self.atom_symbols, self.coords)

    def to_XYZ(self) -> str:
        from molop.io.codecs.xyz_codec import render_molecule_xyz

        # Untracked NumPy views can bypass _TrackedArray.__setitem__.
        _check_coordinates(self.coords, len(self.atoms))
        return render_molecule_xyz(self.atom_symbols, self.coords)


_DEFAULT_TOPOLOGY_BATCH_SIZE = 256


def reconstruct_topologies_batch(
    molecules: Iterable[Molecule],
    *,
    backend: Literal["cpp", "python"] | None = None,
    reconstruction_failure_policy: Literal["raise", "return_suspicious"] | None = None,
    make_dative_bonds: bool | None = None,
    make_stereochemistry: bool | None = None,
    max_workers: int | None = None,
    queue_size: int = 16,
    ordered: bool = False,
    raise_on_error: bool = False,
    batch_size: int = _DEFAULT_TOPOLOGY_BATCH_SIZE,
    retain_results: bool = True,
) -> list[ReconstructionBatchResult]:
    """Reconstruct coordinate-only molecules through MolGR's native batch API.

    The native C++ backend owns its worker pool.  This helper deliberately
    gathers all eligible molecules in the calling process instead of invoking
    :mod:`joblib` once per molecule, which would create nested native pools.
    Results are returned in the input molecule order even when the native
    iterator is configured for unordered completion.
    """

    if max_workers is not None:
        max_workers = integer_index(max_workers, message="max_workers must be an integer")
        if max_workers < 1:
            raise ValueError("max_workers must be >= 1 when provided")
    queue_size = integer_index(queue_size, message="queue_size must be an integer")
    batch_size = integer_index(batch_size, message="batch_size must be an integer")
    if queue_size < 1:
        raise ValueError("queue_size must be >= 1")
    if batch_size < 1:
        raise ValueError("batch_size must be >= 1")
    if is_loky_worker():
        raise RuntimeError(
            "MolGR topology reconstruction is forbidden in a loky worker; "
            "prewarm the topology in the parent process first."
        )

    completed: list[tuple[int, ReconstructionBatchResult]] = []
    molecule_iter = iter(molecules)
    input_index = 0
    while chunk := list(islice(molecule_iter, batch_size)):
        # Preserve each object's first input position for request IDs and
        # result ordering, even when a frame occurs more than once.
        unique_molecules: dict[int, tuple[int, Molecule]] = {}
        for index, molecule in enumerate(chunk, start=input_index):
            if isinstance(molecule, Molecule):
                unique_molecules.setdefault(id(molecule), (index, molecule))
        input_index += len(chunk)

        # Lock acquisition is deterministic across concurrent batch calls.
        # The locks remain held while native work applies its results, so a
        # concurrent lazy reader waits for the completed cache instead of
        # observing a transient ``None``.
        with ExitStack() as molecule_locks:
            for key in sorted(unique_molecules):
                _, molecule = unique_molecules[key]
                molecule_locks.enter_context(molecule._topology_lock)

            candidates: list[tuple[int, Molecule, ReconstructionOptions]] = []
            for index, molecule in unique_molecules.values():
                # Existing graphs and previously attempted lazy reconstructions
                # remain untouched; callers can construct a fresh model to retry.
                molecule._ensure_structure_state_current()
                if molecule._rdmol is not None or molecule.bonds or not molecule.atoms:
                    continue
                if molecule.topology_reconstruction_status is not None:
                    continue

                options = molecule._resolve_reconstruction_options(
                    backend=backend,
                    reconstruction_failure_policy=reconstruction_failure_policy,
                    make_dative_bonds=make_dative_bonds,
                    make_stereochemistry=make_stereochemistry,
                )
                candidates.append((index, molecule, options))

            if not candidates:
                continue

            pending = {index: (molecule, options) for index, molecule, options in candidates}
            tasks: list[TopologyReconstructionTask] = []
            for index, molecule, options in candidates:
                try:
                    tasks.append(
                        TopologyReconstructionTask(
                            index=index,
                            xyz_block=molecule.to_XYZ(),
                            total_charge=molecule.charge,
                            spin_multiplicity=molecule.multiplicity,
                            options=options,
                        )
                    )
                except BaseException as error:
                    molecule._record_topology_failure(error=error, stage="input.xyz")
                    raise

            # Freeze the effective configuration once per native group. Publish
            # it only on frames with a verdict, so an early stop cannot change
            # the settings used when a pending frame is retried.
            group_hashes: dict[ReconstructionOptions, str] = {}

            def capture_group_config(
                batch_tasks: Sequence[TopologyReconstructionTask],
                hashes: dict[ReconstructionOptions, str] = group_hashes,
            ) -> None:
                options = batch_tasks[0].options
                hashes[options] = _reconstruction_config_hash(options)

            def record_attempt(
                index: int,
                entries: dict[int, tuple[Molecule, ReconstructionOptions]] = pending,
                hashes: dict[ReconstructionOptions, str] = group_hashes,
            ) -> Molecule:
                model, options = entries[index]
                model._record_topology_reconstruction_provenance(options, hashes.get(options))
                return model

            try:
                effective_max_workers = (
                    None if max_workers is None else molopconfig.set_molgr_n_jobs(max_workers)
                )
                result_stream = iter_reconstruct_topology_tasks(
                    tasks,
                    max_workers=effective_max_workers,
                    queue_size=queue_size,
                    ordered=ordered,
                    raise_on_error=raise_on_error,
                    config=MOLGR_CONFIG,
                    default_worker_count=molopconfig.effective_molgr_max_jobs,
                    configured_max_threads=MOLGR_CONFIG.cpp_backend.max_threads,
                    platform_name=sys.platform,
                    batch_iterator=iter_xyz_to_rdmol_batch,
                    native_guard=native_reconstruction_guard,
                    worker_process_checker=is_loky_worker,
                    on_batch_started=capture_group_config,
                )
                try:
                    for item_index, result in result_stream:
                        result = record_attempt(item_index)._apply_batch_reconstruction_result(
                            result
                        )
                        del pending[item_index]
                        if retain_results:
                            completed.append((item_index, result))
                finally:
                    close_result_stream = getattr(result_stream, "close", None)
                    if callable(close_result_stream):
                        close_result_stream()
            except NativeReconstructionConcurrencyError:
                # A temporary process-boundary conflict must leave every model
                # retryable and must not record partial provenance.
                raise
            except ReconstructionError as error:
                # With raise_on_error MolGR stops at the failed request. Other
                # pending inputs have no verdict and must remain retryable.
                request_id = getattr(error.request, "request_id", None)
                for item_index in pending:
                    if str(item_index) == request_id:
                        record_attempt(item_index)._record_topology_failure(error=error)
                        break
                raise
            except BaseException as error:
                for item_index in pending:
                    record_attempt(item_index)._record_topology_failure(
                        error=error, stage="batch.iterator"
                    )
                raise

            # An exhausted iterator with missing results is malformed. Record
            # all gaps before reporting the protocol error to a strict caller.
            for item_index in pending:
                record_attempt(item_index)._record_topology_failure(
                    stage="batch.iterator",
                    message=f"MolGR batch returned no result for request {item_index}.",
                )
            if pending and raise_on_error:
                raise RuntimeError(f"MolGR batch returned no result for requests {list(pending)}.")

    if not retain_results:
        return []
    completed.sort(key=lambda item: item[0])
    return [result for _, result in completed]
