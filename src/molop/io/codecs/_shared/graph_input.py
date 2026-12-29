"""Finite molecular graph inputs shared by graph writers."""

from __future__ import annotations

from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from copy import copy
from dataclasses import dataclass, field
from functools import cached_property, partial
from inspect import getattr_static
from math import isfinite
from types import MemberDescriptorType
from typing import Any, Literal

import numpy as np
from openbabel import openbabel as ob
from openbabel import pybel
from rdkit import Chem

from molop.config import molopconfig
from molop.io.base_models.data_classes.periodic_cell import PeriodicCell, _validate_pbc
from molop.io.base_models.Molecule import GRAPH_IDENTIFIERS, Molecule
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_types import _DeferredGraph
from molop.io.codecs._export.prepared import immediately_rendering, sending_to_worker
from molop.io.codecs._shared.export_diagnostics import StoredFields, has_items
from molop.io.codecs._shared.frame_data import (
    atom_paths,
    borrowed_cartesian_positions,
    cartesian_positions,
    frame_atom_sequence,
    frame_atoms,
    frame_fields,
)
from molop.io.codecs.writer_requirements import (
    ATOMS,
    BOND_PROPERTIES,
    COORDS,
    GRAPH,
    STATE,
    WriterMode,
)
from molop.io.export_report import record_writer_mode
from molop.structure.topology import (
    _iter_checked_bond_records,
    build_mol_from_atoms_and_bonds,
    get_total_charge,
    get_total_multiplicity,
)
from molop.structure.topology_reconstruction import (
    ReconstructionDiagnostics,
    ReconstructionFailureCode,
    ReconstructionOptions,
    is_suspicious_graph,
)
from molop.utils.arrays import iter_array_pairs
from molop.utils.functions import integer_index
from molop.utils.types import PintArrayNx3


# An optional state checks the bond-table representation and can specify
# a lower spin coupling. Already materialized graphs carry their own state.
GRAPH_OPTION_HELP = {"engine": "Rendering backend used to generate the target format."}
GRAPH_MODES = (
    WriterMode("graph", (GRAPH,), (COORDS, STATE), extra_args=("engine",)),
    WriterMode("infer", (ATOMS, COORDS, STATE), extra_args=("engine",)),
)


_GRAPH_INPUTS = GRAPH.paths | STATE.paths | COORDS.paths
_CONTACT_INPUTS = {"cell", "pbc", "periodic_bonds.image_shift"}
_PROVIDER_INPUTS = STATE.paths | COORDS.paths | {"bonds", *BOND_PROPERTIES}
_INFERENCE_OPTIONS = {
    "topology_reconstruction_backend",
    "topology_reconstruction_failure_policy",
    "topology_make_dative_bonds",
    "topology_make_stereochemistry",
}
_FAILURE_HINTS = {
    "topology_reconstruction_diagnostics.code",
    "topology_reconstruction_diagnostics.message",
}


def rejected_graph(source: StoredFields) -> bool:
    """Check the stored verdict before consulting optional graph providers."""
    return getattr(source, "topology_reconstruction_status", None) in (
        "failed",
        "suspicious_fallback",
    )


def graph_dependencies(
    source: StoredFields,
    *,
    include_positions: bool,
    prefer_openbabel: bool = False,
    external_provider: bool = False,
    override_state: frozenset[str] = frozenset(),
    reset_inference: bool = False,
    paths: frozenset[str] = _GRAPH_INPUTS,
) -> frozenset[str]:
    """Narrow the mode's graph inputs using the same priority as prepare_graph.

    Keep higher-priority selectors even when empty. A lazy provider can return
    None at execution, so its fallback still participates in the check.
    A native coordinate resolver supersedes cached inferences, never a
    supplied graph.
    """
    status = getattr(source, "topology_reconstruction_status", None)
    if not isinstance(status, str):
        status = None
    active = {"topology_reconstruction_status"}
    atoms = atom_paths(source, ATOMS.paths)
    native = source.is_instance(Molecule)
    if not native:
        # prepare_graph rejects these frames before reading any representation.
        # The shared missing-data handler watches the resulting source advice.
        if status in ("failed", "suspicious_fallback"):
            return paths - (_GRAPH_INPUTS - active)
        # A provider may derive its result from the atom table or state even
        # when a lower-priority, already materialized graph is available.
        if external_provider:
            active.update(atoms, _PROVIDER_INPUTS)
            if "rdmol" in paths:
                paths = paths.union(GRAPH_IDENTIFIERS)
        for name in ("omol", "rdmol") if prefer_openbabel else ("rdmol", "omol"):
            active.add(name)
            if isinstance(source.static(name), (property, cached_property)):
                active.update(atoms, _PROVIDER_INPUTS)
                if name in paths:
                    paths = paths.union(GRAPH_IDENTIFIERS)
                continue
            raw = name == "rdmol" and source.is_instance(Chem.Mol)
            if raw or getattr(source, name, None) is not None:
                # Supplied graphs carry their own charge and spin. Element
                # order is validated only for a separate conformer.
                if include_positions:
                    active.add("coords")
                    if has_items(getattr(source, "coords", None)) or source.is_dynamic("coords"):
                        active.update(atoms)
                selected = paths - (_GRAPH_INPUTS - active)
                # A file can store the RDKit molecule itself as its frame.
                return selected | {""} if raw else selected

    active.update(atoms, ("bonds", *BOND_PROPERTIES))
    bonds = getattr(source, "bonds", None)
    if native:
        # Native geometry edits invalidate even an explicit graph. A cached
        # inference also needs periodic screening when it is exported.
        active.update(COORDS.paths)
        supplied = status == "provided" or (status is None and has_items(bonds))
        private = getattr(source, "__pydantic_private__", None)
        cached = status == "succeeded" or (
            isinstance(private, dict) and private.get("_rdmol") is not None
        )
        if supplied or (cached and not reset_inference):
            active.add("__pydantic_private__._rdmol")
        if not supplied and (status is None or override_state or reset_inference):
            active.update(_INFERENCE_OPTIONS)
    else:
        supplied = status in ("provided", "succeeded") or (
            bonds is not None
            and (
                has_items(bonds)
                or all(has_items(getattr(source, key, None)) for key in BOND_PROPERTIES)
            )
        )
    if include_positions or not supplied:
        active.update(COORDS.paths)
    active.update(STATE.paths if supplied else STATE.paths - override_state)
    if not supplied:
        active.update(_CONTACT_INPUTS)
        if isinstance(getattr(source, "cell", None), PeriodicCell):
            active.remove("pbc")
    if status in ("failed", "suspicious_fallback"):
        active.update(_FAILURE_HINTS)
    return paths - (_GRAPH_INPUTS - active)


def _missing_graph() -> MissingExportData:
    return MissingExportData(
        "A trusted, non-empty molecular graph is required.",
        "graph",
        hint="Supply a molecular graph or molecular coordinates with charge and multiplicity.",
    )


def _check_bond_properties(fields: Mapping[str, Any]) -> None:
    missing = [key for key in BOND_PROPERTIES if not len(fields.get(key, ()))]
    if missing:
        raise MissingExportData(
            f"Missing per-atom data for the supplied bonds: {', '.join(missing)}.",
            *missing,
            hint="Include formal charges and radical counts in the same order as the atoms.",
        )


def check_finite_topology(source: Any) -> None:
    """Do not reconstruct a finite molecule from just one repeat of an extended net."""
    if _needs_contact_search(source):
        _check_cell_contacts(source)


def _needs_contact_search(source: Any) -> bool:
    """Check explicit images immediately, leaving geometric searches to execution."""
    status = getattr(source, "topology_reconstruction_status", None)
    bonds = getattr(source, "bonds", None)
    if status == "provided" or (status is None and bonds is not None and len(bonds)):
        if isinstance(source, Molecule) and source._rdmol is None:
            _check_bond_properties(frame_fields(source, BOND_PROPERTIES))
        return False
    edges = getattr(source, "periodic_bonds", None)
    if edges is not None and len(edges):
        for edge in edges:
            shift = edge.get("image_shift", ()) if isinstance(edge, Mapping) else edge.image_shift
            if any(shift):
                break
        else:
            return False
        raise _periodic_graph_error()
    return True


def _check_cell_contacts(source: Any) -> None:
    if _extends_across_cells(source):
        raise _periodic_graph_error()


def _periodic_graph_error() -> MissingExportData:
    return MissingExportData(
        "Periodic contacts would be lost by reconstructing a finite molecule in one cell.",
        "graph",
        hint=(
            "Check the cross-cell bonds in this periodic structure. "
            "Supply a complete finite graph or use a periodic format."
        ),
    )


def _extends_across_cells(source: Any) -> bool:
    """Screen unlabeled cells using the same contacts as infer_periodic_bonds()."""
    cell = getattr(source, "cell", None)
    if cell is None:
        return False
    from molop.io.base_models.data_classes.periodic_topology import (
        PeriodicTopology,
        _ContactLimitExceeded,
        _search_periodic_bonds,
    )

    if not isinstance(cell, PeriodicCell):
        cell = PeriodicCell(vectors=cell, pbc=getattr(source, "pbc", None))
    if not cell.pbc or not any(cell.pbc):
        return False
    coords = getattr(source, "coords", None)
    atoms = frame_atoms(source)
    if coords is None or not len(coords) or not atoms:
        return False
    try:
        # A finite component cannot contain two different images of one
        # index. The bound also avoids enumerating tiny-cell self images.
        edges = _search_periodic_bonds(
            atoms,
            cartesian_positions(coords),
            cell,
            cutoff=None,
            scale=1.2,
            max_coordination=len(atoms) - 1,
        )
    except _ContactLimitExceeded:
        return True
    if not any(any(edge.image_shift) for edge in edges):
        return False
    return PeriodicTopology(n_atoms=len(atoms), pbc=cell.pbc, bonds=edges).dimensionality > 0


def _graph_positions(source: Any, count: int, numbers: Iterable[int]) -> PintArrayNx3 | None:
    coords = getattr(source, "coords", None)
    if coords is None or not len(coords):
        return None
    positions = borrowed_cartesian_positions(coords)
    atoms = frame_atom_sequence(source)
    if len(positions) != count or (
        atoms and (len(atoms) != count or any(a != b for a, b in zip(atoms, numbers, strict=True)))
    ):
        raise ValueError("Frame coordinates and elements must match the graph in atom order")
    return positions


def graph_with_positions(source: Any, graph: Chem.Mol) -> Chem.Mol:
    """Attach separate frame coordinates to an explicitly supplied graph on a copy."""
    positions = _graph_positions(
        source, graph.GetNumAtoms(), (a.GetAtomicNum() for a in graph.GetAtoms())
    )
    return _attach_rdkit_positions(graph, positions)


def _attach_rdkit_positions(graph: Chem.Mol, coords: PintArrayNx3 | None) -> Chem.Mol:
    if coords is None:
        return graph
    positions = np.asarray(coords.m_as("angstrom"))
    if len(positions) != graph.GetNumAtoms():
        raise ValueError("Frame coordinates and elements must match the graph in atom order")
    # An existing 2D depiction may also be exposed through the frame's
    # coordinates. Rebuilding an identical conformer would label it as 3D.
    if graph.GetNumConformers() and all(
        np.allclose(a, b, rtol=0, atol=1e-12)
        for a, b in iter_array_pairs(positions, graph.GetConformer().GetPositions())
    ):
        return graph
    result = Chem.Mol(graph)
    result.RemoveAllConformers()
    conformer = Chem.Conformer(len(positions))
    for i, point in enumerate(positions):
        conformer.SetAtomPosition(i, tuple(map(float, point)))
    result.AddConformer(conformer)
    return result


def _openbabel_graph(graph: Any) -> pybel.Molecule:
    """Accept either Pybel's wrapper or a raw OBMol as the omol field."""
    mol = graph if isinstance(graph, ob.OBMol) else getattr(graph, "OBMol", None)
    if not isinstance(mol, ob.OBMol) or not mol.NumAtoms():
        raise _missing_graph()
    return pybel.Molecule(mol)


def omol_with_positions(source: Any, graph: Any) -> pybel.Molecule:
    """Keep Open Babel metadata and stereo while updating a detached conformer."""
    original = _openbabel_graph(graph)
    mol = original.OBMol
    positions = _graph_positions(
        source, mol.NumAtoms(), (a.GetAtomicNum() for a in ob.OBMolAtomIter(mol))
    )
    return _attach_openbabel_positions(original, positions)


def _attach_openbabel_positions(
    graph: pybel.Molecule, coords: PintArrayNx3 | None
) -> pybel.Molecule:
    result = pybel.Molecule(ob.OBMol(graph.OBMol))
    mol = result.OBMol
    if coords is None:
        return result
    positions = np.asarray(coords.m_as("angstrom"))
    if len(positions) != mol.NumAtoms():
        raise ValueError("Frame coordinates and elements must match the graph in atom order")
    if mol.GetDimension() == 2 and all(
        abs(value - ref) <= 1e-12
        for atom, point in zip(ob.OBMolAtomIter(mol), positions, strict=True)
        for value, ref in zip(point, (atom.GetX(), atom.GetY(), atom.GetZ()), strict=True)
    ):
        return result
    for atom, point in zip(ob.OBMolAtomIter(mol), positions, strict=True):
        atom.SetVector(*map(float, point))
    mol.SetDimension(3)
    return result


def _from_bond_table(atoms: Sequence[int], fields: Mapping[str, Any]) -> Molecule:
    """Derive a missing state from the given graph before model defaults can mask it."""
    coords = fields.get("coords")
    graph = build_mol_from_atoms_and_bonds(
        atoms,
        fields["bonds"],
        fields["formal_charges"],
        fields["formal_num_radicals"],
        coords=None if coords is None else coords.m_as("angstrom"),
    )
    charge = get_total_charge(graph)
    parallel = get_total_multiplicity(graph)
    frame = Molecule._from_graph_state(
        graph, fields.get("charge", charge), fields.get("multiplicity", parallel)
    )
    if frame.charge != charge:
        raise ValueError("The total charge disagrees with the supplied formal charges")
    if frame.multiplicity > parallel or (parallel - frame.multiplicity) % 2:
        raise ValueError("The multiplicity disagrees with the supplied radical counts")
    return frame


def _provided_graph(fields: Mapping[str, Any]) -> bool:
    status = fields["topology_reconstruction_status"]
    return status == "provided" or (status is None and bool(fields["bonds"]))


def _has_provided_graph(source: Molecule) -> bool:
    return _provided_graph(source._current_structure_fields())


def native_graph_mode(source: Molecule, modes: tuple[WriterMode, ...]) -> WriterMode:
    """A cached reconstruction still depends on the inference inputs."""
    provided, infer = modes
    return provided if _has_provided_graph(source) else infer


def _graph_state_frame(
    source: Molecule, state: Mapping[str, object], *, projected: Molecule | None = None
) -> Molecule:
    """Isolate an inference for a different electronic state, including failed caches."""
    if _has_provided_graph(source):
        return source
    changes = {
        name: integer_index(value, message=f"{name} must be an integer")
        for name in STATE.attributes
        if (value := state.get(name)) is not None
    }
    if all(getattr(source, name) == value for name, value in changes.items()):
        return source
    if projected is not None:
        return projected
    # Assignment invalidates only the copy's derived topology. Keep the native
    # reconstruction configuration without duplicating large calculation results.
    projected = source.model_copy()
    projected._bind_structure_trackers()
    for name, value in changes.items():
        setattr(projected, name, value)
    return projected


def _native_graph_source(
    source: Molecule, inference: Molecule | None, *, prepared: bool = False
) -> Molecule:
    if inference is None or _has_provided_graph(source):
        return source
    if source.atoms != inference.atoms or not _same_geometry(source.coords, inference.coords):
        # An edited native block can supersede the common Cartesian fields.
        return inference
    if (source.charge, source.multiplicity) == (inference.charge, inference.multiplicity):
        return source
    return _graph_state_frame(
        source, frame_fields(inference, STATE.attributes), projected=inference if prepared else None
    )


def _same_geometry(left: PintArrayNx3, right: PintArrayNx3) -> bool:
    """Compare physical positions without allocating either converted array."""
    if left is right:
        return True
    if left.shape != right.shape:
        return False
    for a, b in iter_array_pairs(left.m, right.m):
        lhs = type(left)(a, left.units).m_as("angstrom")
        rhs = type(right)(b, right.units).m_as("angstrom")
        if not np.allclose(lhs, rhs, rtol=0, atol=1e-10):
            return False
    return True


def _supplied_bonds(source: object, status: str | None) -> tuple[dict[str, Any], bool]:
    fields = frame_fields(source, ("bonds", *BOND_PROPERTIES))
    supplied = status in {"provided", "succeeded"} or (
        "bonds" in fields
        and (len(fields["bonds"]) > 0 or all(len(fields.get(key, ())) for key in BOND_PROPERTIES))
    )
    return fields, supplied


def _require_table(fields: dict[str, Any]) -> None:
    if "bonds" not in fields:
        raise MissingExportData(
            "A topology status alone does not supply a bond table.",
            "bonds",
            hint="Supply a graph or an explicit bond list, including [] for no bonds.",
        )
    _check_bond_properties(fields)


def graph_frame(
    source: Any,
    *,
    modes: tuple[WriterMode, ...] = GRAPH_MODES,
    inference: Molecule | None = None,
    unavailable: Literal["rdmol", "omol"] | None = None,
) -> Molecule:
    """Use an existing graph first. Only infer connectivity for a complete molecule."""
    provided, infer = modes
    include_positions = "coords" in provided.optional_fields
    if isinstance(source, Molecule):
        # Retain native caching, reconstruction options and failure diagnostics.
        record_writer_mode(native_graph_mode(source, modes))
        check_finite_topology(source)
        return _native_graph_source(source, inference)
    status = getattr(source, "topology_reconstruction_status", None)
    if status in {"failed", "suspicious_fallback"}:
        raise _missing_graph()
    # CML tries the selected backend's native object first. A missing
    # representation can be a lazy property, so do not request it twice.
    graph = source if isinstance(source, Chem.Mol) else None
    if graph is None and unavailable != "rdmol":
        graph = getattr(source, "rdmol", None)
    if (
        graph is None
        and unavailable != "omol"
        and (omol := getattr(source, "omol", None)) is not None
    ):
        from molop.structure.FormatConverter import omol_to_rdmol_by_graph

        record_writer_mode(provided)
        graph = omol_to_rdmol_by_graph(_openbabel_graph(omol))
        if graph is None:
            raise _missing_graph()
    if not provided.missing_fields({"rdmol": graph}):
        record_writer_mode(provided)
        if not isinstance(graph, Chem.Mol) or not graph.GetNumAtoms() or is_suspicious_graph(graph):
            raise _missing_graph()
        return Molecule.from_rdmol(
            graph_with_positions(source, graph) if include_positions else graph
        )

    fields, supplied = _supplied_bonds(source, status)
    record_writer_mode(provided if supplied else infer)
    if supplied:
        _require_table(fields)
        fields.update(frame_fields(source, STATE.attributes))
    else:
        check_finite_topology(source)
        if inference is not None:
            return inference
        fields.update(frame_fields(source, STATE.attributes))
        if infer.missing_fields(fields, groups=("state",)):
            raise _missing_graph()
    atoms = frame_atoms(source)
    if not atoms:
        raise _missing_graph()
    coords = getattr(source, "coords", None) if include_positions or not supplied else None
    if coords is not None and len(coords):
        fields["coords"] = cartesian_positions(coords)
    if not supplied and infer.missing_fields({"atoms": atoms, **fields}):
        raise _missing_graph()
    if supplied:
        return _from_bond_table(atoms, fields)
    return _fallback_inference(Molecule.model_validate({"atoms": atoms, **fields}))


class _CellMolecule(Molecule):
    """Keep the geometry used by both periodic screening and reconstruction."""

    cell: PeriodicCell | None
    pbc: tuple[bool, bool, bool] | None


@dataclass(frozen=True, slots=True, repr=False)
class GraphFields:
    """References for the graph checks that can run before materialization."""

    atoms: Sequence[int]
    bonds: Sequence[tuple[int, int, int, int]]
    formal_num_radicals: Sequence[int]
    multiplicity: int
    _rdmol: Chem.Mol | None = None


@dataclass(frozen=True, slots=True)
class _GraphAtomNumbers:
    """Expose a graph's atom order without building a second atom list."""

    graph: Chem.Mol

    def __len__(self) -> int:
        return self.graph.GetNumAtoms()

    def __iter__(self) -> Iterator[int]:
        return (atom.GetAtomicNum() for atom in self.graph.GetAtoms())


@dataclass(slots=True, repr=False)
class GraphPlan:
    """Bind references now and create the private working molecule only at execution."""

    binding: _DeferredGraph = field(default_factory=_DeferredGraph)
    available: Molecule | GraphFields | Chem.Mol | None = None
    deferred: Callable[[], Molecule] | None = None
    openbabel: pybel.Molecule | None = None
    positions: PintArrayNx3 | None = None
    track: bool = False
    checks: tuple[Callable[[], None], ...] = ()
    in_process: bool = False

    @property
    def atoms(self) -> Sequence[int] | _GraphAtomNumbers | None:
        """Expose the order of a supplied graph to a writer with its own geometry."""
        if isinstance(self.available, Chem.Mol):
            return _GraphAtomNumbers(self.available)
        if self.available is not None:
            return self.available.atoms
        return None

    @property
    def graph_frames(self) -> tuple[_DeferredGraph, ...]:
        return (self.binding,) if self.track else ()

    @property
    def before_graph(self) -> tuple[Callable[[], None], ...]:
        # Bind native graphs in the parent before passing a job to a worker.
        # Molecule's pickle protocol retains RDKit properties and precision.
        if self.deferred is not None and not self.in_process:
            return (self._bind,)
        return self.checks

    def _bind(self) -> None:
        if self.deferred is not None:
            self.binding.frame = self.deferred()
            self.deferred = None
            self.available = None

    def materialize_openbabel(self) -> pybel.Molecule:
        assert self.openbabel is not None
        return _attach_openbabel_positions(self.openbabel, self.positions)

    def materialize(self) -> Molecule:
        self._bind()
        if self.openbabel is not None:
            from molop.structure.FormatConverter import omol_to_rdmol_by_graph

            graph = omol_to_rdmol_by_graph(self.materialize_openbabel())
            if graph is None or not graph.GetNumAtoms() or is_suspicious_graph(graph):
                raise _missing_graph()
            return Molecule.from_rdmol(graph)
        assert isinstance(self.binding.frame, Molecule)
        return self.binding.frame


def _inference_rejection(
    atoms: Sequence[int],
    coords: Any,
    charge: int,
    multiplicity: int,
    backend: str,
    *,
    deferred_coords: bool,
) -> ReconstructionDiagnostics | None:
    """Reject incomplete geometry and impossible spin before solving any coordinates."""
    if not atoms:
        # A completely empty frame has no reconstruction attempt to diagnose.
        return None
    if not deferred_coords and (coords is None or len(coords) != len(atoms)):
        # Preserve the failure previously reported by the geometry serializer.
        message = "XYZ requires coordinates for every atom"
        return ReconstructionDiagnostics(
            code=ReconstructionFailureCode.BACKEND_EXCEPTION,
            stage="export.preflight",
            backend=backend,
            message=message,
            cause_type="ValueError",
            cause_message=message,
        )
    electrons = sum(atoms) - charge
    paired = electrons - (multiplicity - 1)
    if paired >= 0 and paired % 2 == 0:
        return None
    return ReconstructionDiagnostics(
        code=ReconstructionFailureCode.INVALID_ELECTRONIC_TARGET,
        stage="export.preflight",
        backend=backend,
        message=(
            f"The electron count ({electrons}) is incompatible with "
            f"the spin multiplicity ({multiplicity})."
        ),
    )


def _fallback_inference(
    frame: Molecule, resolve_coordinates: Callable[[], Any] | None = None
) -> Molecule:
    """Apply the same guards when a lazy graph getter returns no graph at execution."""
    rejection = _inference_rejection(
        frame.atoms,
        frame.coords,
        frame.charge,
        frame.multiplicity,
        frame._resolve_reconstruction_options().backend,
        deferred_coords=resolve_coordinates is not None,
    )
    if rejection is not None:
        frame._record_topology_failure(status=rejection)
    elif resolve_coordinates is not None:
        frame.coords = cartesian_positions(resolve_coordinates())
    return frame


def _prepare_inference(
    source: object,
    fields: dict[str, Any],
    *,
    live: Molecule | None = None,
    resolve_coordinates: Callable[[], Any] | None = None,
    cached: Chem.Mol | None = None,
) -> GraphPlan:
    status = fields.get("topology_reconstruction_status")
    pending = status is None
    track = pending or status in {"failed", "suspicious_fallback"}
    rejection = None
    if pending:
        options = (
            source._resolve_reconstruction_options()
            if isinstance(source, Molecule)
            else ReconstructionOptions(
                molopconfig.graph_reconstruction_backend,
                molopconfig.reconstruction_failure_policy,
                molopconfig.make_dative_bonds,
                molopconfig.make_stereochemistry,
            )
        )
        rejection = _inference_rejection(
            fields["atoms"],
            fields.get("coords"),
            fields["charge"],
            fields["multiplicity"],
            options.backend,
            deferred_coords=resolve_coordinates is not None,
        )
        if rejection is not None and not immediately_rendering():
            if rejection.code != ReconstructionFailureCode.INVALID_ELECTRONIC_TARGET:
                raise _missing_graph()
            raise MissingExportData(
                "The electron count is incompatible with the spin multiplicity.",
                "graph",
                hint="Check the source charge and spin multiplicity.",
            )
        if live is None:
            fields.update(
                topology_reconstruction_backend=options.backend,
                topology_reconstruction_failure_policy=options.failure_policy,
                topology_make_dative_bonds=options.make_dative_bonds,
                topology_make_stereochemistry=options.make_stereochemistry,
            )
    search = rejection is None and _needs_contact_search(source)
    if live is not None:
        checks: tuple[Callable[[], None], ...] = ()
        if rejection is not None:
            checks = (partial(live._record_topology_failure, status=rejection),)
        elif search and getattr(live, "cell", None) is not None:
            checks = (partial(_check_cell_contacts, live),)
        return GraphPlan(
            _DeferredGraph(live), available=None if track else live, track=track, checks=checks
        )

    cell = getattr(source, "cell", None)
    axes = (
        cell.pbc if isinstance(cell, PeriodicCell) else _validate_pbc(getattr(source, "pbc", None))
    )
    if cell is not None or axes is not None:
        if cell is not None and not isinstance(cell, PeriodicCell):
            cell = PeriodicCell(vectors=cell, pbc=axes)
        fields.update(cell=cell, pbc=axes)

    def create() -> Molecule:
        if resolve_coordinates is not None and rejection is None:
            fields["coords"] = cartesian_positions(resolve_coordinates())
        model = _CellMolecule if "cell" in fields else Molecule
        frame = model.model_validate(fields)
        if cached is not None:
            frame._rdmol = cached
        if rejection is not None:
            frame._record_topology_failure(status=rejection)
        elif search and cell is not None:
            _check_cell_contacts(frame)
        return frame

    known = None if track else _known_fields(fields, cached)
    return GraphPlan(available=known, deferred=create, track=track)


def _known_fields(fields: Mapping[str, Any], cached: Chem.Mol | None) -> GraphFields:
    return GraphFields(
        fields["atoms"],
        fields["bonds"],
        fields["formal_num_radicals"],
        fields["multiplicity"],
        cached,
    )


def _prepare_native(
    source: object, selected: Molecule, resolve_coordinates: Callable[[], Any] | None = None
) -> GraphPlan:
    current = selected._current_structure_fields()
    status = current["topology_reconstruction_status"]
    immediate = immediately_rendering()
    live = (
        immediate and not sending_to_worker() and selected is source and resolve_coordinates is None
    )
    failed = status in {"failed", "suspicious_fallback"}
    if not immediate and (failed or not selected.atoms):
        raise _missing_graph()
    supplied = _provided_graph(current)
    cached = selected._rdmol
    fields = {
        key: current[key]
        for key in ("atoms", *STATE.attributes, *BOND_PROPERTIES)
        if current[key] is not None
    }
    if len(selected.coords):
        fields["coords"] = borrowed_cartesian_positions(selected.coords)
    if supplied or status == "succeeded" or (cached is not None and not failed):
        if cached is None:
            _check_bond_properties(fields)
        elif not cached.GetNumAtoms() or is_suspicious_graph(cached):
            raise _missing_graph()
        if live and supplied:
            return GraphPlan(_DeferredGraph(selected), available=selected)
        # The QM annotation step checks its own source permutation. An ordinary
        # graph export consumes only the topology's existing atom order.
        fields["bonds"] = current["bonds"]
        fields["topology_reconstruction_status"] = "provided" if supplied else "succeeded"
        if supplied:

            def provided() -> Molecule:
                frame = Molecule.model_validate(fields)
                frame._rdmol = cached
                return frame

            return GraphPlan(available=_known_fields(fields, cached), deferred=provided)
    elif failed:
        fields["topology_reconstruction_status"] = status
        fields["topology_reconstruction_diagnostics"] = current[
            "topology_reconstruction_diagnostics"
        ]
        cached = None
    return _prepare_inference(
        source,
        fields,
        live=selected if live else None,
        resolve_coordinates=resolve_coordinates,
        cached=cached,
    )


def _atom_values(values: Sequence[int], count: int, name: str) -> int:
    if len(values) != count:
        raise ValueError(f"{name} must have the same length as atoms")
    low, high = (-128, 127) if name == "formal_charges" else (0, 255)
    total = 0
    for item in values:
        value = integer_index(item, message=f"{name} require integers")
        if not low <= value <= high:
            raise ValueError("Formal charge or radical count is outside the RDKit range.")
        total += value
    return total


def _prepare_table(fields: dict[str, Any]) -> GraphPlan:
    # Keep the input records. Sanitization at execution can assign additional
    # radical electrons, so do not insert a missing multiplicity in the table.
    atoms = fields["atoms"]
    count = len(atoms)
    for _ in _iter_checked_bond_records(fields["bonds"], count):
        pass
    charge = _atom_values(fields["formal_charges"], count, "formal_charges")
    parallel = 1 + _atom_values(fields["formal_num_radicals"], count, "formal_num_radicals")
    if fields.get("charge", charge) != charge:
        raise ValueError("The total charge disagrees with the supplied formal charges")
    spin = fields.get("multiplicity", parallel)
    if spin > parallel or (parallel - spin) % 2:
        raise ValueError("The multiplicity disagrees with the supplied radical counts")
    known = GraphFields(atoms, fields["bonds"], fields["formal_num_radicals"], spin)
    return GraphPlan(available=known, deferred=partial(_from_bond_table, atoms, fields))


def _isolated_provider(source: object) -> object:
    """Keep getter caches local without copying arrays or native handles."""
    detached = copy(source)
    # SimpleNamespace's copy protocol omits slots declared by subclasses.
    for cls in type(source).__mro__:
        for name, member in vars(cls).items():
            if (
                isinstance(member, MemberDescriptorType)
                and not hasattr(StoredFields(detached), name)
                and hasattr(StoredFields(source), name)
            ):
                object.__setattr__(detached, name, member.__get__(source))
    return detached


def graph_provider(source: object) -> Callable[[], object]:
    """Defer even a shallow wrapper until a lazy getter actually needs to run."""
    if immediately_rendering():
        return lambda: source
    return partial(_isolated_provider, source)


def lazy_graph_field(source: object, name: str) -> bool:
    """Check whether access to this graph representation runs user code."""
    return isinstance(getattr_static(source, name, None), (property, cached_property))


def _load_provider(
    provider: Callable[[], object],
    modes: tuple[WriterMode, ...],
    inference: Molecule | None,
    resolve_coordinates: Callable[[], Any] | None,
) -> Molecule:
    frame = graph_frame(provider(), modes=modes, inference=inference)
    return _fallback_inference(frame, resolve_coordinates) if frame is inference else frame


def prepare_graph(
    source: object,
    *,
    modes: tuple[WriterMode, ...] = GRAPH_MODES,
    inference: Molecule | None = None,
    prefer_openbabel: bool = False,
    resolve_coordinates: Callable[[], Any] | None = None,
) -> GraphPlan:
    """Check and borrow one selected graph without loading or inferring topology."""
    if resolve_coordinates is not None and inference is None:
        raise ValueError("A coordinate resolver requires an inference target")
    provided, infer = modes
    include_positions = "coords" in provided.optional_fields
    if isinstance(source, Molecule):
        record_writer_mode(native_graph_mode(source, modes))
        if (
            resolve_coordinates is not None
            and inference is not None
            and not _has_provided_graph(source)
        ):
            # An edited internal geometry supersedes both a cached inference
            # and a previous failed attempt. An explicit graph still wins.
            return _prepare_native(source, inference, resolve_coordinates)
        return _prepare_native(source, _native_graph_source(source, inference, prepared=True))
    stored = StoredFields(source)
    status = getattr(stored, "topology_reconstruction_status", None)
    if status in {"failed", "suspicious_fallback"}:
        raise _missing_graph()
    graph = source if isinstance(source, Chem.Mol) else getattr(stored, "rdmol", None)
    omol = getattr(stored, "omol", None)
    if (not prefer_openbabel or omol is None) and (
        lazy_graph_field(source, "rdmol") or (graph is None and lazy_graph_field(source, "omol"))
    ):
        # Preserve the same backend priority as graph_frame even when an
        # alternative eager representation is already stored.
        record_writer_mode(provided)
        return GraphPlan(
            deferred=partial(
                _load_provider,
                graph_provider(source),
                modes,
                inference,
                resolve_coordinates,
            ),
            in_process=True,
        )
    if omol is not None and (graph is None or prefer_openbabel):
        record_writer_mode(provided)
        # Open Babel's SWIG handles cannot cross a process boundary. Converting
        # them just to pickle the check would run chemistry ahead of execution.
        original = _openbabel_graph(omol)
        mol = original.OBMol
        positions = _graph_positions(
            source if include_positions else None,
            mol.NumAtoms(),
            (a.GetAtomicNum() for a in ob.OBMolAtomIter(mol)),
        )
        return GraphPlan(openbabel=original, positions=positions, in_process=True)
    if graph is not None:
        record_writer_mode(provided)
        if not isinstance(graph, Chem.Mol) or not graph.GetNumAtoms() or is_suspicious_graph(graph):
            raise _missing_graph()
        positions = _graph_positions(
            source if include_positions else None,
            graph.GetNumAtoms(),
            (a.GetAtomicNum() for a in graph.GetAtoms()),
        )
        if positions is None and graph.GetNumConformers():
            # GetPositions allocates a second full array. Inspect one point at a time.
            conformer = graph.GetConformer()
            if not all(
                isfinite(component)
                for i in range(graph.GetNumAtoms())
                for component in conformer.GetAtomPosition(i)
            ):
                raise ValueError("Atom coordinates must be finite real numbers")
        return GraphPlan(
            available=graph,
            deferred=lambda: Molecule.from_rdmol(_attach_rdkit_positions(graph, positions)),
        )
    fields, supplied = _supplied_bonds(source, status)
    record_writer_mode(provided if supplied else infer)
    if supplied:
        _require_table(fields)
    elif inference is not None:
        return _prepare_native(source, inference, resolve_coordinates)
    fields.update(frame_fields(source, STATE.attributes))
    for name in STATE.attributes:
        if name in fields:
            fields[name] = integer_index(fields[name], message=f"{name} must be an integer")
    if fields.get("multiplicity", 1) < 1:
        raise ValueError("multiplicity must be positive")
    fields["atoms"] = frame_atom_sequence(source)
    if not fields["atoms"]:
        raise _missing_graph()
    coords = getattr(source, "coords", None) if include_positions or not supplied else None
    if coords is not None and len(coords):
        fields["coords"] = borrowed_cartesian_positions(coords)
        if len(fields["coords"]) != len(fields["atoms"]):
            raise ValueError("Coordinates must contain one finite vector per atom")
    if supplied:
        return _prepare_table(fields)
    if infer.missing_fields(fields):
        raise _missing_graph()
    # Partial per-atom metadata can accompany coordinates even without a
    # bond table. Check its shape and range before deferring the model.
    for key in BOND_PROPERTIES:
        if key in fields and len(fields[key]):
            _atom_values(fields[key], len(fields["atoms"]), key)
    return _prepare_inference(source, fields)
