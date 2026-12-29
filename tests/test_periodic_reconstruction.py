"""Public contract, stopping rules and atomic writes for periodic reconstruction."""

from __future__ import annotations

import inspect
import pickle
from dataclasses import replace
from pathlib import Path
from typing import get_type_hints

import numpy as np
import pytest
from molgr import ReconstructionDiagnostics, ReconstructionError, ReconstructionFailureCode
from molgr.config import CONFIG as MOLGR_CONFIG

from molop import (
    AutoFileParser,
    AutoTextParser,
    PeriodicBond,
    PeriodicCell,
    PeriodicReconstructionAttempt,
    PeriodicReconstructionOptions,
    PeriodicReconstructionResult,
    PeriodicStructure,
    molopconfig,
    reconstruct_periodic_bonds,
)
from molop.io.logic.vasp.structure.frame_models.VASPStructureFileFrame import (
    VASPStructureFileFrameMemory,
)
from molop.structure import topology_reconstruction
from molop.structure.periodic_reconstruction import engine
from molop.unit import atom_ureg
from molop.utils.progressbar import (
    NativeReconstructionConcurrencyError,
    native_reconstruction_guard,
)


DATA = Path(__file__).parent / "test_files"
EDGE = PeriodicBond(i=0, j=0, image_shift=(1, 0, 0))
DOUBLE = EDGE.model_copy(update={"bond_order": 2})


def _chain():
    return PeriodicStructure(
        cell=PeriodicCell(vectors=np.diag([1.29, 8, 10]), pbc=(True, False, False)),
        atoms=["C"],
        coords=[[0.2, 1.5, 2]],
        site_properties={"data": [{"ids": [5, 6]}]},
    )


def _frame(**fields):
    return VASPStructureFileFrameMemory.model_validate(
        {"periodic_structure": _chain(), "coordinate_mode": "direct", **fields}
    )


def _no_run(*args, **kwargs):
    pytest.fail("MolGR should not be called")


def test_public_methods_preserve_source_and_serialize_only_source_sites():
    source = _chain().with_inferred_bonds()
    assert source.periodic_bonds == (EDGE,)
    result = reconstruct_periodic_bonds(source, repeats=np.array([3, 1, 1]))
    assert isinstance(result, PeriodicReconstructionResult)
    assert result.ok and result.converged and not result.issues
    assert result.require_success() is result.structure
    assert result.structure.periodic_bonds == (DOUBLE,)
    assert result.formal_charges == result.radicals == (0,)
    assert [a.repeats for a in result.attempts] == [(3, 1, 1), (5, 1, 1)]
    for attempt in result.attempts:
        assert isinstance(attempt, PeriodicReconstructionAttempt)
        assert attempt.ok and attempt.cap_count == 4 and attempt.bonds == (DOUBLE,)
    assert pickle.loads(pickle.dumps(result)) == result
    record = result.structure.model_dump_json(round_trip=True)
    assert PeriodicStructure.model_validate_json(record) == result.structure
    result.structure.site_properties["data"][0]["ids"].append(1)
    result.structure.coords.m[:] = 0
    assert source == _chain().with_inferred_bonds()


def test_public_signatures_and_runtime_annotations_agree():
    method = _chain().reconstruct_periodic_bonds
    standalone = inspect.signature(reconstruct_periodic_bonds)
    assert set(standalone.parameters) == {
        "structure",
        *PeriodicReconstructionOptions.__annotations__,
    }
    assert (
        list(inspect.signature(method).parameters.values())
        == list(standalone.parameters.values())[1:]
    )
    for api in (reconstruct_periodic_bonds, method, _frame().reconstruct_periodic_bonds):
        assert get_type_hints(api)["return"] is PeriodicReconstructionResult
    assert get_type_hints(PeriodicReconstructionResult)["structure"] is PeriodicStructure


@pytest.mark.parametrize(
    ("options", "field"),
    [
        ({"backend": "rdkit"}, "backend"),
        ({"molgr_backend": "auto"}, "molgr_backend"),
        ({"termination": "guess"}, "termination"),
        ({"check_convergence": 1}, "check_convergence"),
        ({"max_sizes": 0}, "max_sizes"),
        ({"max_atoms": False}, "max_atoms"),
        ({"total_charge": 0.5}, "total_charge"),
        ({"spin_multiplicity": 0}, "spin_multiplicity"),
        ({"repeats": "3x1x1"}, "repeats"),
        ({"repeats": {1, 3, 5}}, "repeats"),
        ({"repeats": [3, 1]}, "repeats"),
        ({"repeats": [3.0, 1, 1]}, "repeats"),
        ({"repeats": [True, 1, 1]}, "repeats"),
        ({"repeats": [4, 1, 1]}, "repeats"),
        ({"repeats": [-1, 1, 1]}, "repeats"),
        ({"repeats": [3, 3, 1]}, "nonperiodic"),
        ({"cutoff": -1.0}, "cutoff"),
        ({"scale": float("nan")}, "scale"),
        ({"inplace": 1}, "inplace"),
    ],
)
def test_invalid_arguments_are_rejected_before_native_work(monkeypatch, options, field):
    monkeypatch.setattr(topology_reconstruction, "reconstruct_single_topology", _no_run)
    with pytest.raises((TypeError, ValueError), match=field):
        _frame().reconstruct_periodic_bonds(**options)


def test_reader_does_not_guess_unknown_periodicity_or_reconstruct_implicitly(monkeypatch):
    monkeypatch.setattr(topology_reconstruction, "reconstruct_single_topology", _no_run)
    water = AutoFileParser(DATA / "cp2kout" / "water.out")[0]
    with pytest.raises(ValueError, match="known periodic axes"):
        water.reconstruct_periodic_bonds()
    energy = AutoFileParser(DATA / "cp2kout" / "geo.out", only_last_frame=True)[0]
    with pytest.raises(ValueError, match="atomic positions"):
        energy.reconstruct_periodic_bonds()
    assert _frame().infer_periodic_bonds() == (EDGE,)
    assert _chain().infer_bonds() == (EDGE,)


def test_failed_or_dry_run_preserves_old_periodic_and_finite_graphs():
    frame = AutoFileParser(DATA / "cp2kinp" / "water.inp")[0]
    assert frame.rdmol is not None
    original = frame.model_dump(round_trip=True, exclude={"periodic_bonds"})
    frame.periodic_bonds = [PeriodicBond(i=0, j=1, bond_order=2)]
    snapshot = frame.periodic_structure
    failed = frame.reconstruct_periodic_bonds()
    assert not failed.ok and failed.issues
    assert failed.formal_charges == failed.radicals == ()
    assert failed.structure == frame.periodic_structure == snapshot
    assert failed.attempts[0].bonds and not failed.attempts[0].ok
    with pytest.raises(ValueError, match="Periodic bond reconstruction failed"):
        failed.require_success()
    # Explicit geometry settings request a fresh scaffold, even for an existing graph.
    preview = frame.reconstruct_periodic_bonds(inplace=False, cutoff=0.11 * atom_ureg.nanometer)
    assert preview.ok and frame.periodic_structure == snapshot
    accepted = frame.reconstruct_periodic_bonds(scale=1.2)
    assert accepted.ok and frame.periodic_structure == preview.structure == accepted.structure
    assert accepted.structure.periodic_bonds == snapshot.infer_bonds()
    assert frame.model_dump(round_trip=True, exclude={"periodic_bonds"}) == original
    frame.coords.m[0, 1] += 0.1
    assert not frame.periodic_bonds


def test_frame_changed_during_calculation_never_receives_stale_edges(monkeypatch):
    frame = _frame()
    project = engine.project_center

    def edit_frame(*args, **kwargs):
        frame.coords.m[0, 2] += 0.25
        return project(*args, **kwargs)

    monkeypatch.setattr(engine, "project_center", edit_frame)
    with pytest.raises(RuntimeError, match="changed"):
        frame.reconstruct_periodic_bonds(check_convergence=False)
    assert not frame.periodic_bonds


@pytest.mark.parametrize(
    "options",
    [{"repeats": (1, 1, 1)}, {"repeats": (10**30 + 1, 1, 1)}, {"max_atoms": 6}],
)
def test_uncovered_centers_and_oversize_clusters_rejected_before_molgr(monkeypatch, options):
    monkeypatch.setattr(topology_reconstruction, "reconstruct_single_topology", _no_run)
    source = _chain().with_bonds((EDGE,))
    result = source.reconstruct_periodic_bonds(**options)
    assert not result.ok and result.converged is False
    assert result.structure == source
    assert any("cluster:" in reason for reason in result.issues)


def test_source_cell_budget_is_checked_before_neighbor_search(monkeypatch):
    source = _chain().supercell((2, 1, 1))
    monkeypatch.setattr(engine, "_search_periodic_bonds", _no_run)
    rejected = source.reconstruct_periodic_bonds(max_atoms=1)
    assert not rejected.ok and not rejected.attempts
    assert "max_atoms" in rejected.issues[0]


@pytest.mark.parametrize("shift", [(0, 0, 0), (2, -3, 0)])
@pytest.mark.parametrize("stored", [False, True])
def test_coincident_sites_are_rejected_before_molgr(monkeypatch, shift, stored):
    monkeypatch.setattr(topology_reconstruction, "reconstruct_single_topology", _no_run)
    vectors = np.array([[4, 0.3, 0], [0.5, 5, -0.4], [0, 0, 8]])
    point = np.array([0.13, 0.7, 0.2])
    source = PeriodicStructure(
        cell=PeriodicCell(vectors=vectors, pbc=(True, True, False)),
        atoms=["He", "He"],
        coords=[point, point + shift @ vectors],
    )
    assert source.infer_bonds() == ()
    if stored:
        source = source.with_bonds([PeriodicBond(i=0, j=1)])
    result = source.reconstruct_periodic_bonds()
    assert not result.ok and not result.attempts and result.structure == source
    assert "coincident sites" in result.issues[0]


def test_overlap_check_respects_periodic_axes_and_mapping_precision():
    source = PeriodicStructure(
        cell=PeriodicCell(vectors=np.eye(3) * 4, pbc=(True, False, False)),
        atoms=["He", "He"],
        coords=[[0, 0, 0], [0, 4, 0]],
    )
    result = source.reconstruct_periodic_bonds()
    assert result.ok and result.structure.periodic_bonds == () and result.formal_charges == (0, 0)
    source.coords.m[1] = [4 - 1e-6, 0, 0]
    rejected = source.reconstruct_periodic_bonds(cutoff=1e-8)
    assert not rejected.ok and "coincident sites" in rejected.issues[0]


def test_hydrogen_cap_cannot_overlap_another_site(monkeypatch):
    monkeypatch.setattr(topology_reconstruction, "reconstruct_single_topology", _no_run)
    source = PeriodicStructure(
        cell=PeriodicCell(vectors=np.diag([1.54, 7, 8]), pbc=(True, False, False)),
        atoms=["C", "He"],
        coords=[[0, 0, 0], [1.09, 0, 0]],
        periodic_bonds=[EDGE],
    )
    result = source.reconstruct_periodic_bonds(check_convergence=False)
    assert not result.ok and result.structure == source
    assert result.attempts[0].cap_count == 2 and "cap overlaps" in result.issues[0]


@pytest.mark.parametrize("side", [0.001, 1.1])
def test_reconstruction_bounds_dense_image_search_without_limiting_geometric_api(monkeypatch, side):
    source = _chain().model_copy(update={"cell": PeriodicCell(vectors=np.eye(3) * side)})
    monkeypatch.setattr(topology_reconstruction, "reconstruct_single_topology", _no_run)
    result = source.reconstruct_periodic_bonds()
    assert not result.ok and not result.attempts and result.structure == source
    assert "coordination" in result.issues[0]
    if side == 1.1:
        # The unconstrained distance search still reports all six axial
        # neighbors and the twelve face diagonals.
        assert source.with_inferred_bonds().topology.coordination(0) == 18


@pytest.mark.parametrize("target", ["cp2kinp", "poscar", "xdatcar"])
def test_written_geometry_requires_explicit_reconstruction_to_recover_orders(target):
    source = _chain().with_bonds((DOUBLE,))
    kwargs = {"structure_only": True} if target == "cp2kinp" else {}
    frame = AutoTextParser(source.format_transform(target, **kwargs))[0]
    assert frame.periodic_bonds == () and frame.topology_reconstruction_status is None
    assert frame.infer_periodic_bonds() == (EDGE,)
    result = frame.reconstruct_periodic_bonds()
    assert result.ok and result.converged
    assert result.structure.periodic_bonds == frame.periodic_bonds == source.periodic_bonds
    assert frame.bonds == [] and frame.topology_reconstruction_status is None


@pytest.mark.parametrize("distances", [(1.2499, 1.25), (1.26, 1.31)])
def test_near_equal_carbon_links_do_not_acquire_a_spurious_triple_bond(distances):
    chain = PeriodicStructure(
        cell=PeriodicCell(vectors=np.diag([sum(distances), 8, 8]), pbc=(True, False, False)),
        atoms=["C", "C"],
        coords=[[0.2, 1, 1], [distances[0] + 0.2, 1, 1]],
    )
    result = chain.reconstruct_periodic_bonds()
    assert result.ok and result.converged
    assert [b.bond_order for b in result.structure.periodic_bonds] == [2, 2]


@pytest.mark.parametrize("options", [{"max_sizes": 1}, {"max_atoms": 7}])
def test_one_clean_projection_cannot_be_mistaken_for_convergence(options):
    frame = _frame()
    frame.periodic_bonds = (EDGE,)
    result = frame.reconstruct_periodic_bonds(**options)
    assert not result.ok and result.converged is False
    assert any("convergence:" in reason for reason in result.issues)
    assert result.attempts[0].ok and result.attempts[0].bonds == (DOUBLE,)
    assert result.structure.periodic_bonds == frame.periodic_bonds == (EDGE,)
    one = frame.reconstruct_periodic_bonds(check_convergence=False, **options)
    assert one.ok and one.converged is None and len(one.attempts) == 1
    assert frame.periodic_bonds == (DOUBLE,)


@pytest.mark.parametrize(
    ("change", "diagnostic"),
    [
        ({"bonds": (EDGE,)}, "bond orders"),
        ({"formal_charges": (1,)}, "charges"),
        ({"radicals": (2,)}, "unpaired"),
    ],
)
def test_all_projected_fields_must_stabilize_for_two_consecutive_sizes(
    monkeypatch, change, diagnostic
):
    project = engine.project_center

    def biased_smallest(scaffold, cluster, *args, **kwargs):
        trial = project(scaffold, cluster, *args, **kwargs)
        return replace(trial, **change) if len(cluster.symbols) == 7 else trial

    monkeypatch.setattr(engine, "project_center", biased_smallest)
    failed = _chain().reconstruct_periodic_bonds(max_sizes=2)
    assert not failed.ok and any(diagnostic in issue for issue in failed.issues)
    result = _chain().reconstruct_periodic_bonds()
    assert result.ok and result.converged
    assert [a.repeats[0] for a in result.attempts] == [3, 5, 7]
    assert result.structure.periodic_bonds == (DOUBLE,)
    assert result.formal_charges == result.radicals == (0,)


def test_failed_middle_size_breaks_agreement_and_preserves_molgr_diagnostics(monkeypatch):
    reconstruct = topology_reconstruction.reconstruct_single_topology
    diagnostics = ReconstructionDiagnostics(
        code=ReconstructionFailureCode.NO_VALID_ORGANIC_CANDIDATE,
        stage="reconstruction",
        backend="cpp",
        message="Injected failure",
        counts={"trials": 7},
    )

    def failed_middle(xyz, *args, **kwargs):
        if xyz.startswith("9\n"):
            raise ReconstructionError(diagnostics)
        return reconstruct(xyz, *args, **kwargs)

    monkeypatch.setattr(topology_reconstruction, "reconstruct_single_topology", failed_middle)
    result = _chain().reconstruct_periodic_bonds()
    assert not result.ok and [a.ok for a in result.attempts] == [True, False, True]
    assert result.attempts[1].diagnostics == diagnostics
    assert any(diagnostics.code.value in issue for issue in result.issues)
    assert _chain().reconstruct_periodic_bonds(max_sizes=4).ok


def test_frame_electronic_targets_are_per_cell_and_failure_policy_is_local(monkeypatch):
    calls = []

    def empty(xyz, charge, multiplicity, *, backend, config, **settings):
        calls.append(
            (charge, multiplicity, backend, config.interface.reconstruction_failure_policy)
        )
        return None

    monkeypatch.setattr(topology_reconstruction, "reconstruct_single_topology", empty)
    monkeypatch.setattr(
        MOLGR_CONFIG.interface, "reconstruction_failure_policy", "return_suspicious"
    )
    monkeypatch.setattr(molopconfig, "graph_reconstruction_backend", "cpp")
    frame = _frame(charge=-1, multiplicity=2, topology_reconstruction_backend="python")
    result = frame.reconstruct_periodic_bonds(check_convergence=False)
    assert not result.ok and result.attempts[0].issues == ("molgr: no graph returned",)
    frame.reconstruct_periodic_bonds(
        check_convergence=False, total_charge=0, spin_multiplicity=1, molgr_backend="cpp"
    )
    assert calls == [(-3, 4, "python", "raise"), (0, 1, "cpp", "raise")]
    assert MOLGR_CONFIG.interface.reconstruction_failure_policy == "return_suspicious"
    assert frame.charge == -1 and frame.multiplicity == 2
    assert frame.topology_reconstruction_backend == "python"
    assert not frame.periodic_bonds and frame.topology_reconstruction_status is None


def test_native_guard_is_preserved():
    frame = _frame()
    with native_reconstruction_guard(), pytest.raises(NativeReconstructionConcurrencyError):
        frame.reconstruct_periodic_bonds()
    assert not frame.periodic_bonds
