"""Checks borrow selected inputs. Chemical work belongs to execution."""

from __future__ import annotations

import importlib
import warnings
from collections import Counter
from pathlib import Path

import pytest
from _helpers_export import CML_WRITERS, File, requires_openbabel_cml
from _helpers_export import Frame as _Frame
from rdkit import Chem

from molop import AutoFileParser, AutoMemoryParser
from molop.io.base_models.Molecule import Molecule
from molop.io.codecs._shared import graph_input
from molop.io.logic.coords import _diagnostics
from molop.io.logic.coords.frame_models import _coords_renderers, _sdf


WATER = "3\nwater\nO 0 0 0\nH 0 0 .96\nH .93 0 -.24\n"
GRAPH_WRITERS: tuple[tuple[str, dict[str, object]], ...] = (
    ("smi", {}),
    ("sdf", {}),
    ("sdf", {"engine": "openbabel"}),
    *CML_WRITERS,
)
WRITERS: tuple[tuple[str, dict[str, object]], ...] = (
    ("xyz", {}),
    ("xyz", {"blank_comment": True}),
    *GRAPH_WRITERS,
)
DATA = Path(__file__).parent / "test_files"


def _watch(monkeypatch, calls, owner, name):
    method = getattr(owner, name)

    def tracked(*args, **kwargs):
        calls[name] += 1
        return method(*args, **kwargs)

    monkeypatch.setattr(owner, name, tracked)


def _watch_renderer(monkeypatch, calls, target, options):
    module = (
        importlib.import_module("molop.io.logic.coords.frame_models.XYZFileFrame")
        if target == "xyz"
        else _coords_renderers
    )
    name = "render_molecule_xyz" if options.get("blank_comment") else f"render_{target}_frame"
    _watch(monkeypatch, calls, module, name)


@pytest.mark.parametrize(("target", "options"), WRITERS)
@pytest.mark.parametrize("domain", ["frame", "file"])
def test_preflight_borrows_geometry_without_graph_access_or_rendering(
    monkeypatch, target, options, domain
):
    job = AutoMemoryParser(WATER)
    source = job[0] if domain == "frame" else job
    selection = {} if domain == "frame" else {"frame": [0, 0], "embed_in_one_file": False}
    calls: Counter[str] = Counter()
    _watch_renderer(monkeypatch, calls, target, options)
    _watch(monkeypatch, calls, Molecule, "_reconstruct_single_topology")
    getter = Molecule.rdmol.fget

    def tracked_getter(self):
        calls["rdmol"] += 1
        return getter(self)

    monkeypatch.setattr(Molecule, "rdmol", property(tracked_getter))
    checked = source.check_export(target, **selection, **options)
    assert checked.ok and checked.value is None
    assert checked.writer_modes == (("geometry",) if target == "xyz" else ("infer",))
    assert not calls and job[0].topology_reconstruction_status is None

    # Probe the borrowed array with a small change before first use.
    job[0].coords.m[1, 2] = 0.97
    result = source.format_transform(checked, return_report=True)
    assert result.ok, result.failure
    if domain == "file":
        first, second = result.value
        assert first == second
    else:
        first = result.value
    assert sum(n for name, n in calls.items() if "render" in name) == 1
    assert calls["_reconstruct_single_topology"] <= 1
    if target == "xyz":
        assert calls["rdmol"] == 0
        assert AutoMemoryParser(first)[0].coords.m[1, 2] == pytest.approx(0.97)
    elif target == "smi":
        assert AutoMemoryParser(first)[0].atoms == [1, 8, 1]
    else:
        assert calls["rdmol"] >= 1
        if target == "sdf":
            assert Chem.MolFromMolBlock(first, removeHs=False).GetConformer().GetAtomPosition(
                1
            ).z == pytest.approx(0.97)
    once = calls.copy()
    assert source.format_transform(checked) == result.value
    assert calls == once and job[0].topology_reconstruction_status is None
    job[0].coords.m[1, 2] = 0.96
    refreshed = source.format_transform(checked)
    if target != "smi":
        assert refreshed != result.value
    assert sum(n for name, n in calls.items() if "render" in name) == 2
    twice = calls.copy()
    assert source.format_transform(checked) == refreshed
    assert calls == twice and job[0].topology_reconstruction_status is None


@pytest.mark.parametrize(("target", "options"), GRAPH_WRITERS)
@pytest.mark.parametrize("representation", ["table", "omol", "property"])
def test_only_load_or_convert_a_provided_graph_when_executing(
    monkeypatch, target, options, representation
):
    calls: Counter[str] = Counter()
    if representation == "table":
        source = _Frame(
            atoms=[6, 8], bonds=[(0, 1, 2, 0)], formal_charges=[0, 0], formal_num_radicals=[0, 0]
        )
        _watch(monkeypatch, calls, graph_input, "build_mol_from_atoms_and_bonds")
    elif representation == "omol":
        from openbabel import pybel

        source = _Frame(omol=pybel.readstring("smi", "C=O"))
        fmt = importlib.import_module("molop.structure.FormatConverter")
        _watch(monkeypatch, calls, fmt, "omol_to_rdmol_by_graph")
        _watch(monkeypatch, calls, pybel.Molecule, "write")
    else:

        class Lazy(_Frame):
            @property
            def rdmol(self):
                calls["property"] += 1
                return Chem.MolFromSmiles(self.smiles)

        source = Lazy(smiles="C=O")
    _watch(monkeypatch, calls, Molecule, "_reconstruct_single_topology")
    checked = source.check_export(target, **options)
    assert checked.ok and checked.writer_modes == ("graph",)
    assert not calls
    result = source.format_transform(checked, return_report=True)
    assert result.ok, result.failure
    if target == "smi":
        assert result.value == "C=O"
    elif target == "sdf":
        assert Chem.MolToSmiles(Chem.MolFromMolBlock(result.value)) == "C=O"
    else:
        assert 'elementType="O"' in result.value
    once = calls.copy()
    assert source.format_transform(checked) == result.value
    assert calls == once
    if representation == "table":
        source.bonds.clear()
    elif representation == "omol":
        source.omol = pybel.readstring("smi", "CCC")
    else:
        source.smiles = "CCC"
    changed = source.format_transform(checked)
    assert changed and changed != result.value
    assert source.format_transform(checked) == changed
    assert not calls["_reconstruct_single_topology"]
    assert calls["property"] == 2 * int(representation == "property")
    assert calls["build_mol_from_atoms_and_bonds"] == 2 * int(representation == "table")


@pytest.mark.parametrize(("target", "options"), GRAPH_WRITERS)
def test_cached_inference_is_not_repeated_or_reclassified(monkeypatch, target, options):
    source = AutoMemoryParser(WATER)[0]
    assert source.rdmol is not None
    assert source.topology_reconstruction_status == "succeeded"
    calls: Counter[str] = Counter()
    _watch(monkeypatch, calls, Molecule, "_reconstruct_single_topology")
    _watch(monkeypatch, calls, Molecule, "_materialize_topology_from_fields")
    checked = source.check_export(target, **options)
    result = source.format_transform(checked, return_report=True)
    assert result.ok and result.writer_modes == ("infer",)
    assert not calls


@pytest.mark.parametrize("target", ["smi", "sdf", "cml"])
def test_cell_search_precedes_any_reconstruction_or_disk_write(monkeypatch, tmp_path, target):
    source = AutoFileParser("docs/assets/examples/polyacetylene.xyz")
    output = tmp_path / f"previous.{target}"
    output.write_text("old")
    calls: Counter[str] = Counter()
    _watch(monkeypatch, calls, graph_input, "_extends_across_cells")
    _watch(monkeypatch, calls, Molecule, "_reconstruct_single_topology")
    module = importlib.import_module("molop.io.base_models.Molecule")
    _watch(monkeypatch, calls, module, "reconstruct_topologies_batch")
    checked = source.check_export(target, file_path=output)
    assert checked.ok and not calls
    result = source.format_transform(checked, write_to_disk=True, return_report=True)
    assert result.missing == ("graph",) and "Periodic contacts" in result.failure.message
    assert source.format_transform(checked, write_to_disk=True, return_report=True) == result
    assert calls == {"_extends_across_cells": 1}
    assert output.read_text() == "old"
    source[0].pbc = (False,) * 3
    recovered = source.format_transform(checked, return_report=True)
    assert recovered.ok and recovered.value
    assert calls["_extends_across_cells"] == 2
    assert output.read_text() == "old"


@pytest.mark.parametrize(("target", "options"), GRAPH_WRITERS)
def test_deferred_suspicious_candidate_is_never_written(monkeypatch, tmp_path, target, options):
    source = AutoMemoryParser(WATER)[0]
    path = tmp_path / f"previous.{target}"
    path.write_text("previous")
    checked = source.check_export(target, file_path=path, **options)
    assert checked.ok

    def suspicious(self):
        graph = Chem.MolFromXYZBlock(self.to_XYZ())
        graph.SetProp("_MolGRReconstructionStatus", "suspicious_fallback")
        return self._apply_reconstruction_result(graph)

    monkeypatch.setattr(Molecule, "_reconstruct_single_topology", suspicious)
    failed = source.format_transform(checked, return_report=True, write_to_disk=True)
    assert failed.missing == ("graph",)
    assert path.read_text() == "previous"


def test_defer_spin_readback_and_report_once(monkeypatch):
    graph = Chem.MolFromSmiles("[Na+]<-[Cl-]")
    graph.GetAtomWithIdx(0).SetNumRadicalElectrons(0)
    source = Molecule.from_rdmol(graph)
    calls: Counter[str] = Counter()
    _watch(monkeypatch, calls, _diagnostics, "checked_smiles_graph")
    with warnings.catch_warnings(record=True) as notes:
        warnings.simplefilter("always")
        checked = source.check_export("smi")
    assert checked.ok and not notes and not calls
    with pytest.warns(RuntimeWarning, match="spin multiplicity"):
        result = source.format_transform(checked, return_report=True)
    assert result.ok and [w.code for w in result.warnings] == ["smi_spin"]
    assert calls == {"checked_smiles_graph": 1}


def test_incomplete_atomic_annotations_do_not_predict_the_inferred_graph_spin():
    source = AutoMemoryParser(WATER)[0]
    source.formal_num_radicals = [0, 1, 1]
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        check = source.check_export("smi")
        assert check.ok and check.writer_modes == ("infer",)
        assert AutoMemoryParser(source.format_transform(check))[0].atoms == [1, 8, 1]
    assert not any(note.code == "smi_spin" for note in check.warnings)


def test_selected_qm_properties_are_borrowed_until_annotation(monkeypatch):
    frame = AutoFileParser(DATA / "g16log/test_nmr.log", only_last_frame=True)[0]
    reference = frame.format_transform("sdf", embed_nmr=True)
    calls: Counter[str] = Counter()
    _watch(monkeypatch, calls, _sdf, "embed_qm_properties")
    checked = frame.check_export("sdf", embed_nmr=True)
    assert checked.ok and not calls
    original = frame.nmr.shielding_tensors[0].shielding_tensor
    original.m[0, 0] += 10
    result = frame.format_transform(checked)
    assert result != reference and "NMR_SHIELDING_TENSOR_XX_PPM" in result
    assert frame.format_transform(checked) == result
    assert calls == {"embed_qm_properties": 1}
    original.m[0, 0] -= 10
    assert frame.format_transform(checked) == reference
    assert calls == {"embed_qm_properties": 2}


def test_preflight_checks_existing_sdf_fields_once_and_borrows_the_graph(monkeypatch):
    graph = Chem.MolFromSmiles("C=O")
    source = _Frame(rdmol=graph, revision=0)
    graph.SetProp("Method", "original")
    calls: Counter[str] = Counter()
    _watch(monkeypatch, calls, _sdf, "validate_sdf_fields")
    _watch(monkeypatch, calls, _coords_renderers, "validate_sdf_fields")
    _watch(monkeypatch, calls, _coords_renderers, "_validated_sdf_block")
    checked = source.check_export("sdf")
    assert checked.ok and calls == {"validate_sdf_fields": 1}
    graph.SetProp("Method", "changed")
    result = source.format_transform(checked)
    assert "changed" in result
    assert calls == {"validate_sdf_fields": 1, "_validated_sdf_block": 1}
    assert source.format_transform(checked) == result
    graph.SetProp("Method", "invalid\n\nvalue")
    source.revision += 1  # Announce an edit inside an opaque third-party graph.
    failed = source.format_transform(checked, return_report=True)
    assert not failed.ok and "blank line" in failed.failure.message
    assert source.format_transform(checked, return_report=True) == failed
    assert calls == {"validate_sdf_fields": 2, "_validated_sdf_block": 1}


@pytest.mark.parametrize("protection", ["pbc", "charge", "radicals"])
def test_preflight_keeps_explicit_constraints_on_hydride_recovery(monkeypatch, protection):
    from molgr import ReconstructionDiagnostics, ReconstructionError, ReconstructionFailureCode

    module = importlib.import_module("molop.io.base_models.Molecule")

    def reject(*args, **kwargs):
        raise ReconstructionError(
            ReconstructionDiagnostics(
                code=ReconstructionFailureCode.NO_VALID_ORGANIC_CANDIDATE,
                stage="no_metal.reconstruction",
                backend="cpp",
                message="No organic candidate",
            )
        )

    monkeypatch.setattr(module, "xyz_to_rdmol", reject)
    frame = AutoFileParser(DATA / "wavefunction/ion.fchk")[0]
    if protection == "pbc":
        from molop.io.logic.qm.periodic import PeriodicGeometryFields

        frame = PeriodicGeometryFields(
            atoms=frame.atoms,
            coords=frame.coords,
            charge=frame.charge,
            multiplicity=frame.multiplicity,
            pbc=(True, False, False),
        )
    elif protection == "charge":
        frame.formal_charges = [0, 1, 0]
    else:
        frame.formal_num_radicals = [0, 0, 1]
    checked = frame.check_export("sdf")
    assert checked.ok
    failed = frame.format_transform(checked, return_report=True)
    assert failed.missing == ("graph",)


def test_cml_reports_all_coordination_features_together_after_the_last_graph_is_known():
    class Lazy:
        @property
        def rdmol(self):
            return Chem.MolFromSmiles("[NH3]->[Cu+2]")

    explicit = Molecule.from_rdmol(Chem.MolFromSmiles("[Pt@SP3](F)(Cl)(Br)I"))
    source = File(frames=[explicit, Lazy()])
    with warnings.catch_warnings(record=True) as early:
        warnings.simplefilter("always")
        checked = source.check_export("cml", frame=[0, 1, 0])
    assert checked.ok and not early and not checked.warnings
    with pytest.warns(RuntimeWarning, match="coordination stereochemistry") as late:
        actual = source.format_transform(checked, return_report=True)
    assert actual.ok and len(actual.warnings) == len(late) == 1
    assert actual.warnings[0].fields == ("coordination_stereochemistry", "dative_bonds")


@pytest.mark.parametrize(("target", "options"), GRAPH_WRITERS)
def test_batch_handles_native_openbabel_objects_without_pickling_them(target, options, tmp_path):
    from openbabel import pybel

    from molop.io._batch_format_transform import BatchFormatTransformMixin

    class Batch(BatchFormatTransformMixin, list):
        @property
        def file_paths(self):
            return [file.file_path for file in self]

    sources = Batch(
        File(
            file_path=str(tmp_path / f"{i}.smi"),
            frames=[_Frame(omol=pybel.readstring("smi", "C=O"))],
        )
        for i in range(2)
    )
    checked = sources.check_export(target, n_jobs=2, **options)
    assert checked.ok
    result = sources.format_transform(checked, n_jobs=2, return_report=True)
    assert result.ok and len(result.outputs) == 2
    assert all(outcome.writer_modes == ("graph",) for outcome in result.outcomes)
    assert sources.format_transform(checked, n_jobs=2) == result.outputs
    sources[1].frames[0].omol = pybel.readstring("smi", "CCC")
    changed = sources.format_transform(checked, n_jobs=2, return_report=True)
    assert changed.ok and changed.outcomes[0] == result.outcomes[0]
    assert changed.outcomes[1].value != result.outcomes[1].value


@pytest.mark.parametrize("domain", ["frame", "file"])
@pytest.mark.parametrize("cached", [True, False])
def test_cml_assesses_the_selected_graphs_exactly_once(monkeypatch, domain, cached):
    source = AutoMemoryParser(WATER)
    if cached:
        assert source[0].rdmol is not None
    if domain == "frame":
        source = source[0]
    calls: Counter[str] = Counter()
    _watch(monkeypatch, calls, _diagnostics, "cml_export_warning")
    checked = source.check_export("cml")
    assert checked.ok and calls["cml_export_warning"] == int(cached)
    actual = source.format_transform(checked, return_report=True)
    assert actual.ok and calls == {"cml_export_warning": 1}
    assert source.format_transform(checked) == actual.value
    assert calls == {"cml_export_warning": 1}


@pytest.mark.parametrize("slots", [(), ("_native",)])
@requires_openbabel_cml
def test_lazy_native_openbabel_cml_borrows_the_title_until_execution(slots):
    from openbabel import pybel

    seen = []

    class Source(_Frame):
        __slots__ = slots

        @property
        def omol(self):
            seen.append("omol")
            return self._native

    graph = pybel.readstring("smi", "CC")
    graph.title = "original"
    source = Source(rdmol=Chem.MolFromSmiles("C"))
    source._native = graph
    direct = source.format_transform("cml", engine="openbabel")
    assert seen == ["omol"]
    checked = source.check_export("cml", engine="openbabel")
    assert checked.ok and seen == ["omol"]
    graph.title = "changed"
    result = source.format_transform(checked)
    assert "changed" in result and "original" in direct
    assert source.format_transform(checked) == result
    assert seen == ["omol", "omol"]
    graph.title = "latest"
    source.__molop_revision__ = 1
    assert "latest" in source.format_transform(checked)
    assert seen == ["omol", "omol", "omol"]


INVALID_SPIN = "1\ncharge 0 multiplicity 1\nH 0 0 0\n"


def _forbid_graph_inference(monkeypatch):
    from molop.config import molopconfig

    def unexpected(*args, **kwargs):
        pytest.fail("Statically impossible graph input reached topology reconstruction")

    monkeypatch.setattr(molopconfig, "prewarm_topologies", True)
    module = importlib.import_module("molop.io.base_models.Molecule")
    monkeypatch.setattr(module, "reconstruct_topologies_batch", unexpected)
    monkeypatch.setattr(Molecule, "_reconstruct_single_topology", unexpected)


@pytest.mark.parametrize(("target", "options"), GRAPH_WRITERS)
@pytest.mark.parametrize("domain", ["file", "frame"])
def test_immediate_conversion_uses_preflight_and_retains_the_native_graph(
    monkeypatch, target, options, domain
):
    from molop.io import codec_registry

    job = AutoMemoryParser(WATER)
    source = job if domain == "file" else job[0]
    codec = type(codec_registry.default_registry.resolve_writer(target, domain=domain))
    prepare = codec.prepare
    events = []

    def observed(*args, **kwargs):
        before = job[0].topology_reconstruction_status
        plan = prepare(*args, **kwargs)
        assert job[0].topology_reconstruction_status == before
        events.append(before)
        return plan

    monkeypatch.setattr(codec, "prepare", observed)
    direct = source.format_transform(target, return_report=True, **options)
    assert direct.ok and events == [None]
    original = job[0]._rdmol
    assert original is not None and job[0].topology_reconstruction_status == "succeeded"
    assert source.format_transform(target, **options)
    assert events == [None, "succeeded"] and job[0]._rdmol is original


@pytest.mark.parametrize(("target", "options"), [*GRAPH_WRITERS, ("sdf", {"embed_nmr": True})])
def test_immediate_failed_graph_preserves_diagnostics_and_never_writes_empty_records(
    target, options, tmp_path, monkeypatch
):
    from molop.io.codec_exceptions import MissingExportData

    _forbid_graph_inference(monkeypatch)
    frame = AutoMemoryParser(INVALID_SPIN)[0]
    assert frame.check_export(target, **options).missing == ("graph",)
    assert frame.topology_reconstruction_status is None
    if target == "cml":
        with pytest.raises(MissingExportData, match="CML building failed"):
            frame.format_transform(target, **options)
    else:
        assert frame.format_transform(target, **options) == ""
    assert frame.topology_reconstruction_status == "failed"
    assert frame.topology_reconstruction_diagnostics["code"] == "INVALID_ELECTRONIC_TARGET"
    assert frame.topology_reconstruction_diagnostics["stage"] == "export.preflight"
    assert frame.format_transform(target, return_report=True, **options).missing == ("graph",)
    filename = tmp_path / f"old.{target}"
    filename.write_text("original")
    with pytest.raises(ValueError):
        frame.format_transform(target, write_to_disk=True, file_path=filename, **options)
    assert filename.read_text() == "original"


@pytest.mark.parametrize(
    ("target", "options"), [*GRAPH_WRITERS, ("gjf", {"add_gjf_connectivity": True})]
)
def test_impossible_spin_skips_both_file_prewarm_and_single_inference(target, options, monkeypatch):
    _forbid_graph_inference(monkeypatch)
    # The parity is correct, but one electron cannot support three unpaired spins.
    job = AutoMemoryParser("1\ncharge 0 multiplicity 4\nH 0 0 0\n")
    frame = job[0]
    check = job.check_export(target, **options)
    assert check.missing == ("graph",)
    assert frame.topology_reconstruction_status is None
    assert job[0].topology_reconstruction_diagnostics is None
    assert job.format_transform(check, return_report=True).missing == ("graph",)
    assert frame.topology_reconstruction_status is None
    result = job.format_transform(target, return_report=True, **options)
    assert result.missing == ("graph",)
    assert "spin multiplicity" in result.failure.hint
    diagnostics = frame.topology_reconstruction_diagnostics
    assert diagnostics is not None
    assert diagnostics["code"] == "INVALID_ELECTRONIC_TARGET"
    assert diagnostics["stage"] == "export.preflight"
    assert frame.topology_reconstruction_config_sha256 is None
    assert job.format_transform(target, return_report=True, **options).missing == ("graph",)
    assert frame.topology_reconstruction_diagnostics is diagnostics


@pytest.mark.parametrize(
    ("target", "options"), [*GRAPH_WRITERS, ("gjf", {"add_gjf_connectivity": True})]
)
def test_lazy_graph_absence_checks_spin_before_falling_back_to_inference(
    target, options, monkeypatch
):
    _forbid_graph_inference(monkeypatch)
    calls = []

    class Lazy(_Frame):
        @property
        def rdmol(self):
            calls.append("rdmol")
            return None

        @property
        def omol(self):
            calls.append("omol")
            return None

    source = Lazy(atoms=[1], coords=[[0, 0, 0]], charge=0, multiplicity=1)
    check = source.check_export(target, **options)
    assert check.ok and not calls
    assert source.format_transform(check, return_report=True).missing == ("graph",)
    assert sorted(calls) == ["omol", "rdmol"]
    assert source.format_transform(target, return_report=True, **options).missing == ("graph",)
    assert sorted(calls) == ["omol", "omol", "rdmol", "rdmol"]


@pytest.mark.parametrize("target", ["smi", "sdf"])
def test_immediate_batch_reports_missing_graph_after_a_lazy_getter_returns_none(
    target, monkeypatch, tmp_path
):
    from molop.io._batch_format_transform import BatchFormatTransformMixin

    class Lazy(_Frame):
        @property
        def rdmol(self):
            return None

    class Batch(BatchFormatTransformMixin, list):
        pass

    _forbid_graph_inference(monkeypatch)
    frame = Lazy(atoms=[1], coords=[[0, 0, 0]], charge=0, multiplicity=1)
    batch = Batch([File(file_path=str(tmp_path / "input.xyz"), frames=[frame])])
    (result,) = batch.format_transform(target, n_jobs=1, return_report=True).outcomes
    assert result.failure.code == "missing_data"
    assert result.missing == ("graph",)


@pytest.mark.parametrize("atoms", [[], [8]])
@pytest.mark.parametrize("target", ["smi", "sdf", "cml"])
def test_missing_geometry_does_not_call_the_graph_backend(monkeypatch, target, atoms):
    from molop.io.codec_exceptions import MissingExportData

    _forbid_graph_inference(monkeypatch)
    frame = Molecule(atoms=atoms)
    job = File(frames=[frame])
    assert job.check_export(target).missing == ("graph",)
    assert frame.topology_reconstruction_status is None
    if target == "cml":
        with pytest.raises(MissingExportData, match="CML building failed"):
            job.format_transform(target)
    else:
        assert job.format_transform(target) == ""
    assert job.format_transform(target, return_report=True).missing == ("graph",)
    if atoms:
        assert frame.topology_reconstruction_status == "failed"
        assert frame.topology_reconstruction_diagnostics["code"] == "BACKEND_EXCEPTION"
        assert frame.topology_reconstruction_diagnostics["stage"] == "export.preflight"
    else:
        assert frame.topology_reconstruction_status is None
        assert frame.topology_reconstruction_diagnostics is None


@pytest.mark.parametrize("target", ["smi", "sdf"])
def test_immediate_split_files_keep_empty_sentinels_at_the_failed_frame(target):
    source = AutoMemoryParser(WATER + INVALID_SPIN)
    split = source.format_transform(target, frame="all", embed_in_one_file=False)
    assert split[0] and split[1] == ""
    assert source[0].topology_reconstruction_status == "succeeded"
    assert source[1].topology_reconstruction_status == "failed"
    with pytest.raises(ValueError, match="Cannot combine"):
        source.format_transform(target, frame="all")
    failed = source.format_transform(
        target, frame="all", embed_in_one_file=False, return_report=True
    )
    assert failed.missing == ("graph",)


@pytest.mark.parametrize("domain", ["frame", "file"])
def test_immediate_gaussian_connectivity_projects_a_different_state_once(monkeypatch, domain):
    from molop.config import molopconfig

    monkeypatch.setattr(molopconfig, "prewarm_topologies", True)
    file = AutoMemoryParser("2\ncharge 1 multiplicity 2\nH 0 0 0\nH 0 0 .74\n")
    source = file if domain == "file" else file[0]
    calls: Counter[str] = Counter()
    _watch(monkeypatch, calls, graph_input, "_graph_state_frame")
    text = source.format_transform("gjf", add_gjf_connectivity=True, charge=0, multiplicity=1)
    assert "\n0 1\n" in text and "\n1 2 1.0\n" in text
    assert calls == {"_graph_state_frame": 1}
    assert (file[0].charge, file[0].multiplicity) == (1, 2)
    assert file[0].topology_reconstruction_status is None


@pytest.mark.parametrize("has_graph", [False, True])
def test_lazy_provider_only_solves_internal_positions_when_inference_is_needed(has_graph):
    events = []

    class Source:
        @property
        def rdmol(self):
            events.append("getter")
            return Chem.MolFromSmiles("[H][H]") if has_graph else None

    def positions():
        events.append("coordinates")
        return [[0, 0, 0], [0, 0, 0.74]]

    graph = graph_input.prepare_graph(
        Source(), inference=Molecule(atoms=[1, 1]), resolve_coordinates=positions
    )
    assert not events
    for guard in graph.before_graph:
        guard()
    assert not events
    assert graph.materialize()._require_rdmol().GetNumBonds() == 1
    assert events == (["getter"] if has_graph else ["getter", "coordinates"])


def test_gaussian_connectivity_preserves_periodic_screening_on_an_attribute_projection():
    structure = AutoFileParser("docs/assets/examples/polyacetylene.xyz")[0]
    source = _Frame(
        atom_symbols=structure.atom_symbols,
        coords=structure.coords,
        charge=0,
        multiplicity=1,
        cell=structure.periodic_cell,
    )
    options = {"add_gjf_connectivity": True, "method": "HF", "basis_set": "sto-3g"}
    checked = source.check_export("gjf", **options)
    assert checked.ok
    for failed in (
        source.format_transform(checked, return_report=True),
        source.format_transform("gjf", return_report=True, **options),
    ):
        assert failed.missing == ("graph",)
        assert "Periodic contacts" in failed.failure.message


def test_deferred_geometry_preserves_reconstruction_options_and_leaves_cached_graph_intact():
    source = AutoMemoryParser(WATER)[0]
    assert source.rdmol is not None
    cached = source._rdmol
    source.topology_reconstruction_backend = "python"
    source.topology_reconstruction_failure_policy = "return_suspicious"
    source.topology_make_dative_bonds = False
    source.topology_make_stereochemistry = False
    graph = graph_input.prepare_graph(
        source,
        inference=Molecule(atoms=source.atoms),
        resolve_coordinates=lambda: source.coords,
    )
    (binding,) = graph.graph_frames
    assert binding.frame is None
    for guard in graph.before_graph:
        guard()
    target = binding.frame
    assert isinstance(target, Molecule)
    assert len(target.coords) == len(source.coords)
    assert target._resolve_reconstruction_options() == source._resolve_reconstruction_options()
    assert graph.materialize() is target and source._rdmol is cached


@pytest.mark.parametrize("target", ["smi", "sdf"])
@pytest.mark.parametrize("prewarm", [False, True])
@pytest.mark.parametrize("split", [False, True])
def test_repeated_immediate_graph_batches_keep_failed_records_and_missing_data(
    tmp_path, monkeypatch, target, prewarm, split
):
    from molop import AutoParser
    from molop.config import molopconfig

    monkeypatch.setattr(molopconfig, "prewarm_topologies", prewarm)
    inputs = []
    for name, text in (("good", WATER), ("bad", INVALID_SPIN), ("mixed", WATER + INVALID_SPIN)):
        path = tmp_path / f"{name}.xyz"
        path.write_text(text)
        inputs.append(path)
    source = AutoParser(inputs, n_jobs=1)
    options = {"frame": "all", "embed_in_one_file": not split, "n_jobs": 1}

    # On the second attempt the failed frames have no pending graph work.
    for _ in range(2):
        report = source.format_transform(target, return_report=True, **options)
        outcomes = {Path(item.file_path).stem: item for item in report.outcomes}
        assert outcomes["good"].ok
        for name in ("bad", "mixed"):
            assert outcomes[name].missing == ("graph",)
            assert outcomes[name].failure.code == "missing_data"

    plain = source.format_transform(target, **options)
    results = {Path(name).stem: value for name, value in plain.items()}
    assert results["good"]
    if split:
        assert results["bad"] == [""]
        first, second = results["mixed"]
        assert first and second == ""
    else:
        assert results["bad"] == results["mixed"] == ""
