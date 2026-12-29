"""Preflight the actual molecular writers without doing their numerical work."""

from __future__ import annotations

import importlib
from collections import Counter
from dataclasses import replace
from functools import wraps
from pathlib import Path

import numpy as np
import pytest
from _helpers_export import Frame
from rdkit import Chem

from molop import AutoFileParser, AutoMemoryParser, AutoParser, molopconfig
from molop.io.base_models.DataClasses import InternalCoords
from molop.io.base_models.Molecule import Molecule
from molop.io.codec_registry import write_frame
from molop.io.logic.cp2k.input import renderer as cp2k
from molop.io.logic.gaussian.input import GaussianInput as gaussian
from molop.io.logic.gaussian.log.frame_models.G16LogFileFrame import G16LogFileFrameMixin
from molop.io.logic.gaussian.log.models.G16LogFile import G16LogFileMixin
from molop.io.logic.orca.input import _orca_inp_renderer as orca
from molop.io.logic.psi4.input import renderer as psi4
from molop.io.logic.qchem.input import renderer as qchem


DATA = Path(__file__).parent / "test_files"
WATER = "3\nwater\nO 0 0 0\nH 0 0 0.96\nH 0.92 0 -0.23\n"
JOB = {"method": "HF", "basis_set": "sto-3g"}


def _watch(monkeypatch, owner, method):
    calls = Counter()
    original = getattr(owner, method)

    @wraps(original)
    def count(*args, **kwargs):
        calls[method] += 1
        return original(*args, **kwargs)

    monkeypatch.setattr(owner, method, count)
    return calls


@pytest.mark.parametrize("domain", ["frame", "file"])
@pytest.mark.parametrize(
    "target,options,owner,method",
    [
        ("gjf", JOB, gaussian, "_coordinate_text"),
        ("orcainp", JOB, orca, "_render_geometry"),
        ("qcheminp", {**JOB, "task": "opt+freq"}, qchem, "_job"),
        ("fakeg", {}, G16LogFileMixin, "_render_fakeg_header"),
        ("cp2kinp", {"structure_only": True, "cell": np.eye(3) * 6}, cp2k, "_numbers"),
    ],
)
def test_check_borrows_sites_without_emitting_rows(
    monkeypatch, domain, target, options, owner, method
):
    job = AutoMemoryParser(WATER)
    source = job if domain == "file" else job[0]
    expected = source.format_transform(target, return_report=True, **options)
    assert expected.ok
    calls = _watch(monkeypatch, owner, method)

    checked = source.check_export(target, **options)
    assert checked.ok and checked.value is None and not calls
    assert checked.writer_modes == expected.writer_modes
    assert checked.warnings == expected.warnings
    job[0].coords.m[0, 0] += 0.25
    rendered = source.format_transform(checked)
    assert calls[method] > 0
    assert rendered != expected.value
    assert rendered == source.format_transform(target, **options)


@pytest.mark.parametrize("embed", [True, False])
def test_psi4_defers_declarations_and_preserves_driver_scope(monkeypatch, embed):
    job = AutoMemoryParser(
        "molecule h2 {\n0 1\nH 0 0 0\nH 0 0 1.05\n}\n"
        "set basis sto-3g\noptimize('hf')\nset basis cc-pvdz\nenergy('mp2')\n"
    )
    options = {"frame": "all", "embed_in_one_file": embed}
    expected = job.format_transform("psi4inp", **options)
    prepare = psi4.prepare_geometry
    calls = Counter()

    def counted_geometry(*args, **kwargs):
        calls["prepare"] += 1
        plan = prepare(*args, **kwargs)

        def render():
            calls["render"] += 1
            return plan.render()

        return replace(plan, render=render)

    monkeypatch.setattr(psi4, "prepare_geometry", counted_geometry)
    checked = job.check_export("psi4inp", **options)
    assert checked.ok and calls == {"prepare": 2}
    assert job.format_transform(checked) == expected
    assert calls == {"prepare": 2, "render": 2}
    if embed:
        assert expected.count("molecule ") == 1 and "activate(h2)" in expected
    else:
        assert all("molecule h2" in part and "activate(" not in part for part in expected)


def test_gaussian_connectivity_and_zmatrix_wait_for_execution(monkeypatch):
    source = AutoMemoryParser(WATER)[0]
    graph = _watch(monkeypatch, Molecule, "_require_rdmol")
    internal = _watch(monkeypatch, gaussian.GJFMoleculeSpecificationsFragment, "_render_internal")
    checked = source.check_export("gjf", coords_type="internal", add_gjf_connectivity=True)
    assert checked.ok and not graph and not internal
    assert source.topology_reconstruction_status is None
    source.coords.m[1, 2] = 1.0
    text = source.format_transform(checked)
    assert graph and internal and "1.000000" in text
    connectivity = text.split("\n\n")[-2].splitlines()
    assert connectivity[0] in {"1 2 1.0 3 1.0", "1 3 1.0 2 1.0"}


def test_gaussian_internal_input_and_explicit_replacement_are_lazy(monkeypatch):
    source = AutoMemoryParser("# hf/sto-3g\n\nWater\n\n0 1\nO\nH 1 0.96\nH 1 0.96 2 104.5\n\n")[0]
    internal = _watch(monkeypatch, InternalCoords, "to_cartesian_coords")
    native = source.check_export("gjf", coords_type="cartesian")
    assert native.ok and not internal
    assert "0.960000" in source.format_transform(native)
    assert internal
    connectivity = _watch(monkeypatch, gaussian.GJFMoleculeSpecifications, "connectivity")
    replaced = source.check_export(
        "gjf", molecule_specifications="0 1\nH 0 0 0\nH 0 0 .74\n", add_gjf_connectivity=True
    )
    assert replaced.ok and not connectivity
    assert "1 2 1.0" in source.format_transform(replaced)
    assert connectivity == {"connectivity": 1}


def test_gaussian_zmatrix_only_respects_the_supplied_graph(monkeypatch):
    source = Frame(molecule_specifications="0 1\nH\nH 1 .74\n", rdmol=Chem.MolFromSmiles("[H].[H]"))
    solve = _watch(monkeypatch, InternalCoords, "to_cartesian_coords")
    checked = source.check_export("gjf", add_gjf_connectivity=True)
    assert checked.ok
    direct = source.format_transform("gjf", add_gjf_connectivity=True)
    assert direct.endswith("\n\n1\n2\n\n")
    assert source.format_transform(checked) == direct
    assert not solve

    source.rdmol = Chem.MolFromSmiles("O")
    checked = source.check_export("gjf", add_gjf_connectivity=True)
    assert not checked.ok and "match the rendered atoms" in checked.failure.message
    with pytest.raises(ValueError, match="match the rendered atoms"):
        source.format_transform("gjf", add_gjf_connectivity=True)
    assert not solve


@pytest.mark.parametrize("domain", ["frame", "file"])
@pytest.mark.parametrize("original,edited", [(".74", "4.0"), ("4.0", ".74")])
def test_gaussian_uses_edited_zmatrix_for_inference_and_output(
    monkeypatch, domain, original, edited
):
    job = AutoMemoryParser(f"# HF\n\nH2\n\n0 1\nH\nH 1 {original}\n\n")
    frame = job[0]
    # Both a previously successful graph and a failed cache refer to the old sites.
    assert (frame.rdmol is not None) == (original == ".74")
    status = frame.topology_reconstruction_status
    source = job if domain == "file" else frame
    row = frame.molecule_specifications.molecule_fragments[0].atom_specifications[1]
    row.coords_part = f"1 {edited}"
    solve = _watch(monkeypatch, InternalCoords, "to_cartesian_coords")
    options = {"coords_type": "cartesian", "add_gjf_connectivity": True}
    checked = source.check_export("gjf", **options)
    assert checked.ok and not solve
    direct = source.format_transform("gjf", **options, return_report=True)
    assert solve == {"to_cartesian_coords": 1}
    reused = source.format_transform(checked, return_report=True)
    assert solve == {"to_cartesian_coords": 2}
    assert frame.topology_reconstruction_status == status
    for result in (direct, reused):
        if edited == ".74":
            assert result.ok and "0.740000" in result.value
            assert result.value.endswith("\n\n1 2 1.0\n2\n\n")
        else:
            assert not result.ok and result.missing == ("graph",)


def test_gaussian_batch_prewarms_only_updated_zmatrix_and_requested_state(monkeypatch, tmp_path):
    monkeypatch.setattr(molopconfig, "prewarm_topologies", True)
    paths = [tmp_path / "near.gjf", tmp_path / "far.gjf"]
    for path, distance in zip(paths, (0.74, 4.0), strict=True):
        path.write_text(f"# HF\n\nH2\n\n1 2\nH\nH 1 {distance}\n\n")
    batch = AutoParser(paths, n_jobs=1)
    for job in batch:
        row = job[0].molecule_specifications.molecule_fragments[0].atom_specifications[1]
        row.coords_part = "1 4.26" if job[0].coords.m[1, 0] < 1 else "1 0.77"

    module = importlib.import_module("molop.io.base_models.Molecule")
    reconstruct = module.reconstruct_topologies_batch
    warmed = []

    def record(frames, **options):
        frames = tuple(frames)
        warmed.append(sorted((f.coords.m[1, 0], f.charge, f.multiplicity) for f in frames))
        return reconstruct(frames, **options)

    monkeypatch.setattr(module, "reconstruct_topologies_batch", record)
    options = {
        "frame": [0, 0],
        "embed_in_one_file": False,
        "coords_type": "cartesian",
        "add_gjf_connectivity": True,
        "charge": 0,
        "multiplicity": 1,
        "n_jobs": 2,
    }
    checked = batch.check_export("gjf", **options)
    assert not checked.failures and not warmed
    direct = batch.format_transform("gjf", return_report=True, **options)
    reused = batch.format_transform(checked, return_report=True)
    assert warmed == [[(0.77, 0, 1), (4.26, 0, 1)]] * 2
    for report in (direct, reused):
        assert len(report.failures) == 1 and report.failures[0].missing == ("graph",)
        first, second = report.succeeded[0].value
        assert first == second and "0.770000" in first and "\n1 2 1.0\n" in first
    assert sorted(job[0].coords.m[1, 0] for job in batch) == [0.74, 4.0]
    for job in batch:
        assert (job[0].charge, job[0].multiplicity) == (1, 2)
        assert job[0].topology_reconstruction_status is None


def test_fakeg_keeps_vibrations_without_fitting_or_rendering_at_check(monkeypatch):
    frame = AutoFileParser(DATA / "g16log" / "water_raman_hf_sto3g.log")[-1]
    expected = frame.format_transform("fakeg")
    orientations = _watch(monkeypatch, G16LogFileFrameMixin, "_resolve_orientations")
    bodies = _watch(monkeypatch, G16LogFileFrameMixin, "render_fakeg")
    checked = frame.check_export("fakeg")
    assert checked.ok and not orientations and not bodies
    frame.vibrations.frequencies.m[0] += 5
    frame.vibrations.vibration_modes[0].m[0, 1] += 1
    frame.thermal_informations.rotational_constants.m[1] += 10
    rendered = frame.format_transform(checked)
    assert orientations == {"_resolve_orientations": 1}
    assert bodies == {"render_fakeg": 1}
    assert rendered != expected
    assert rendered == frame.format_transform("fakeg")


def test_cp2k_scaled_coordinates_are_solved_once_after_preflight(monkeypatch):
    source = AutoMemoryParser(
        "&FORCE_EVAL\n &SUBSYS\n  &CELL\n   ABC 5 6 7\n  &END\n"
        "  &COORD\n   SCALED\n   He 0.1 0.25 0.4\n  &END\n &END\n&END\n",
        parser_detection="cp2kinp",
    )
    expected = source.format_transform("cp2kinp")
    calls = _watch(monkeypatch, np.linalg, "solve")
    checked = source.check_export("cp2kinp")
    assert checked.ok and not calls
    source[0].coords.m[0, 0] += 1.0
    rendered = source.format_transform(checked)
    assert calls == {"solve": 1}
    assert rendered != expected
    assert rendered == source.format_transform("cp2kinp")


@pytest.mark.parametrize(
    "target,options",
    [
        ("gjf", {"route": "# HF Geom=Check", "add_gjf_connectivity": True}),
        ("gjf", {"add_gjf_connectivity": "False"}),
        ("orcainp", {**JOB, "nprocs": 0}),
        ("qcheminp", {**JOB, "rem": {"basis": "other"}}),
        ("psi4inp", {**JOB, "options": {"reference": float("nan")}}),
        ("cp2kinp", {"method": "PBE", "structure_only": True}),
    ],
)
def test_static_errors_fail_before_a_plan_can_be_used(target, options):
    source = AutoMemoryParser(WATER)[0]
    checked = source.check_export(target, **options)
    assert not checked.ok and checked.failure.code == "writer_error"
    with pytest.raises((ValueError, TypeError)):
        write_frame(target, source, **options)


@pytest.mark.parametrize("target", ["qcheminp", "psi4inp", "gjf", "orcainp", "fakeg", "cp2kinp"])
def test_molecular_file_plan_can_cross_process_boundaries(target):
    from joblib.externals import cloudpickle

    from molop.io.codec_registry import default_registry

    source = AutoMemoryParser(WATER)
    options = {
        "fakeg": {},
        "cp2kinp": {"structure_only": True, "cell": np.eye(3) * 6},
    }.get(target, JOB)
    expected = source.format_transform(target, **options)
    writer = default_registry.resolve_writer(target, domain="file")
    plan = writer.prepare(source, **options)
    assert cloudpickle.loads(cloudpickle.dumps(plan)).render() == expected


def test_native_sections_and_mutable_control_values_are_refreshed():
    from molop.io.logic.orca.common import ORCABlock, ORCABlockLine

    source = AutoMemoryParser(WATER)[0]
    molecule = gaussian.GJFMoleculeSpecifications.from_str("0 1\nHe 1 0 0")
    commands = gaussian.GJFLink0Commands.from_dict({"mem": "1GB"})
    section = gaussian.GJFUnknownSection(raw="Extra")
    block = ORCABlock(name="scf", lines=[ORCABlockLine(text="  MaxIter 100")])
    options = {"docc": [5, 0, 0, 0]}
    jobs = {
        "gjf": {
            "molecule_specifications": molecule,
            "options": commands,
            "parsed_additional_sections": [section],
        },
        "orcainp": {"keywords": "HF STO-3G", "blocks": [block]},
        "psi4inp": {**JOB, "options": options},
    }
    expected = {target: write_frame(target, source, **kw) for target, kw in jobs.items()}
    plans = {target: source.check_export(target, **kw) for target, kw in jobs.items()}
    assert all(result.ok for result in plans.values())
    molecule.molecule_fragments[0].atom_specifications[0].coords_part = "3 0 0"
    section.raw = "Changed"
    block.lines[0].text = "  MaxIter 50"
    options["docc"][0] = 0
    for target in jobs:
        rendered = source.format_transform(plans[target])
        assert rendered != expected[target]
        assert rendered == write_frame(target, source, **jobs[target])


def test_orca_keeps_a_native_z_matrix_without_a_cartesian_projection(monkeypatch):
    path = DATA / "orca/single_point_inputs/orca6_energygradients_017_mp2_def2_tzvp_tightscf.inp"
    frame = AutoFileParser(path, parser_detection="orcainp")[-1]
    expected = frame.format_transform("orcainp")
    calls = _watch(monkeypatch, InternalCoords, "to_cartesian_coords")
    checked = frame.check_export("orcainp")
    assert checked.ok and not calls
    assert frame.format_transform(checked) == expected
    assert not calls


@pytest.mark.parametrize("target", ["psi4inp", "qcheminp"])
def test_native_zmatrix_alone_supplies_state_without_solving_positions(monkeypatch, target):
    from molop.io.logic.qm.molecular_input import read_geometry

    geometry = read_geometry("0 1\nO\nH 1 0.96\nH 1 0.96 2 104.5", target)
    frame = Frame(input_geometry=geometry)
    calls = _watch(monkeypatch, InternalCoords, "to_cartesian_coords")
    checked = frame.check_export(target, **JOB)
    assert checked.ok and not calls
    assert "H 1 0.96 2 104.5" in frame.format_transform(checked)
    assert not calls
    if target == "qcheminp":
        converted = frame.check_export(target, **JOB, rem={"input_bohr": True})
        assert converted.ok and not calls
        assert "H 1.814" in frame.format_transform(converted)
        assert calls == {"to_cartesian_coords": 1}


@pytest.mark.parametrize("bad", ["nan 0 0", "x 1 0", "1 -1"])
def test_edited_gaussian_molecule_is_checked_without_formatting(monkeypatch, bad):
    source = AutoMemoryParser(WATER)[0]
    block = gaussian.GJFMoleculeSpecifications.from_str("0 1\nH 0 0 0\nH 0 0 0.74")
    block.molecule_fragments[0].atom_specifications[-1].coords_part = bad
    calls = _watch(monkeypatch, gaussian, "_coordinate_text")
    checked = source.check_export("gjf", molecule_specifications=block)
    assert not checked.ok and checked.failure.code == "writer_error"
    assert not calls
