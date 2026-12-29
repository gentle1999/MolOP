"""Periodic exports through the same disk, reporting, batch and CLI paths as other writers."""

from pathlib import Path
from shutil import copyfile

import numpy as np
import pytest
from click.testing import CliRunner
from rdkit import Chem

from molop import (
    AutoFileParser,
    AutoParser,
    AutoTextParser,
    PeriodicBond,
    PeriodicCell,
    PeriodicStructure,
)
from molop.cli.app import app
from molop.io.base_models.Molecule import Molecule
from molop.io.codec_exceptions import MissingExportData


DATA = Path(__file__).parent / "test_files"
TRAJECTORY = DATA / "vasp_structure/XDATCAR"
NAMES = [("poscar", "POSCAR"), ("poscar", "CONTCAR"), ("xdatcar", "XDATCAR")]
DFT = {"method": "PBE", "basis_set": "DZVP-MOLOPT-SR-GTH", "potential": "GTH-PBE"}


def _losses(report):
    assert report.ok, report.failure
    return {key for w in report.warnings if w.code == "information_loss" for key in w.fields}


def _assert_positions(copy, source):
    assert copy.atoms == source.atoms and copy.periodic_cell == source.periodic_cell
    np.testing.assert_allclose(copy.coords.m, source.coords.m, rtol=0, atol=1e-12)


@pytest.mark.parametrize("has_atoms", [False, True])
@pytest.mark.parametrize("with_cell", [False, True])
def test_cp2k_template_reports_only_the_missing_geometry_fields(tmp_path, has_atoms, with_cell):
    molecule = Molecule.from_rdmol(Chem.MolFromSmiles("CCO")) if has_atoms else Molecule()
    assert molecule.coords.shape == (0, 3)
    dest = tmp_path / "template.inp"
    dest.write_text("previous")
    options = {
        "structure_only": True,
        "cell": np.eye(3) * 8 if with_cell else None,
        "file_path": dest,
        "write_to_disk": True,
    }
    check = molecule.check_export("cp2kinp", **options)
    assert check.failure.code == "missing_data"
    assert check.missing == (("coords",) if has_atoms else ("atoms", "coords"))
    assert check == molecule.format_transform("cp2kinp", return_report=True, **options)
    with pytest.raises(MissingExportData) as caught:
        molecule.format_transform("cp2kinp", **options)
    assert caught.value.fields == check.missing
    assert dest.read_text() == "previous"
    assert molecule.coords.shape == (0, 3)


@pytest.mark.parametrize(("target", "filename"), NAMES)
def test_explicit_vasp_basename_and_split_frames_are_readable(tmp_path, target, filename):
    job = AutoFileParser(TRAJECTORY)
    destination = tmp_path / filename
    check = job[1].check_export(target, file_path=destination)
    assert check.output_paths == (str(destination),) and not destination.exists()
    text = job[1].format_transform(target, file_path=destination, write_to_disk=True)
    assert destination.read_text(encoding="utf-8") == text
    copied = AutoFileParser(destination)
    assert copied.source_format == target
    _assert_positions(copied[0], job[1])
    assert copied.check_export(target, file_path=destination).failure.code == "output_conflict"

    options = {"file_path": destination, "frame": [2, 0], "embed_in_one_file": False}
    check = job.check_export(target, **options)
    assert check.output_paths == (str(destination) + ".002", str(destination) + ".000")
    written = job.format_transform(target, write_to_disk=True, return_report=True, **options)
    assert written.ok and written.output_paths == check.output_paths
    for i, path in zip((2, 0), written.output_paths, strict=True):
        _assert_positions(AutoFileParser(path)[0], job[i])
    assert destination.read_text(encoding="utf-8") == text


@pytest.mark.parametrize("target", ["cp2kinp", "poscar", "xdatcar"])
def test_empty_split_selection_cannot_produce_an_empty_export(target):
    job = AutoFileParser(TRAJECTORY)
    options = {"frame": [], "embed_in_one_file": False}
    assert job.check_export(target, **options).missing == ("frames",)
    with pytest.raises(ValueError, match="No .* selected"):
        job.format_transform(target, **options)


@pytest.mark.parametrize("target", ["cp2kinp", "poscar", "xdatcar"])
def test_partial_periodic_polymer_roundtrip_keeps_geometry_but_requires_bond_orders(target):
    # Both edges join the same pair of atom indices. Removing either edge
    # gives a finite molecule, even when the remaining edge crosses the cell.
    across = PeriodicBond(i=0, j=1, image_shift=(-1, 0, 0))
    chain = PeriodicStructure(
        cell=PeriodicCell(vectors=np.diag([2.8, 9, 9]), pbc=(True, False, False)),
        atoms=["C", "C"],
        coords=[[0.1, 0, 0], [1.45, 0, 0]],
        periodic_bonds=[across, PeriodicBond(i=0, j=1, bond_order=2)],
    )
    assert chain.with_bonds([across]).topology.components[0].kind == "molecule"
    assert chain.topology.components[0].kind == "chain"
    options = {"structure_only": True} if target == "cp2kinp" else {}
    report = chain.format_transform(target, return_report=True, **options)
    lost = _losses(report)
    assert lost == ({"periodic_bonds"} if options else {"pbc", "periodic_bonds"})
    assert ("structure_only" in {w.code for w in report.warnings}) == bool(options)
    frame = AutoTextParser(report.value)[0]
    assert frame.pbc == (chain.pbc if options else (True, True, True))
    assert frame.periodic_bonds == () and not frame.bonds
    np.testing.assert_allclose(frame.coords.m, chain.coords.m)
    frame.infer_periodic_bonds(cutoff=1.5)
    assert frame.periodic_topology.components[0].kind == "chain"
    assert frame.periodic_topology.coordination(0) == 2
    assert [b.image_shift for b in frame.periodic_bonds] == [(-1, 0, 0), (0, 0, 0)]
    assert [b.bond_order for b in frame.periodic_bonds] == [1, 1]
    assert [b.bond_order for b in chain.periodic_bonds] == [1, 2]
    assert PeriodicStructure.model_validate_json(chain.model_dump_json(round_trip=True)) == chain


def test_overriding_the_cell_reports_only_effective_changes_to_periodic_geometry():
    frame = AutoFileParser(DATA / "vasp_structure/POSCAR")[0]
    before = frame.periodic_structure
    cell = frame.cell.to("bohr")
    assert not _losses(frame.check_export("poscar", cell=cell))
    assert _losses(frame.check_export("poscar", cell=cell * 2)) == {"cell"}
    partial = PeriodicCell(vectors=cell, pbc=(True, False, True))
    assert _losses(frame.check_export("poscar", cell=partial)) == {"pbc"}
    assert _losses(frame.check_export("xdatcar")) == {"selective_dynamics"}
    assert not _losses(frame.check_export("xdatcar", include_selective_dynamics=True))
    cp = frame.format_transform("cp2kinp", cell=partial, return_report=True, **DFT)
    assert _losses(cp) == {"pbc", "selective_dynamics"}
    assert AutoTextParser(cp.value)[0].pbc == partial.pbc
    assert frame.periodic_structure == before


def test_unknown_periodicity_must_be_resolved_explicitly_for_cp2k():
    frame = AutoFileParser(DATA / "cp2kout/water.out")[-1]
    assert frame.cell is not None and frame.pbc is None
    assert frame.check_export("cp2kinp", cell=frame.cell, **DFT).missing == ("pbc",)
    assert "pbc" in _losses(frame.check_export("poscar"))
    cell = PeriodicCell(vectors=frame.cell, pbc=(True, True, False))
    text = frame.format_transform("cp2kinp", cell=cell, **DFT)
    assert AutoTextParser(text)[0].pbc == cell.pbc and frame.pbc is None


@pytest.mark.parametrize("api", ["frame", "file"])
def test_cp2k_geometry_template_discloses_missing_periodicity(tmp_path, api):
    source = AutoFileParser(DATA / "cp2kout/water.out")
    frame = source[-1]
    model = frame if api == "frame" else source
    select = {} if api == "frame" else {"frame": -1}
    dest = tmp_path / "box.inp"
    dest.write_text("previous")
    config = dict(file_path=dest, write_to_disk=True, **select)
    calc = model.check_export("cp2kinp", **config, **DFT)
    assert calc.missing == ("pbc",) and "pbc=" in calc.failure.hint
    assert calc == model.format_transform("cp2kinp", return_report=True, **config, **DFT)
    assert dest.read_text() == "previous"
    check = model.check_export("cp2kinp", structure_only=True, **config)
    assert "pbc" in _losses(check) and dest.read_text() == "previous"
    result = model.format_transform("cp2kinp", structure_only=True, return_report=True, **config)
    assert result.ok and result.warnings == check.warnings
    assert any(w.code == "default_periodicity" and "XYZ" in w.message for w in result.warnings)
    assert "! Unknown cell periodicity." in result.value
    assert not any(line.strip().startswith("PERIODIC") for line in result.value.splitlines())
    reread = AutoFileParser(dest)[0]
    assert reread.pbc == (True, True, True)
    np.testing.assert_allclose(reread.cell.m, frame.cell.m, rtol=0, atol=1e-12)
    np.testing.assert_allclose(reread.coords.m, frame.coords.m, rtol=0, atol=1e-12)
    for axes in [(False, False, False), (True, False, True)]:
        set_axes = model.format_transform(
            "cp2kinp", structure_only=True, pbc=axes, return_report=True, **select
        )
        assert "pbc" not in _losses(set_axes)
        assert "Unknown cell periodicity" not in set_axes.value
        assert all(w.code != "default_periodicity" for w in set_axes.warnings)
        assert AutoTextParser(set_axes.value)[0].pbc == axes
    assert frame.pbc is None


def test_explicit_cp2k_boundaries_without_vectors_and_replaced_settings_are_reported():
    source = AutoTextParser(
        "&GLOBAL\n PROJECT wire\n RUN_TYPE GEO_OPT\n&END\n"
        "&FORCE_EVAL\n&SUBSYS\n&CELL\n PERIODIC X\n&END\n"
        "&COORD\n H 0 0 0 mol\n&END\n&END\n&END\n"
    )[0]
    assert source.pbc == (True, False, False) and source.cell is None
    assert not _losses(source.check_export("cp2kinp"))
    lost = _losses(source.check_export("xdatcar", cell=np.diag([2, 9, 9])))
    assert {"pbc", "multiplicity", "coordinate_suffixes", "cp2k_sections"} <= lost
    template = source.check_export("cp2kinp", structure_only=True)
    assert {"cp2k_sections", "run_type"} <= _losses(template)
    result = source.format_transform(
        "cp2kinp",
        charge=1,
        multiplicity=1,
        project_name="ion",
        run_type="energy",
        return_report=True,
    )
    assert {"charge", "multiplicity", "project_name", "run_type"} <= _losses(result)
    restored = AutoTextParser(result.value)[0]
    assert (restored.charge, restored.multiplicity) == (1, 1)
    assert (restored.project_name, restored.run_type) == ("ion", "ENERGY")


@pytest.mark.parametrize("target", ["cp2kinp", "poscar", "xdatcar"])
def test_periodic_batch_checks_agree_with_parallel_exports(tmp_path, target):
    paths = [DATA / "cp2kinp/water.inp", TRAJECTORY]
    batch = AutoParser(paths, n_jobs=1)
    kwargs = {"structure_only": True} if target == "cp2kinp" else {}
    check = batch.check_export(target, output_dir=tmp_path, n_jobs=2, **kwargs)
    assert check.ok and not list(tmp_path.iterdir())
    rendered = batch.format_transform(
        target, output_dir=tmp_path, n_jobs=2, write_to_disk=True, return_report=True, **kwargs
    )
    assert rendered.ok
    for ready, done in zip(check.outcomes, rendered.outcomes, strict=True):
        assert ready.output_paths == done.output_paths
        assert ready.warnings == done.warnings
        path = Path(done.output_paths[0])
        assert path.suffix == (".inp" if target == "cp2kinp" else f".{target}")
        assert AutoFileParser(path).source_format == target


def test_periodic_cli_accepts_cell_pbc_and_kind_maps(tmp_path):
    path = tmp_path / "water.xyz"
    copyfile(DATA / "xtbaux/open/water.xyz", path)
    args = [
        "-q",
        "parse",
        str(path),
        "--n-jobs",
        "1",
        "format-transform",
        "--format",
        "cp2kinp",
        "--write",
        "--n-jobs",
        "1",
        "--cell",
        "[[7,0,0],[0,8,0],[0,0,9]]",
        "--pbc=[true,false,false]",
        "--method",
        "PBE",
        "--basis-set",
        '{"H":"DZVP-MOLOPT-SR-GTH","O":"DZVP-MOLOPT-SR-GTH"}',
        "--potential",
        '{"H":"GTH-PBE-q1","O":"GTH-PBE-q6"}',
        "--project-name",
        "001",
    ]
    result = CliRunner().invoke(app, args)
    assert result.exit_code == 0, result.output
    output = path.with_suffix(".inp")
    frame = AutoFileParser(output)[0]
    np.testing.assert_allclose(frame.cell.m_as("angstrom"), np.diag([7, 8, 9]))
    assert frame.pbc == (True, False, False) and frame.project_name == "001"
    text = output.read_text(encoding="utf-8")
    assert "GTH-PBE-q1" in text and "GTH-PBE-q6" in text


@pytest.mark.parametrize(("option", "value"), [("--cell", "[]]"), ("--pbc", "{}")])
def test_periodic_cli_rejects_invalid_arrays_before_creating_outputs(tmp_path, option, value):
    dest = tmp_path / "new"
    args = [
        "-q",
        "parse",
        str(TRAJECTORY),
        "format-transform",
        "--format",
        "cp2kinp",
        "--structure-only",
        "--output-dir",
        str(dest),
        option,
        value,
    ]
    result = CliRunner().invoke(app, args)
    assert result.exit_code == 2 and option in result.output
    assert not dest.exists()


def test_periodic_cli_selects_all_xdatcar_frames_and_keeps_numeric_title(tmp_path):
    args = [
        "-q",
        "parse",
        str(TRAJECTORY),
        "--n-jobs",
        "1",
        "format-transform",
        "--format",
        "xdatcar",
        "--output-dir",
        str(tmp_path),
        "--frame",
        "all",
        "--coordinate-mode",
        "cartesian",
        "--title",
        "001",
        "--n-jobs",
        "1",
    ]
    result = CliRunner().invoke(app, args)
    assert result.exit_code == 0, result.output
    path = tmp_path / "XDATCAR.xdatcar"
    assert path.read_text(encoding="utf-8").splitlines()[0] == "001"
    trajectory = AutoFileParser(path)
    assert [f.configuration_index for f in trajectory] == [3, 6, 9]
    assert all(f.coordinate_mode == "cartesian" for f in trajectory)
