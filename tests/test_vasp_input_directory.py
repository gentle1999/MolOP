"""Exercise the directory writer through the same entry points as text writers."""

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from _helpers_export import File as _File

import molop
from molop import (
    AutoFileParser,
    AutoMemoryParser,
    AutoParser,
    FileBundle,
    PeriodicCell,
    PeriodicStructure,
)
from molop.io.base_models._format_transform import FrameFormatTransformMixin
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_registry import write, write_frame


DATA = Path(__file__).parent / "test_files" / "periodic_polymers"
CONTROLS = {"incar": {"SYSTEM": "Example", "NSW": 0}, "kpoints": (2, 2, 1)}


class _Frame(FrameFormatTransformMixin, SimpleNamespace):
    @property
    def source_format(self):
        raise AssertionError("Do not select output by source format")


def _source(**options):
    attrs = {
        "atom_symbols": ["C", "H", "C"],
        "coords": [[1, 0, 0], [2, 1, 1], [5, 0, 0]],
        "cell": PeriodicCell(vectors=np.eye(3) * 8, pbc=(True, True, True)),
        "selective_dynamics": [(True, False, True)] * 3,
    }
    return _Frame(**(attrs | options))


def _dataset(symbol):
    # Synthetic labels and a non-text marker exercise byte preservation.
    return f"PAW_PBE {symbol} synthetic\r\n".encode() + b"\xff\x00\r\nEnd of Dataset\r\n"


def _potentials(root, *names):
    for name in names:
        (root / name).mkdir(parents=True)
        (root / name / "POTCAR").write_bytes(_dataset(name))


def test_directory_matches_each_writer_and_reads_back_unchanged_sites(tmp_path):
    library = tmp_path / "potentials"
    _potentials(library, "C", "H")
    source = _source()
    directory = tmp_path / "计算" / "01.input"
    params = dict(**CONTROLS, title="original order", potential_dir=library, require_potcar=True)
    check = source.check_export("vaspinp", file_path=directory, **params)
    assert check.ok and check.value is None and check.writer_modes == ("mesh",)
    assert not directory.exists()
    expected = write_frame("vaspinp", SimpleNamespace(**vars(source)), **params)
    assert isinstance(expected, FileBundle)
    assert source.format_transform("vaspinp", **params) == expected
    assert write("vaspinp", SimpleNamespace(frames=[source]), **params) == expected
    report = source.format_transform(
        "vaspinp", file_path=directory, write_to_disk=True, return_report=True, **params
    )
    assert report.status == "written" and report.value == expected
    assert report.output_paths == check.output_paths == tuple(str(directory / k) for k in expected)
    assert report.warnings == check.warnings == ()
    assert (
        {p.name for p in directory.iterdir()}
        == set(expected)
        == {"INCAR", "KPOINTS", "POSCAR", "POTCAR"}
    )
    for key in ("incar", "kpoints", "poscar"):
        options = {"title": "original order"} if key == "poscar" else {key: CONTROLS[key]}
        assert (
            write_frame(key, source, **options)
            == expected[key.upper()]
            == (directory / key.upper()).read_text()
        )
    assert expected["POSCAR"].splitlines()[5].split() == ["C", "H", "C"]
    assert (
        (directory / "POTCAR").read_bytes()
        == expected["POTCAR"]
        == _dataset("C") + _dataset("H") + _dataset("C")
    )
    for public in (repr(report), repr(expected), str(report.to_dict())):
        assert "synthetic" not in public
    restored = AutoFileParser(directory / "POSCAR")[0]
    assert restored.atoms == [6, 1, 6]
    assert list(restored.selective_dynamics) == source.selective_dynamics
    np.testing.assert_allclose(restored.coords.m_as("angstrom"), source.coords)


def test_directory_reports_same_metadata_losses_as_poscar():
    frame = AutoFileParser(DATA.parent / "cp2kinp" / "water.inp")[0]
    job = frame.check_export("vaspinp", **CONTROLS)
    assert job.warnings[-1].code == "missing_potcar"
    assert job.warnings[:-1] == frame.check_export("poscar").warnings
    assert {"cp2k_sections", "project_name", "run_type"} <= set(job.warnings[0].fields)


def test_file_frame_selection_and_potential_mapping_for_real_trajectory(tmp_path):
    source = AutoFileParser(DATA / "pet" / "XDATCAR")
    files = {}
    for symbol in ("H", "O", "C"):
        path = tmp_path / symbol
        path.write_bytes(_dataset(symbol))
        files[symbol] = path
    params = dict(**CONTROLS, potcar=files)
    direct = source.format_transform("vaspinp", frame=0, **params)
    assert direct["POSCAR"] == source[0].format_transform("poscar")
    assert direct["POSCAR"] != source.format_transform("vaspinp", **params)["POSCAR"]
    selected = source.format_transform("vaspinp", frame=-1, **params)
    assert selected["POSCAR"] == source[-1].format_transform("poscar")
    assert selected["POTCAR"] == _dataset("C") + _dataset("O") + _dataset("H")
    assert not source.check_export("vaspinp", frame=[1, 0], **params).ok
    dest = tmp_path / "out"
    options = dict(**params, frame=[-1, 0], embed_in_one_file=False, file_path=dest)
    check = source.check_export("vaspinp", **options)
    assert check.ok and not dest.exists()
    written = source.format_transform("vaspinp", **options, write_to_disk=True, return_report=True)
    assert written.value == [selected, direct] and written.output_paths == check.output_paths
    assert len(written.output_paths) == 8
    assert (dest / "000/POSCAR").read_text() == direct["POSCAR"]
    assert (dest / f"{len(source) - 1:03d}/POSCAR").read_text() == selected["POSCAR"]
    options.update(frame=[0, -len(source)], file_path=tmp_path / "duplicate")
    error = source.check_export("vaspinp", **options)
    assert error.failure.code == "output_conflict" and not options["file_path"].exists()


def test_structure_and_control_overrides_can_replace_missing_frame_data(tmp_path):
    source = _source(cell=None, incar={"SYSTEM": "ignored"}, kpoints=(1, 1, 1))
    assert source.check_export("vaspinp").missing == ("cell",)
    options = dict(
        **CONTROLS, cell=np.eye(3) * 10, coordinate_mode="cartesian", kpoints_title="Custom"
    )
    job = source.format_transform("vaspinp", return_report=True, **options)
    assert job.value["INCAR"] == "SYSTEM = Example\nNSW = 0\n"
    assert "Cartesian\n" in job.value["POSCAR"]
    assert job.value["KPOINTS"].startswith("Custom\n0\nGamma\n2 2 1\n")
    assert "POTCAR" not in job.value and "C H C" in job.warnings[-1].message
    assert not list(tmp_path.iterdir())
    with pytest.warns(RuntimeWarning, match="POTCAR"):
        source.format_transform("vaspinp", file_path=tmp_path, write_to_disk=True, **options)
    assert not (tmp_path / "POTCAR").exists()
    source.cell = np.eye(3) * 8
    inherited = source.format_transform("vaspinp", return_report=True).value
    assert "ignored" in inherited["INCAR"] and "1 1 1" in inherited["KPOINTS"]


def test_periodic_structure_accepts_kspacing_without_kpoints(tmp_path):
    periodic = PeriodicStructure(
        cell=PeriodicCell(vectors=np.eye(3) * 4, pbc=(True, True, True)),
        atoms=[14],
        coords=[[0, 0, 0]],
    )
    potential = tmp_path / "si"
    potential.write_bytes(_dataset("Si"))
    options = {
        "incar": "SYSTEM = Si; kspacing = 0.4 ! mesh\n",
        "potcar": potential,
        "file_path": tmp_path / "run",
    }
    check = periodic.check_export("vaspinp", **options)
    assert check.ok and check.writer_modes == ("spacing",)
    assert not options["file_path"].exists()
    files = periodic.format_transform("vaspinp", write_to_disk=True, **options)
    assert (
        set(files)
        == {p.name for p in (tmp_path / "run").iterdir()}
        == {"INCAR", "POSCAR", "POTCAR"}
    )
    assert AutoMemoryParser(files["POSCAR"], parser_detection="poscar")[0].atoms == [14]


@pytest.mark.parametrize(
    "options,missing",
    [
        ({}, "incar"),
        ({"incar": {"SYSTEM": "test"}}, "kpoints"),
        ({**CONTROLS, "require_potcar": True}, "potcar"),
        ({**CONTROLS, "potcar": {}}, "potcar"),
    ],
)
def test_missing_control_or_required_potential_fails_before_io(tmp_path, options, missing):
    frame = _source()
    path = tmp_path / "new/job"
    check = frame.check_export("vaspinp", file_path=path, **options)
    assert not check.ok and missing in check.missing
    assert (
        frame.format_transform(
            "vaspinp", file_path=path, write_to_disk=True, return_report=True, **options
        )
        == check
    )
    with pytest.raises(MissingExportData) as exc:
        frame.format_transform("vaspinp", file_path=path, write_to_disk=True, **options)
    assert missing in exc.value.fields and not list(tmp_path.iterdir())


def test_sampling_conflicts_and_potential_mismatches_never_publish_outputs(tmp_path):
    frame = _source()
    with pytest.raises(ValueError, match="KSPACING"):
        frame.format_transform(
            "vaspinp", tmp_path / "bad", True, incar={"KSPACING": 0.3}, kpoints=(3, 3, 3)
        )
    path = tmp_path / "wrong"
    path.write_bytes(_dataset("H") + _dataset("C") * 2)
    with pytest.raises(ValueError, match="expected C"):
        frame.format_transform("vaspinp", tmp_path / "bad", True, potcar=path, **CONTROLS)
    assert not (tmp_path / "bad").exists()


def test_directory_preflight_rejects_stale_files_and_protects_original_inputs(tmp_path):
    directory = tmp_path / "job"
    directory.mkdir()
    stale = directory / "KPOINTS"
    stale.write_text("stale")
    frame = _source()
    for options in ({"incar": {"KSPACING": 0.3}, "overwrite": True}, CONTROLS):
        check = frame.check_export("vaspinp", file_path=directory, **options)
        assert check.failure.code == "output_conflict" and "KPOINTS" in check.failure.message
        assert (
            frame.format_transform("vaspinp", directory, True, return_report=True, **options)
            == check
        )
    assert stale.read_text() == "stale" and not (directory / "POSCAR").exists()
    with pytest.warns(RuntimeWarning, match="POTCAR"):
        frame.format_transform("vaspinp", directory, True, **CONTROLS, overwrite=True)
    assert "Gamma" in stale.read_text()
    model = AutoFileParser(directory / "POSCAR")
    assert (
        "input"
        in model.check_export(
            "vaspinp", file_path=directory, overwrite=True, **CONTROLS
        ).failure.message
    )
    p = directory / "POTCAR"
    p.write_bytes(_dataset("C") + _dataset("H") + _dataset("C"))
    conflict = frame.check_export("vaspinp", file_path=directory, **CONTROLS, overwrite=True)
    assert "POTCAR" in conflict.failure.message
    with pytest.raises(FileExistsError, match="input"):
        frame.format_transform("vaspinp", directory, True, **CONTROLS, potcar=p, overwrite=True)


def test_protect_potcar_through_symlink_and_parent_traversal(tmp_path):
    subdir = tmp_path / "run" / "sub"
    subdir.mkdir(parents=True)
    link = tmp_path / "alias"
    try:
        link.symlink_to(subdir, target_is_directory=True)
    except OSError:
        pytest.skip("Symbolic links are unavailable")
    potential = link / ".." / "POTCAR"
    data = _dataset("C") + _dataset("H") + _dataset("C")
    potential.write_bytes(data)
    run = potential.resolve(strict=True).parent
    with pytest.raises(FileExistsError, match="input"):
        _source().format_transform(
            "vaspinp", run, True, **CONTROLS, potcar=potential, overwrite=True
        )
    assert (run / "POTCAR").read_bytes() == data
    assert not (run / "POSCAR").exists()


def test_protect_selected_frame_in_a_plain_file_wrapper(tmp_path):
    origin = tmp_path / "POSCAR"
    origin.write_text("original")
    source = _File(frames=[_source(file_path=origin)])
    report = source.format_transform(
        "vaspinp",
        file_path=tmp_path,
        write_to_disk=True,
        overwrite=True,
        return_report=True,
        **CONTROLS,
    )
    assert report.failure.code == "output_conflict" and "input" in report.failure.message
    assert origin.read_text() == "original"


def test_bad_frame_indices_and_overwrite_flags_are_rejected(tmp_path):
    source = _File(frames=[])
    with pytest.raises(MissingExportData, match="frames"):
        source.format_transform("vaspinp", **CONTROLS)
    source.frames.append(_source())
    with pytest.raises(IndexError):
        source.format_transform("vaspinp", frame=1, **CONTROLS)
    with pytest.raises((ValueError, TypeError)):
        source.format_transform("vaspinp", frame=True, **CONTROLS)
    for key in ("overwrite", "require_potcar"):
        with pytest.raises(TypeError, match=key):
            _source().format_transform("vaspinp", tmp_path, True, **CONTROLS, **{key: "no"})
    assert not list(tmp_path.iterdir())


def test_mixed_sampling_selection_checks_all_directories_before_writing(tmp_path):
    job = _File(frames=[_source(**CONTROLS), _source(incar={"KSPACING": 0.4}, kpoints=(5, 5, 5))])
    params = {"file_path": tmp_path, "frame": "all", "embed_in_one_file": False}
    check = job.check_export("vaspinp", **params)
    assert check.writer_modes == ("mesh", "spacing") and len(check.output_paths) == 5
    (tmp_path / "001").mkdir()
    stale = tmp_path / "001/KPOINTS"
    stale.write_text("old")
    write_report = job.format_transform("vaspinp", write_to_disk=True, return_report=True, **params)
    assert write_report == job.check_export("vaspinp", **params)
    assert write_report.failure.code == "output_conflict"
    assert stale.read_text() == "old" and not (tmp_path / "000").exists()


def test_batch_check_and_write_plan_the_same_member_files(tmp_path):
    directory = tmp_path / "batch"
    batch = AutoParser([DATA / "pet/POSCAR", DATA / "pet/XDATCAR"], n_jobs=1)
    params = dict(output_dir=directory, **CONTROLS, n_jobs=2)
    preview = batch.check_export("vaspinp", **params)
    assert preview.ok and not directory.exists()
    report = batch.format_transform("vaspinp", write_to_disk=True, return_report=True, **params)
    assert report.ok and len(report.outputs) == 2
    for check, written in zip(preview.outcomes, report.outcomes, strict=True):
        assert written.output_paths == check.output_paths
        assert written.value == report.outputs[written.file_path]
        folder = directory / (Path(written.file_path).stem + ".vaspinp")
        assert {item.name for item in folder.iterdir()} == set(written.value)
        assert (folder / "POSCAR").read_text() == written.value["POSCAR"]
    conflict = batch.check_export("vaspinp", **params)
    assert all(item.failure.code == "output_conflict" for item in conflict.outcomes)


def test_public_api_has_no_format_specific_vasp_entry_points():
    for name in ("VASPInput", "build_vasp_input", "write_vasp_input"):
        assert not hasattr(molop, name)


@pytest.mark.parametrize("library", [False, True])
def test_batch_protects_other_jobs_potential_inputs_before_starting_workers(tmp_path, library):
    paths = []
    for symbol in ("H", "He"):
        path = tmp_path / f"{symbol}.poscar"
        path.write_text(f"{symbol}\n1\n8 0 0\n0 8 0\n0 0 8\n{symbol}\n1\nDirect\n0 0 0\n")
        paths.append(path)
    batch = AutoParser(paths, n_jobs=1)
    folder = tmp_path / "jobs"
    # The first job reads a file that the other worker would replace.
    other = folder / "He.vaspinp" / "POTCAR"
    other.parent.mkdir(parents=True)
    other.write_bytes(_dataset("H"))
    potentials = tmp_path / "potentials"
    _potentials(potentials, "H", "He")
    if library:
        (potentials / "H" / "POTCAR").unlink()
        (potentials / "H" / "POTCAR").hardlink_to(other)
        settings = {"potential_dir": potentials}
    else:
        settings = {"potcar": {"H": other, "He": potentials / "He" / "POTCAR"}}
    params = dict(output_dir=folder, n_jobs=2, overwrite=True, **settings, **CONTROLS)
    check = batch.check_export("vaspinp", **params)
    assert len(check.failures) == 2
    assert all(o.failure.code == "output_conflict" for o in check.outcomes)
    result = batch.format_transform("vaspinp", write_to_disk=True, return_report=True, **params)
    assert result == check
    assert other.read_bytes() == _dataset("H")
    assert list(folder.rglob("POSCAR")) == []
