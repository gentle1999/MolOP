"""Exercise borrowed inputs and cached results at the real writer and numerical boundaries."""

from __future__ import annotations

import json
import warnings
from collections import Counter
from functools import wraps
from pathlib import Path

import numpy as np
import pytest

from molop import AutoFileParser, AutoMemoryParser, FileBundle, PeriodicCell, PeriodicStructure
from molop.config import molopconfig
from molop.io import codec_registry
from molop.io.base_models.Molecule import Molecule
from molop.io.codecs._shared import graph_input
from molop.io.codecs._shared.export_diagnostics import ExportProfile
from molop.io.logic.vasp.input import potcar
from molop.io.logic.wavefunction import _cube_renderer, _evaluate, sampling
from molop.io.logic.wavefunction._evaluate import PreparedField


DATA = Path(__file__).parent / "test_files"
WATER = "3\nwater\nO 0 0 0\nH 0 0 0.96\nH 0.92 0 -0.23\n"


def _watch(monkeypatch, target, domain, *operations):
    """Count real calls without replacing a writer, its input checks, or its results."""
    writer = codec_registry.default_registry.resolve_writer(target, domain=domain)
    calls: Counter[str] = Counter()

    def count(owner, name):
        original = getattr(owner, name)

        @wraps(original)
        def measured(*args, **kwargs):
            calls[name] += 1
            return original(*args, **kwargs)

        monkeypatch.setattr(owner, name, measured)

    count(codec_registry, "_check_writer_options")
    count(type(writer), "prepare")
    count(ExportProfile, "warnings")
    for owner, name in operations:
        count(owner, name)
    return calls


def _one_preflight(*also):
    return Counter(("_check_writer_options", "prepare", "warnings", *also))


def _same_as_direct(check, reused, direct):
    assert check.ok and check.status == "ready" and check.value is None
    assert "value" not in check.to_dict()
    assert reused.ok and reused.status == direct.status
    assert reused.value == direct.value
    assert reused.warnings == check.warnings == direct.warnings
    assert reused.writer_modes == check.writer_modes == direct.writer_modes
    assert reused.frame_indices == check.frame_indices == direct.frame_indices


def test_checked_cube_keeps_signed_channels_without_resampling(monkeypatch):
    frame = AutoFileParser(DATA / "pyscf/water.molden")[0]
    options = {
        "field": "orbital",
        "orbitals": [6, 0, 4],
        "origin": [0.25, 0.5, 0.1],
        "axes": np.eye(3),
        "shape": [2, 3, 4],
    }
    direct = frame.format_transform("cube", return_report=True, **options)
    assert direct.ok and "sampled_grid" in {w.code for w in direct.warnings}
    calls = _watch(
        monkeypatch,
        "cube",
        "frame",
        (sampling, "field_input"),
        (sampling, "_lattice"),
        (_evaluate, "expand_primitives"),
        (PreparedField, "evaluate"),
        (_cube_renderer, "render_cube"),
    )
    check = frame.check_export("cube", **options)
    preflight = Counter(("_check_writer_options", "prepare", "field_input", "_lattice", "warnings"))
    render = Counter(("expand_primitives", "evaluate", "render_cube"))
    assert check.ok and check.value is None and calls == preflight

    # Edits made before the first execution trigger one fresh preflight.
    frame.wavefunction.coefficients[6] *= -1
    reused = frame.format_transform(check, return_report=True)
    assert reused.ok and reused.writer_modes == direct.writer_modes
    assert frame.format_transform(check) == reused.value
    assert calls == preflight + preflight + render and frame.grid is None
    original = AutoMemoryParser(direct.value)[0].grid
    grid = AutoMemoryParser(reused.value)[0].grid
    assert grid.channel_ids == (7, 1, 5) and grid.values.shape == (2, 3, 4, 3)
    assert np.any(grid.values[..., 0])
    np.testing.assert_allclose(grid.values[..., 0], -original.values[..., 0])
    np.testing.assert_allclose(grid.values[..., 1:], original.values[..., 1:])

    # Both the selected rows and their values change after rendering.
    frame.wavefunction.coefficients[6] *= -1
    options["orbitals"].reverse()
    before_direct = calls.copy()
    current = frame.format_transform("cube", **options)
    assert calls - before_direct == preflight + render - Counter(["warnings"])
    assert current != direct.value
    edited = AutoMemoryParser(current)[0].grid
    assert edited.channel_ids == (5, 1, 7)
    np.testing.assert_allclose(edited.values[..., -1], -grid.values[..., 0])

    refresh = calls.copy()
    assert frame.format_transform(check) == current
    assert calls - refresh == preflight + render
    # Subsequent reuse is independent of newer checks on the same source.
    newer = frame.check_export("cube", **options)
    before_reuse = calls.copy()
    assert frame.format_transform(newer) == current
    assert frame.format_transform(check) == current
    assert calls == before_reuse + render


def test_checked_sdf_keeps_the_inference_mode_and_does_not_recover_twice(monkeypatch):
    direct = AutoMemoryParser(WATER.replace("0.96", "0.98"))[0].format_transform(
        "sdf", return_report=True
    )
    assert direct.ok and direct.writer_modes == ("infer",)
    frame = AutoMemoryParser(WATER)[0]
    calls = _watch(monkeypatch, "sdf", "frame", (Molecule, "_reconstruct_single_topology"))
    check = frame.check_export("sdf")
    once = _one_preflight("_reconstruct_single_topology")
    assert check.ok and calls == _one_preflight()
    assert frame.topology_reconstruction_status is None

    # Inference and rendering both use the same borrowed coordinate buffer.
    frame.coords.magnitude[1, 2] = 0.98
    reused = frame.format_transform(check, return_report=True)
    _same_as_direct(check, reused, direct)
    assert frame.format_transform(check) == reused.value
    assert frame.topology_reconstruction_status is None and calls == _one_preflight() + once
    restored = AutoMemoryParser(reused.value)[0]
    assert restored.rdmol.GetNumBonds() == 2
    assert restored.coords.m_as("angstrom")[1, 2] == pytest.approx(0.98)


@pytest.mark.parametrize("domain", ["frame", "file"])
def test_checked_gaussian_connectivity_keeps_the_original_source(monkeypatch, domain):
    monkeypatch.setattr(molopconfig, "prewarm_topologies", True)
    job = AutoMemoryParser("2\ncharge 1 multiplicity 2\nH 0 0 0\nH 0 0 .74\n")
    source = job[0] if domain == "frame" else job
    options = {"add_gjf_connectivity": True, "charge": 0, "multiplicity": 1}
    direct = source.format_transform("gjf", return_report=True, **options)
    assert direct.ok and "\n0 1\n" in direct.value and "\n1 2 1.0\n2\n" in direct.value

    calls = _watch(
        monkeypatch,
        "gjf",
        domain,
        (graph_input, "_graph_state_frame"),
        (type(job), "_prewarm_topologies"),
    )
    check = source.check_export("gjf", **options)
    assert check.ok and calls["prepare"] == 1
    assert calls["_graph_state_frame"] == 1
    assert calls["_prewarm_topologies"] == 0
    assert calls["_check_writer_options"] == 1
    before_reuse = calls.copy()
    # Rendering must use the projected state, without projecting it a second time.
    reused = source.format_transform(check, return_report=True)
    _same_as_direct(check, reused, direct)
    assert calls == before_reuse
    assert (job[0].charge, job[0].multiplicity) == (1, 2)
    assert job[0].topology_reconstruction_status is None


def test_checked_split_gaussian_files_keep_destination_bound_checkpoint_names(
    tmp_path, monkeypatch
):
    job = AutoMemoryParser("1\nfirst\nHe 1 1 1\n1\nsecond\nHe 1 1 2\n")
    job[1].frame_id = job[0].frame_id
    options = {"frame": [1, 0], "embed_in_one_file": False, "chk": True, "old_chk": True}
    direct = job.format_transform(
        "gjf",
        file_path=tmp_path / "direct/case.run",
        write_to_disk=True,
        return_report=True,
        **options,
    )
    assert direct.ok and direct.frame_indices == (1, 0)
    calls = _watch(monkeypatch, "gjf", "file")
    root = tmp_path / "prepared"
    check = job.check_export("gjf", file_path=root / "case.run", **options)
    assert check.ok and check.value is None and not root.exists()
    assert check.output_paths == tuple(str(root / f"case{i:03d}.gjf") for i in (1, 0))
    preview = job.format_transform(check)
    assert preview == direct.value and not root.exists()
    preview.clear()
    assert job.format_transform(check) == direct.value
    assert calls["prepare"] == calls["_check_writer_options"] == 1
    job[0].coords.magnitude[0, 2] = 99

    written = job.format_transform(check, write_to_disk=True, return_report=True)
    assert calls["prepare"] == calls["_check_writer_options"] == 2
    assert written.ok and written.output_paths == check.output_paths
    assert written.value[0] == direct.value[0]
    assert written.value[1].split() == [*direct.value[1].split()[:-1], "99.000000"]
    for path, text in zip(map(Path, written.output_paths), written.value, strict=True):
        assert path.read_text(encoding="utf-8") == text
        assert f"%chk={path.stem}.chk" in text.splitlines()
        assert f"%oldchk={path.stem}.chk" in text.splitlines()


def _silicon():
    return PeriodicStructure(
        cell=PeriodicCell(vectors=np.eye(3) * 4),
        atoms=[14],
        coords=[[0, 0, 0]],
    )


def test_checked_vasp_directory_keeps_exact_binary_input_without_rereading(tmp_path, monkeypatch):
    source = _silicon()
    local = tmp_path / "source.pot"
    data = b"PAW_PBE Si synthetic-marker\r\n\xff\x00\r\nEnd of Dataset\r\n"
    local.write_bytes(data)
    options = {
        "incar": {"ENCUT": 410},
        "kpoints": (2, 2, 2),
        "potcar": local,
        "require_potcar": True,
    }
    direct = source.format_transform(
        "vaspinp", file_path=tmp_path / "direct", write_to_disk=True, return_report=True, **options
    )
    assert direct.ok and isinstance(direct.value, FileBundle)
    calls = _watch(monkeypatch, "vaspinp", "frame", (potcar, "_read"))
    root = tmp_path / "prepared"
    check = source.check_export("vaspinp", file_path=root, **options)
    assert check.ok and check.value is None and not root.exists()
    assert "synthetic-marker" not in repr(check) + json.dumps(check.to_dict())
    assert calls == _one_preflight()
    preview = source.format_transform(check)
    assert isinstance(preview, FileBundle) and preview["POTCAR"] == data
    assert preview.input_paths == direct.value.input_paths and not root.exists()
    local.write_bytes(b"changed after first render")
    preview.input_paths = ()
    preview.overwrite = True
    written = source.format_transform(check, write_to_disk=True, return_report=True)
    _same_as_direct(check, written, direct)
    assert written.value.input_paths == direct.value.input_paths
    assert written.value.overwrite is False
    assert calls == _one_preflight("_read")
    assert written.output_paths == check.output_paths == tuple(str(root / k) for k in direct.value)
    for name, content in direct.value.items():
        assert (root / name).read_bytes() == (
            content if isinstance(content, bytes) else content.encode()
        )


def test_checked_vasp_directory_rechecks_stale_members_without_rendering(tmp_path, monkeypatch):
    source = _silicon()
    options = {"incar": {"KSPACING": 0.25}, "overwrite": True}
    root = tmp_path / "run"
    calls = _watch(monkeypatch, "vaspinp", "frame")
    check = source.check_export("vaspinp", file_path=root, **options)
    assert check.ok and check.writer_modes == ("spacing",)
    assert "missing_potcar" in {w.code for w in check.warnings}
    assert not root.exists()
    # A new KPOINTS file would override the checked KSPACING calculation.
    root.mkdir()
    (root / "KPOINTS").write_text("added after checking")
    blocked = source.format_transform(check, write_to_disk=True, return_report=True)
    assert blocked.failure and blocked.failure.code == "output_conflict"
    assert (root / "KPOINTS").read_text() == "added after checking"
    assert {p.name for p in root.iterdir()} == {"KPOINTS"}
    assert calls == _one_preflight()


def test_rechecking_geometry_does_not_approve_a_replaced_potential(tmp_path, monkeypatch):
    source = _silicon()
    potential = tmp_path / "input.pot"
    potential.write_bytes(b"PAW_PBE Si original\nEnd of Dataset\n")
    calls = _watch(monkeypatch, "vaspinp", "frame", (potcar, "_read"))
    check = source.check_export("vaspinp", incar={"KSPACING": 0.25}, potcar=potential)
    assert check.ok and calls["_read"] == 0
    potential.write_bytes(b"PAW_PBE Si replacement\nEnd of Dataset\n")
    source.coords.m[0, 0] = 0.5
    result = source.format_transform(check, return_report=True)
    assert not result.ok and "changed after preflight" in result.failure.message
    assert calls["_read"] == 0


def test_checked_vasp_without_potcar_warns_only_when_no_report_is_requested(tmp_path, monkeypatch):
    source = _silicon()
    options = {"incar": {"KSPACING": 0.25}}
    direct = source.format_transform("vaspinp", return_report=True, **options)
    with pytest.warns(RuntimeWarning, match="Supply a local POTCAR") as expected:
        plain = source.format_transform("vaspinp", **options)
    assert direct.ok and direct.value == plain
    assert "missing_potcar" in {w.code for w in direct.warnings}

    calls = _watch(monkeypatch, "vaspinp", "frame")
    root = tmp_path / "spacing"
    with warnings.catch_warnings(record=True) as muted:
        warnings.simplefilter("always")
        check = source.check_export("vaspinp", file_path=root, **options)
        reported = source.format_transform(check, return_report=True)
    assert not muted and not root.exists() and not reported.output_paths
    _same_as_direct(check, reported, direct)
    with pytest.warns(RuntimeWarning, match="Supply a local POTCAR") as replay:
        assert source.format_transform(check, write_to_disk=True) == plain
    assert {p.name for p in root.iterdir()} == {"INCAR", "POSCAR"}
    assert len(expected) == len(replay) == 1
    assert str(expected[0].message) == str(replay[0].message)
    assert calls == _one_preflight()


@pytest.mark.parametrize("target", ["incar", "kpoints", "poscar", "xdatcar", "vaspinp"])
def test_vasp_checks_only_data_and_refreshes_the_selected_controls(monkeypatch, target):
    from molop.io.logic.vasp.input import incar, kpoints
    from molop.io.logic.vasp.structure import renderer

    source = _silicon()
    settings = {"ENCUT": 411, "MAGMOM": [0.5, 1.5]}
    mesh = {"points": [[0, 0, 0, 1], [0.5, 0.5, 0.5, 2]]}
    options = {}
    if target in {"incar", "vaspinp"}:
        options["incar"] = settings
    if target in {"kpoints", "vaspinp"}:
        options["kpoints"] = mesh
    direct = source.format_transform(target, return_report=True, **options)
    assert direct.ok
    calls = _watch(
        monkeypatch,
        target,
        "frame",
        (renderer, "_positions"),
        (renderer, "_header"),
        (incar, "_encode"),
        (kpoints, "_numbers_line"),
    )
    check = source.check_export(target, **options)
    assert check.ok and calls == _one_preflight()
    result = source.format_transform(check, return_report=True)
    _same_as_direct(check, result, direct)
    assert (
        calls["_header"] == calls["_positions"] == int(target in {"poscar", "xdatcar", "vaspinp"})
    )
    assert calls["_encode"] == (3 if "incar" in options else 0)
    assert calls["_numbers_line"] == (2 if "kpoints" in options else 0)
    after = calls.copy()
    assert source.format_transform(check, return_report=True) == result and calls == after
    source.coords.m[0, 1] = 1.5
    source.cell.vectors.m[1, 1] = 7
    settings["MAGMOM"].clear()
    mesh["points"][0][-1] = 1000
    updated = source.format_transform(check, return_report=True)
    assert updated != result
    assert updated.ok == ("incar" not in options)
    assert calls["prepare"] == 2
    after = calls.copy()
    assert source.format_transform(check, return_report=True) == updated and calls == after
    assert updated == source.format_transform(target, return_report=True, **options)
    if not updated.ok:
        settings["MAGMOM"].extend([0.5, 1.5])
        settings["ENCUT"] = 800
        recovered = source.format_transform(check, return_report=True)
        assert recovered.ok and recovered == source.format_transform(
            target, return_report=True, **options
        )


@pytest.mark.parametrize("change", ["replace", "truncate", "malformed"])
def test_vasp_defers_reading_and_protects_potential_inputs(tmp_path, monkeypatch, change):
    source = _silicon()
    path = tmp_path / "source.pot"
    path.write_bytes(b"PAW_PBE C wrong species\nEnd of Dataset\n")
    root = tmp_path / "new"
    calls = _watch(monkeypatch, "vaspinp", "frame", (potcar, "_read"))
    check = source.check_export("vaspinp", file_path=root, incar={"KSPACING": 0.25}, potcar=path)
    assert check.ok and calls["_read"] == 0 and not root.exists()
    if change == "replace":
        replacement = tmp_path / "new.pot"
        replacement.write_bytes(b"PAW_PBE Si replacement\nEnd of Dataset\n")
        replacement.replace(path)
    if change == "truncate":
        path.write_bytes(b"")
    failed = source.format_transform(check, write_to_disk=True, return_report=True)
    assert failed.failure.code == "writer_error" and not root.exists()
    expected = "expected Si" if change == "malformed" else "changed after preflight"
    assert expected in failed.failure.message
    with pytest.raises(ValueError, match=expected):
        source.format_transform(check)
    assert calls["_read"] == 1
