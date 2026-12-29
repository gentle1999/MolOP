"""A check observes borrowed inputs and only redoes work that is out of date."""

from __future__ import annotations

import gc
import weakref
from collections import UserList, deque
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from pathlib import Path
from threading import Barrier
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pytest
from _helpers_export import File, Frame, watch_preparations
from rdkit import Chem

from molop import AutoFileParser, AutoMemoryParser, AutoParser
from molop.io import codec_registry
from molop.io.base_models._format_transform import FrameFormatTransformMixin
from molop.io.base_models.DataClasses import ScalarGrid
from molop.io.codec_types import WriterPlan
from molop.io.codecs._export import revision
from molop.io.logic.wavefunction import _cube_renderer


DATA = Path(__file__).parent / "test_files"
TRAJECTORY = "".join(f"1\nstep {i}\nHe 0 0 {i}\n" for i in range(3))


def _batch(tmp_path):
    paths = [tmp_path / f"sample{i}.xyz" for i in range(2)]
    for path in paths:
        path.write_text(TRAJECTORY)
    return AutoParser(paths, n_jobs=1)


def _count_xyz(monkeypatch):
    writer = type(codec_registry.default_registry.resolve_writer("xyz", domain="file"))
    original = writer._plan_frame
    checks = []

    def count(self, frame, *args, **kwargs):
        checks.append(id(frame))
        return original(self, frame, *args, **kwargs)

    monkeypatch.setattr(writer, "_plan_frame", count)
    return checks


@pytest.mark.parametrize("strict", [False, True])
def test_grid_changes_and_invalid_values_never_return_stale_bytes(strict, tmp_path):
    frame = AutoFileParser(DATA / "pyscf/water.molden")[0]
    frame.grid = ScalarGrid(origin=np.zeros(3), axes=np.eye(3), values=np.ones((2, 3, 4)))
    path = tmp_path / "grid.cube"
    with (
        patch.object(_cube_renderer, "prepare_cube", wraps=_cube_renderer.prepare_cube) as prepare,
        patch.object(_cube_renderer, "render_cube", wraps=_cube_renderer.render_cube) as render,
    ):
        check = frame.check_export("cube", file_path=path, strict=strict)
        assert check.ok and not render.called and prepare.call_count == 1
        values = frame.grid.values
        edit = np.asarray(values) if strict else values
        edit.T[3, 2, 1] = np.nan
        invalid = frame.format_transform(check, write_to_disk=True, return_report=True)
        assert not invalid.ok and invalid.value is None and not path.exists()
        assert frame.format_transform(check, return_report=True) == invalid
        assert prepare.call_count == 2 and not render.called

        edit[1, 2, 3] = 9
        first = frame.format_transform(check)
        assert frame.format_transform(check) == first
        assert (prepare.call_count, render.call_count) == (3, 1)
        edit.fill(np.inf)
        assert not frame.format_transform(check, write_to_disk=True, return_report=True).ok
        assert (prepare.call_count, render.call_count) == (4, 1) and not path.exists()

        edit.fill(0.125)
        current = frame.format_transform(check, write_to_disk=True, return_report=True)
        assert current.ok and path.read_text() == current.value != first
        assert frame.format_transform(check) == current.value
        assert (prepare.call_count, render.call_count) == (5, 2)
        assert check.ok and check.status == "ready" and check.value is None
    np.testing.assert_array_equal(AutoMemoryParser(path.read_text())[0].grid.values, values)


@pytest.mark.parametrize("strict", [False, True])
def test_plan_does_not_keep_replaced_frame_arrays_after_refresh(strict):
    frame = AutoFileParser(DATA / "pyscf/water.molden")[0]
    frame.grid = ScalarGrid(origin=np.zeros(3), axes=np.eye(3), values=np.ones((2, 2, 3)))
    original = weakref.ref(frame.grid.values)
    check = frame.check_export("cube", strict=strict)
    frame.grid.values = np.full((3, 4, 5), 7.0)
    result = frame.format_transform(check)
    gc.collect()
    assert original() is None
    np.testing.assert_array_equal(AutoMemoryParser(result)[0].grid.values, frame.grid.values)


def test_corrected_source_can_reuse_an_initial_failure_and_switch_modes():
    frame = AutoFileParser(DATA / "pyscf/water.molden")[0]
    check = frame.check_export("cube")
    assert not check.ok and frame.format_transform(check, return_report=True) == check
    frame.grid = ScalarGrid(origin=np.zeros(3), axes=np.eye(3), values=np.ones((2, 2, 2)))
    ready = frame.format_transform(check, return_report=True)
    assert ready.ok and ready.writer_modes == ("grid",)
    assert ready == frame.format_transform("cube", return_report=True)
    assert not check.ok and check.value is None
    frame.grid = None
    assert frame.format_transform(check, return_report=True) == check


@pytest.mark.parametrize("target", ["xyz", "molden", "wfn", "cube", "poscar", "cp2kinp"])
def test_missing_input_is_unaffected_by_warnings_that_have_not_run(target):
    frame = Frame(atoms=[2], kind_labels=["He"])
    check = frame.check_export(target, strict=True)
    assert check.missing
    with watch_preparations() as calls:
        frame.forces = np.ones((1, 3))
        frame.kind_labels[0] = "different"
        assert frame.format_transform(check, return_report=True) == check
        assert not calls.called


def test_repaired_control_checks_diagnostic_columns_without_rescanning_inputs(monkeypatch):
    atoms = np.full(8_000, 2)
    moments = np.ones(len(atoms))
    frame = Frame(atoms=atoms, kind_labels=["He"] * len(atoms))
    scans = []
    chunks = revision.iter_array_chunks

    def observe(values):
        if np.shares_memory(values, atoms):
            scans.append("atoms")
        if np.shares_memory(values, moments):
            scans.append("moments")
        yield from chunks(values)

    monkeypatch.setattr(revision, "iter_array_chunks", observe)
    checked = frame.check_export("incar", strict=True)
    assert checked.missing == ("incar",) and not scans
    atoms[0] = 1
    assert frame.format_transform(checked, return_report=True) == checked and not scans
    frame.incar = {"MAGMOM": moments}
    current = frame.format_transform(checked, return_report=True)
    assert current.ok and any("kind_labels" in w.fields for w in current.warnings)
    assert scans == ["moments", "atoms"]
    atoms[0] = 2
    after = frame.format_transform(checked, return_report=True)
    assert after.value == current.value and not any(
        "kind_labels" in w.fields for w in after.warnings
    )


@pytest.mark.parametrize("axes", [0, np.zeros((3, 3))])
def test_malformed_axes_do_not_hide_the_original_graph_failure(axes):
    frame = Frame(
        atoms=[6, 8],
        coords=np.zeros((2, 3)),
        topology_reconstruction_status="failed",
        cell=SimpleNamespace(pbc=axes),
    )
    checked = frame.check_export("smi")
    assert not checked.ok and checked.failure is not None
    assert frame.format_transform(checked, return_report=True) == checked
    frame.cell.pbc = (True,) * 3
    assert "periodic structure" in frame.format_transform(checked, return_report=True).failure.hint


@pytest.mark.parametrize("target", ["xyz", "cube", "smi", "invalid-target"])
def test_rejected_option_names_do_not_observe_arrays(monkeypatch, target):
    frame = Frame(atoms=[2], coords=np.zeros((1, 3)))
    unused = np.zeros(100_000)
    monkeypatch.setattr(
        revision, "iter_array_chunks", lambda _: pytest.fail("no writer was reached")
    )
    with watch_preparations() as calls:
        check = frame.check_export(target, strict=True, unknown_option=unused)
        assert not check.ok
        frame.coords[0, 1] = 1
        unused[-1] = 1
        assert frame.format_transform(check, return_report=True) == check
        assert calls.call_count == 1


@pytest.mark.parametrize("strict", [False, True])
@pytest.mark.parametrize("multiple", [False, True])
def test_failed_graph_observes_only_the_first_applicable_geometry_advice(strict, multiple):
    first = Frame(
        rdmol=Chem.MolFromSmiles("CO") if multiple else Chem.Mol(), coords=np.zeros((2, 3))
    )
    failed = Frame(
        atom_symbols=["C", "O"],
        coords=np.zeros((2, 3)),
        topology_reconstruction_status="failed",
        topology_reconstruction_diagnostics={
            "code": "INVALID_ELECTRONIC_TARGET",
            "message": "initial",
        },
    )
    source = File(frames=[first, failed]) if multiple else first
    options = {"frame": [0, 1, 0]} if multiple else {}
    checked = source.check_export("smi", strict=strict, **options)
    assert "matching coordinates" in checked.failure.hint
    with watch_preparations() as calls:
        first.atoms = [6, 8]
        changed = source.format_transform(checked, return_report=True)
        assert "matching coordinates" not in changed.failure.hint
        if multiple:
            assert "initial" in changed.failure.hint
        first.atoms[0] = 7
        assert source.format_transform(checked, return_report=True) == changed
        assert calls.call_count == 1
        first.atoms.pop()
        assert source.format_transform(checked, return_report=True) == checked
        assert calls.call_count == 2
        if multiple:
            failed.topology_reconstruction_diagnostics["message"] = "later"
            assert source.format_transform(checked, return_report=True) == checked
            assert calls.call_count == 2
            first.atoms.append(8)
            assert "later" in source.format_transform(checked, return_report=True).failure.hint
            assert calls.call_count == 3


@pytest.mark.parametrize("strict", [False, True])
def test_pending_warnings_return_when_a_different_record_is_repaired(strict):
    first = SimpleNamespace(atoms=[2], coords=[[0.0, 0.0, 0.0]])
    last = SimpleNamespace(atoms=[2], coords=[[1.0, 0.0, 0.0]])
    source = File(frames=[first, last])
    check = source.check_export("xyz", frame=[1, 0, 1], strict=strict)
    initial = source.format_transform(check, return_report=True)
    assert initial.ok and not initial.warnings
    with watch_preparations() as calls:
        first.coords = []
        missing = source.format_transform(check, return_report=True)
        assert missing.missing == ("coords",) and calls.call_count == 1
        last.forces = np.ones((1, 3))
        assert source.format_transform(check, return_report=True) == missing
        assert calls.call_count == 1

        first.coords = [[0.0, 0.0, 0.0]]
        repaired = source.format_transform(check, return_report=True)
        assert repaired.ok and repaired.value == initial.value
        assert any("forces" in w.fields for w in repaired.warnings)
        assert source.format_transform(check, return_report=True) == repaired
        assert calls.call_count == 2
        last.forces = None
        assert source.format_transform(check, return_report=True) == initial
        assert calls.call_count == 3


@pytest.mark.parametrize("sequence", [deque, UserList])
def test_replacing_a_frame_in_an_eager_sequence_drops_its_checked_record(sequence):
    frames = AutoMemoryParser(TRAJECTORY)
    source = File(frames=sequence([frames[0]]))
    check = source.check_export("xyz")
    first = source.format_transform(check)
    source.frames[0] = frames[1]
    assert source.format_transform(check) == source.format_transform("xyz") != first


@pytest.mark.parametrize("strict", [False, True])
def test_batch_reuses_siblings_when_only_one_loss_warning_changes(tmp_path, monkeypatch, strict):
    paths = [tmp_path / f"test{i}.fchk" for i in range(2)]
    for path in paths:
        path.write_bytes((DATA / "g16fchk/water_raman_hf_sto3g.fchk").read_bytes())
    batch = AutoParser(paths, n_jobs=1)
    check = batch.check_export("xyz", n_jobs=1, strict=strict)
    initial = batch.format_transform(check, return_report=True)
    checks = _count_xyz(monkeypatch)
    for job in batch:
        job[0].method = "B3LYP"
        job[0].forces = job[0].forces.copy()
    assert batch.format_transform(check, return_report=True) == initial
    assert not checks
    batch[1][0].forces = None
    refreshed = batch.format_transform(check, return_report=True)
    assert refreshed.ok and refreshed.outputs == initial.outputs
    assert refreshed.outcomes[0] == initial.outcomes[0]
    assert refreshed.outcomes[1].warnings != initial.outcomes[1].warnings
    assert batch.format_transform(check, return_report=True) == refreshed
    assert checks == [id(batch[1][0])]


def test_concurrent_reuse_refreshes_a_failed_render_only_once(monkeypatch):
    frame = AutoMemoryParser(TRAJECTORY)[0]
    writer = type(codec_registry.default_registry.resolve_writer("xyz", domain="frame"))
    calls = []

    def prepare(self, value, **kwargs):
        calls.append("check")
        position = value.coords.m[0, 2]

        def render():
            calls.append("render")
            if position == 0:
                raise FloatingPointError("invalid result")
            return f"result {position}"

        return WriterPlan(render)

    monkeypatch.setattr(writer, "prepare", prepare)
    check = frame.check_export("xyz")
    for _ in range(2):
        with pytest.raises(FloatingPointError, match="invalid result"):
            frame.format_transform(check)
    frame.coords.m[0, 2] = 4
    barrier = Barrier(5)

    def reuse(_):
        barrier.wait(timeout=20)
        return frame.format_transform(check)

    with ThreadPoolExecutor(max_workers=5) as pool:
        assert list(pool.map(reuse, range(5))) == ["result 4.0"] * 5
    assert calls == ["check", "render"] * 2


@pytest.mark.parametrize(("jobs", "strict"), [(1, False), (2, True)])
@pytest.mark.parametrize("embed", [False, True])
def test_batch_preflights_only_edited_selected_frames(tmp_path, monkeypatch, jobs, strict, embed):
    batch = _batch(tmp_path)
    frames = [2, 0, 2]
    options = {"frame": frames, "embed_in_one_file": embed, "n_jobs": jobs}
    expected = batch.format_transform("xyz", **options)
    checks = _count_xyz(monkeypatch)
    check = batch.check_export("xyz", **options, strict=strict)
    assert checks == [id(item[index]) for item in batch for index in (2, 0)]
    checks.clear()
    frames.clear()
    batch[0][1].coords.m[0, 2] += 5
    assert batch.format_transform(check) == expected and not checks
    edited = batch[1][2]
    target = np.asarray(edited.coords.m) if strict else edited.coords.m
    target[0, 2] = 8
    result = batch.format_transform(check, return_report=True)
    assert result.ok and result.outputs != expected
    assert result.outcomes[0].value == expected[result.outcomes[0].file_path]
    assert all(item.frame_indices == (2, 0, 2) for item in result.outcomes)
    assert batch.format_transform(check) == result.outputs and checks == [id(edited)]
    if strict:
        target[0, 2] = np.inf
    else:
        # Replacement must invalidate the selected position even if the
        # previous frame remains alive and has not been edited again.
        batch[1].frames[2] = SimpleNamespace(atoms=[2], coords=[])
    invalid_id = id(batch[1][2])
    failed = batch.format_transform(check, return_report=True)
    assert failed.outcomes[0] == result.outcomes[0] and not failed.outcomes[1].ok
    assert batch.format_transform(check, return_report=True) == failed
    assert checks == [id(edited), invalid_id]
    if not strict:
        batch[1].frames[2] = edited
    target[0, 2] = 2
    assert batch.format_transform(check) == expected
    assert checks == [id(edited), invalid_id, id(edited)]


def test_strict_batch_fingerprints_a_shared_grid_once_per_call(tmp_path):
    batch = _batch(tmp_path)
    values = np.ones((4, 4, 4097))[:, ::-1, :]
    grid = {"origin": np.zeros(3), "axes": np.eye(3), "values": values}
    with patch.object(revision, "options_revision", wraps=revision.options_revision) as capture:
        check = batch.check_export("cube", grid=grid, strict=True, n_jobs=1)
        assert check.ok and capture.call_count == 1
        values[-1, -1, -1] = np.nan
        result = batch.format_transform(check, return_report=True)
        assert len(result.failures) == 2 and capture.call_count == 2
        assert batch.format_transform(check, return_report=True) == result
        assert capture.call_count == 3


@pytest.mark.parametrize("embed", [True, False])
def test_worker_returns_unchanged_rendered_parts_to_the_parent(tmp_path, monkeypatch, embed):
    batch = _batch(tmp_path)
    writer = type(codec_registry.default_registry.resolve_writer("xyz", domain="file"))
    original = writer._plan_frame

    def measured(self, frame, *args, **kwargs):
        plan = original(self, frame, *args, **kwargs)
        log = tmp_path / f"{Path(frame.file_path).stem}-{frame.frame_id}.log"

        def render_once():
            with log.open("a") as handle:
                handle.write("render\n")
            return plan.render()

        return replace(plan, render=render_once)

    monkeypatch.setattr(writer, "_plan_frame", measured)
    check = batch.check_export("xyz", frame="all", embed_in_one_file=embed, n_jobs=2)
    initial = batch.format_transform(check, return_report=True)
    assert initial.ok and len(list(tmp_path.glob("*.log"))) == 6
    for index in (0, 1):
        batch[index][index].coords.m[0, 2] += 10
    updated = batch.format_transform(check, return_report=True)
    assert updated.ok and updated.outputs != initial.outputs
    assert batch.format_transform(check, n_jobs=1) == updated.outputs
    for i in range(2):
        for j in range(3):
            assert (tmp_path / f"sample{i}-{j}.log").read_text() == "render\n" * (1 + (i == j))


def test_removed_and_restored_selection_invalidates_all_changed_records(monkeypatch):
    file = AutoMemoryParser(TRAJECTORY)
    checks = _count_xyz(monkeypatch)
    check = file.check_export("xyz", frame="all")
    assert file.format_transform(check)
    checks.clear()
    removed = file.frames.pop()
    file[0].coords.m[0, 2] = 14
    failed = file.format_transform(check, return_report=True)
    assert not failed.ok and not checks
    file.frames.append(removed)
    updated = file.format_transform(check)
    assert checks == [id(file[0]), id(file[2])]
    assert updated == file.format_transform("xyz", frame="all")


@pytest.mark.parametrize("invalid", [[], [[0, 0, np.inf]]])
def test_unchanged_bad_record_keeps_its_diagnostic_while_other_frames_change(monkeypatch, invalid):
    file = AutoMemoryParser(TRAJECTORY)
    checks = _count_xyz(monkeypatch)
    original = file[1]
    file.frames[1] = SimpleNamespace(atoms=[2], coords=invalid)
    check = file.check_export("xyz", frame="all")
    assert not check.ok and checks == [id(file[0]), id(file[1])]
    checks.clear()
    file[0].coords.m[0, 1] = 42
    assert file.format_transform(check, return_report=True) == check
    assert checks == [id(file[0])]
    checks.clear()
    file.frames[1] = original
    output = file.format_transform(check)
    assert checks == [id(file[1]), id(file[2])]
    assert output == file.format_transform("xyz", frame="all")


def test_rechecking_cannot_approve_a_changed_destination(tmp_path):
    source = AutoMemoryParser(TRAJECTORY)
    path = tmp_path / "preview.xyz"
    path.write_text("original")
    check = source.check_export("xyz", file_path=path)
    preview = source.format_transform(check)
    path.write_text("someone else's file")
    source[-1].coords.m[0, 2] = 49
    blocked = source.format_transform(check, write_to_disk=True, return_report=True)
    assert blocked.failure.code == "output_conflict" and path.read_text() == "someone else's file"
    assert source.format_transform(check) == source.format_transform("xyz") != preview


@pytest.mark.parametrize("new_target", [False, True])
def test_correcting_an_initial_failure_preserves_paths_and_stamps(
    tmp_path, monkeypatch, new_target
):
    class Frame(FrameFormatTransformMixin):
        atoms = [2]
        coords = []

    source = Frame()
    monkeypatch.chdir(tmp_path)
    check = source.check_export("xyz", file_path="fixed.tmp")
    assert check.failure.code == "missing_data"
    destination = tmp_path / "fixed.xyz"
    if new_target:
        destination.write_text("created later")
    work = tmp_path / "work"
    work.mkdir()
    monkeypatch.chdir(work)
    source.coords = [[0, 1, 2]]
    current = source.format_transform(check, return_report=True, write_to_disk=True)
    if new_target:
        assert current.failure.code == "output_conflict"
        assert destination.read_text() == "created later"
    else:
        assert current.ok and current.output_paths == ("fixed.xyz",)
        assert destination.read_text() == current.value
    assert not list(work.iterdir())


def test_versioned_third_party_data_and_strict_validation():
    class Frame(FrameFormatTransformMixin):
        __molop_revision__ = 0
        atoms = [2] * 600
        coords = np.zeros((600, 3))

    frame = Frame()
    assert not frame.check_export("xyz", strict="false").ok
    check = frame.check_export("xyz")
    initial = frame.format_transform(check)
    frame.coords[-1] = [4, 7, 8]
    frame.__molop_revision__ += 1
    assert frame.format_transform(check) == frame.format_transform("xyz") != initial
    with pytest.raises(ValueError, match="fixes"):
        frame.format_transform(check, strict=True)
