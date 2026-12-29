"""A checked batch can publish the same records without visiting the frames again."""

from __future__ import annotations

import gc
import os
import pickle
import warnings
import weakref
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np
import pytest
from joblib import parallel_backend
from rdkit import Chem

from molop import AutoMemoryParser, AutoParser, ExportReport
from molop.cli import state_machine
from molop.config import molopconfig
from molop.io import codec_registry
from molop.io.base_models.DataClasses import ScalarGrid
from molop.io.codecs._export.prepared import PreparedExport, batch_export_context
from molop.utils.execution import _reusable_loky_executor


def _batch(folder, counts=(2, 2), *, n_jobs=1):
    paths = []
    for index, count in enumerate(counts):
        path = folder / f"input{index}.xyz"
        path.write_text("".join(f"2\nH2\nH 0 0 0\nH 0 0 {0.74 + i * 0.01}\n" for i in range(count)))
        paths.append(path)
    return AutoParser(paths, n_jobs=n_jobs)


def test_parallel_parse_and_render_reuse_the_same_workers(tmp_path, monkeypatch):
    from joblib._memmapping_reducer import TemporaryResourcesManager
    from joblib.parallel import LokyBackend

    from molop.utils.execution import native_reconstruction_guard

    if molopconfig.effective_max_jobs < 2:
        pytest.skip("Requires two process workers")
    # A regular temp directory delays creation until an array actually needs
    # mapping. No folder should accumulate a new exit callback on every call.
    monkeypatch.setenv("JOBLIB_TEMP_FOLDER", str(tmp_path))
    monkeypatch.setattr(molopconfig, "parallel_max_size", 524291)
    # Keep thread limits constant when the parser and the writer use
    # different degrees of parallelism.
    for variable in LokyBackend.MAX_NUM_THREADS_VARS:
        monkeypatch.setenv(variable, "1")
    callbacks = weakref.WeakSet()
    registrations = []
    register = TemporaryResourcesManager.register_folder_finalizer

    def observe(manager, folder, context_id):
        register(manager, folder, context_id)
        registrations.append(context_id)
        callbacks.add(manager._finalizers[context_id])

    monkeypatch.setattr(TemporaryResourcesManager, "register_folder_finalizer", observe)
    # More than twice the worker count keeps small inputs on the parallel path.
    batch = _batch(tmp_path, counts=(2,) * 5, n_jobs=2)
    assert all(job[0].next is job[1] and job[1].prev is job[0] for job in batch)
    pool = _reusable_loky_executor()
    assert pool is not None
    initial = len(callbacks)
    assert initial == len(registrations) > 0
    for jobs in (2, min(3, molopconfig.effective_max_jobs), 2):
        # Simulate the empty directory joblib eagerly creates on /dev/shm.
        Path(pool._temp_folder_manager.resolve_temp_folder_name()).mkdir(exist_ok=True)
        assert len(batch.format_transform("xyz", n_jobs=jobs)) == 5
        assert _reusable_loky_executor() is pool
        assert len(callbacks) == len(registrations) == initial

    # A changed worker environment requires replacement. Neither that nor the
    # transition to native reconstruction should leak registrations.
    monkeypatch.setenv("OMP_NUM_THREADS", "2")
    assert len(batch.format_transform("xyz", n_jobs=2)) == 5
    assert _reusable_loky_executor() is not pool
    assert len(callbacks) == initial
    with native_reconstruction_guard():
        assert not callbacks


def _forbid_work(*args, **kwargs):
    pytest.fail("Publishing a checked batch must not access frames, reconstruct or render")


def test_parallel_cube_reuses_one_mapping_per_shared_grid(tmp_path, monkeypatch):
    from molop.io.logic.wavefunction import _cube_renderer
    from molop.unit import atom_ureg

    if molopconfig.effective_max_jobs < 2:
        pytest.skip("Requires two process workers")
    batch = _batch(tmp_path, (1, 1))
    values = np.arange(512.0).reshape(8, 8, 8)[:, :, ::2]
    grid = ScalarGrid(origin=np.zeros(3), axes=np.eye(3), values=values)
    render = _cube_renderer.render_cube

    def observe_mapping(cube):
        volume = getattr(cube.values, "magnitude", cube.values)
        assert isinstance(volume, np.memmap)
        return f"{volume.filename}\n{render(cube)}"

    monkeypatch.setattr(molopconfig, "parallel_max_size", 1024)
    monkeypatch.setattr(_cube_renderer, "render_cube", observe_mapping)

    def verify(texts, expected):
        mappings = set()
        for text in texts.values():
            path, body = text.split("\n", 1)
            mappings.add(path)
            np.testing.assert_array_equal(AutoMemoryParser(body)[0].grid.values, expected)
        assert len(texts) == 2 and len(mappings) == 1

    checked = batch.check_export("cube", grid=grid, n_jobs=2)
    verify(batch.format_transform(checked), values)
    grid.values[0, 0, 0] = -1
    verify(batch.format_transform(checked), values)
    density = atom_ureg.Quantity(values, "angstrom**-3")
    raw = {"origin": [0, 0, 0], "axes": np.eye(3), "values": density, "kind": "electron_density"}
    verify(batch.format_transform("cube", grid=raw, n_jobs=2), density.m_as("bohr**-3"))


@pytest.mark.parametrize(
    ("jobs", "layout"),
    [(1, "reversed"), (2, "reversed"), (2, "transposed"), (2, "private"), (2, "contiguous")],
)
def test_batch_borrows_a_shared_grid_for_the_lifetime_of_the_check(tmp_path, jobs, layout):
    batch = _batch(tmp_path, (1, 1))
    path = tmp_path / "volume.npy"
    np.save(path, np.arange(24.0).reshape(2, 3, 4))
    volume = np.load(path, mmap_mode="c" if layout == "private" else "r")
    borrowed = weakref.ref(volume)
    if layout == "private":
        volume[1] += 10
    if layout == "reversed":
        view = volume[:, ::-1]
    elif layout == "transposed":
        view = volume.T
    else:
        view = volume
    expected = np.array(view)
    grid = ScalarGrid(origin=np.zeros(3), axes=np.eye(3), values=view)
    check = batch.check_export("cube", grid=grid, n_jobs=jobs)
    assert check.ok and not check.outputs
    del grid, volume, view
    gc.collect()
    assert borrowed() is not None
    texts = batch.format_transform(check, n_jobs=jobs)
    gc.collect()
    assert borrowed() is not None
    assert len(texts) == 2
    for text in texts.values():
        np.testing.assert_array_equal(AutoMemoryParser(text)[0].grid.values, expected)
    assert batch.format_transform(check) == texts
    direct = batch.format_transform(
        "cube", grid={"origin": [0, 0, 0], "axes": np.eye(3), "values": expected}, n_jobs=1
    )
    assert direct == texts
    # A later edit to a frame must still be able to use the supplied grid.
    batch[0][0].coords.m[0, 0] = 2
    refreshed = batch.format_transform(check)
    assert refreshed != texts
    del check
    gc.collect()
    assert borrowed() is None


@pytest.mark.parametrize("explicit", [False, True])
@pytest.mark.parametrize("target, options", [("xyz", {}), ("sdf", {"engine": "rdkit"})])
@pytest.mark.parametrize("prewarm", [False, True])
def test_direct_and_checked_batch_validate_once_before_rendering(
    tmp_path, monkeypatch, explicit, target, options, prewarm
):
    monkeypatch.setattr(molopconfig, "prewarm_topologies", prewarm)
    batch = _batch(tmp_path)
    writer = type(codec_registry.default_registry.resolve_writer(target))
    validate = codec_registry._check_writer_options
    prepare = writer.prepare
    events = []

    def validate_options(*args, **kwargs):
        events.append("options")
        return validate(*args, **kwargs)

    def watch(writer, value, **kwargs):
        events.append("prepare")
        plan = prepare(writer, value, **kwargs)

        def render():
            events.append("render")
            return plan.render()

        return replace(plan, render=render)

    monkeypatch.setattr(codec_registry, "_check_writer_options", validate_options)
    monkeypatch.setattr(writer, "prepare", watch)
    monkeypatch.setattr(writer, "write", _forbid_work)
    if explicit:
        check = batch.check_export(target, n_jobs=1, **options)
        assert check.ok and events == ["options", "prepare", "prepare"]
        preview = batch.format_transform(check, return_report=True)
        assert batch.format_transform(check) == preview.outputs
    else:
        preview = batch.format_transform(target, n_jobs=1, return_report=True, **options)
    assert preview.ok and len(preview.outputs) == 2
    assert events == ["options", "prepare", "prepare", "render", "render"]


@pytest.mark.parametrize("domain", ["frame", "file", "batch"])
def test_direct_export_stops_before_graph_work_on_invalid_options(tmp_path, monkeypatch, domain):
    batch = _batch(tmp_path)
    model = {"frame": batch[0][0], "file": batch[0], "batch": batch}[domain]
    monkeypatch.setattr(molopconfig, "prewarm_topologies", True)
    monkeypatch.setattr("molop.io.base_models.Molecule.reconstruct_topologies_batch", _forbid_work)
    monkeypatch.setattr(
        "molop.io.base_models.Molecule.Molecule._reconstruct_single_topology", _forbid_work
    )
    result = model.format_transform("sdf", engine="invalid", return_report=True)
    outcomes = result.outcomes if domain == "batch" else [result]
    assert all(not item.ok and "engine" in item.failure.message for item in outcomes)
    assert all(frame.topology_reconstruction_status is None for file in batch for frame in file)


@pytest.mark.parametrize("jobs", [1, 2])
def test_cli_check_never_renders_or_retains_a_plan(tmp_path, monkeypatch, jobs):
    batch = _batch(tmp_path, (1, 2))
    output = tmp_path / "new"
    operation = state_machine.OperationCall(
        spec=state_machine.OPERATION_REGISTRY["format-transform"],
        params=state_machine.FormatTransformParams(
            format="xyz", frame="1", output_dir=output, check=True, n_jobs=jobs
        ),
    )
    with monkeypatch.context() as patch:
        patch.setattr(batch, "parallel_execute", _forbid_work)
        patch.setattr(codec_registry, "write", _forbid_work)
        patch.setattr(codec_registry, "write_frame", _forbid_work)
        patch.setattr(PreparedExport, "capture", _forbid_work)
        patch.setattr("molop.io._output_paths._snapshot_inputs", _forbid_work)
        patch.setattr("molop.io._output_paths._OutputFile.capture", _forbid_work)
        report = state_machine._execute_operation(
            batch, operation, state_machine.BatchInputConfig(pattern="*.xyz")
        )
    assert report._prepared is None and not output.exists()
    assert [item.status for item in report.outcomes] == ["failed", "ready"]
    check = batch.check_export("xyz", frame=1, output_dir=output, n_jobs=jobs)
    assert check.to_dict() == report.to_dict()
    assert batch.format_transform(check)[batch.file_paths[1]]


def test_threaded_diagnostics_leave_nested_writer_checks_reusable(tmp_path, monkeypatch):
    batch = _batch(tmp_path)
    prepare = codec_registry.prepare_writer
    nested = {}

    def writer(target, job, **kwargs):
        if kwargs["domain"] == "file":
            frame = job[0]
            nested[job.file_path] = frame.format_transform(frame.check_export("xyz"))
        return prepare(target, job, **kwargs)

    with (
        monkeypatch.context() as patch,
        parallel_backend("threading"),
        batch_export_context(retain=False),
    ):
        patch.setattr(os, "chdir", _forbid_work)
        patch.setattr(codec_registry, "prepare_writer", writer)
        report = batch.check_export("xyz", n_jobs=2)
    assert report.ok and report._prepared is None
    assert nested == batch.format_transform("xyz", frame=0, n_jobs=1)


@pytest.mark.parametrize("jobs", [1, 2])
def test_execute_parallel_graph_plans_without_reloading_source_frames(tmp_path, monkeypatch, jobs):
    monkeypatch.setattr(molopconfig, "prewarm_topologies", True)
    batch = _batch(tmp_path)
    output = tmp_path / "out"
    check = batch.check_export(
        "sdf", frame=[1, 0], embed_in_one_file=False, output_dir=output, n_jobs=jobs
    )
    assert check.ok and check.outputs == {} and not output.exists()
    assert all(o.status == "ready" and o.value is None for o in check.outcomes)
    assert all(o._prepared is None for o in check.outcomes)
    with pytest.raises(ValueError, match="original check_export"):
        batch[0].format_transform(check.outcomes[0])
    assert "M  END" not in repr(check) + str(check.to_dict()) + str(asdict(check))
    assert b"M  END" not in pickle.dumps(check)

    for file_type in {type(file) for file in batch}:
        monkeypatch.setattr(file_type, "frames", property(_forbid_work))
    monkeypatch.setattr(codec_registry, "write", _forbid_work)
    monkeypatch.setattr(codec_registry, "writer_requires_graph", _forbid_work)
    monkeypatch.setattr(batch, "_prewarm_topologies", _forbid_work)
    monkeypatch.setattr(batch, "parallel_execute", _forbid_work)

    memory = batch.format_transform(check, return_report=True, n_jobs=jobs)
    assert list(memory.outputs) == batch.file_paths and not output.exists()
    assert all(o.status == "rendered" and not o.output_paths for o in memory.outcomes)
    records = batch.format_transform(check)
    assert records == memory.outputs
    records[batch.file_paths[0]].clear()
    written = batch.format_transform(check, write_to_disk=True, return_report=True)
    assert written.outputs == memory.outputs and check.outputs == {}
    for preview, item in zip(check.outcomes, written.outcomes, strict=True):
        assert item.status == "written" and item.frame_indices == (1, 0)
        assert item.warnings == preview.warnings
        assert item.writer_modes == preview.writer_modes
        assert item.output_paths == preview.output_paths
        assert [Path(p).read_text() for p in item.output_paths] == item.value
        for block, z in zip(item.value, [0.75, 0.74], strict=True):
            mol = Chem.MolFromMolBlock(block, removeHs=False)
            assert mol.GetNumBonds() == 1
            assert mol.GetConformer().GetAtomPosition(1).z == pytest.approx(z)


@pytest.mark.parametrize("embed", [False, True])
def test_prepared_mixed_batch_protects_even_unsuccessful_inputs(tmp_path, embed):
    batch = _batch(tmp_path, (1, 2))
    output = tmp_path / "out"
    output.mkdir()
    destination = output / ("input1.xyz" if embed else "input1001.xyz")
    destination.write_bytes(b"previous output")
    check = batch.check_export("xyz", frame=1, embed_in_one_file=embed, output_dir=output, n_jobs=1)
    first, second = batch.file_paths
    failed, ready = check.outcomes
    assert failed.failure.code == "invalid_frame" and ready.ok
    records = batch.format_transform(check)
    assert list(records) == [first, second]
    assert records[first] == ("" if embed else []) and records[second]

    assert ready.output_paths == (str(destination),)
    # The destination stays unchanged, but it now aliases the failed input.
    # A destination fingerprint alone cannot detect this conflict.
    before = Path(first).read_bytes()
    Path(first).unlink()
    Path(first).hardlink_to(destination)
    conflict = batch.format_transform(check, write_to_disk=True, return_report=True)
    assert conflict.outcomes[0] == failed
    assert conflict.outcomes[1].failure.code == "output_conflict"
    with pytest.raises(FileExistsError, match="overwrite input"):
        batch.format_transform(check, write_to_disk=True)
    assert destination.samefile(first) and Path(first).read_bytes() == b"previous output"

    Path(first).unlink()
    Path(first).write_bytes(before)
    report = batch.format_transform(check, write_to_disk=True, return_report=True)
    assert report.failures == (failed,) and report.outputs == {second: records[second]}
    assert destination.read_text() == (records[second] if embed else records[second][0])


def test_checked_batch_revalidates_all_destinations_before_writing_any(tmp_path):
    batch = _batch(tmp_path)
    output = tmp_path / "out"
    check = batch.check_export("xyz", output_dir=output, n_jobs=1)
    output.mkdir()
    first, second = [Path(o.output_paths[0]) for o in check.outcomes]
    first.write_bytes(b"preserved")
    second.hardlink_to(first)
    report = batch.format_transform(check, write_to_disk=True, return_report=True)
    assert len(report.failures) == 2 and not report.outputs
    assert all(o.failure.code == "output_conflict" for o in report.outcomes)
    assert first.samefile(second) and first.read_bytes() == b"preserved"
    assert not list(output.glob(".molop-*"))


@pytest.mark.parametrize("explicit", [False, True])
def test_disk_conflict_preserves_another_files_render_failure(tmp_path, monkeypatch, explicit):
    batch = _batch(tmp_path)
    output = tmp_path / "out"
    output.mkdir()
    writer = type(codec_registry.default_registry.resolve_writer("xyz"))
    prepare = writer.prepare
    first, second = batch.file_paths
    conflict = output / Path(second).name

    def prepare_one(self, source, **kwargs):
        work = prepare(self, source, **kwargs)

        def render():
            if source.file_path == first:
                raise ValueError("first render failed")
            conflict.write_bytes(b"keep me")
            return work.render()

        return replace(work, render=render)

    monkeypatch.setattr(writer, "prepare", prepare_one)
    options = {"output_dir": output, "n_jobs": 1}
    if explicit:
        target = batch.check_export("xyz", **options)
        assert target.ok
        options = {}
    else:
        target = "xyz"
    result = batch.format_transform(target, write_to_disk=True, return_report=True, **options)
    failed, blocked = result.failures
    assert failed.failure.message == "first render failed"
    assert blocked.failure.code == "output_conflict" and conflict.read_bytes() == b"keep me"
    assert not (output / Path(first).name).exists()
    if explicit:
        assert batch.format_transform(target, write_to_disk=True, return_report=True) == result


def test_prepared_batch_stages_every_output_before_publication(tmp_path, monkeypatch):
    batch = _batch(tmp_path)
    output = tmp_path / "out"
    output.mkdir()
    for source in batch.file_paths:
        (output / Path(source).name).write_bytes(b"old")
    check = batch.check_export("xyz", output_dir=output, n_jobs=1)
    assert check.ok
    write = Path.write_bytes

    def fail_second(path, data):
        if path.name == "input1.xyz":
            raise OSError("out of space")
        return write(path, data)

    monkeypatch.setattr(Path, "write_bytes", fail_second)
    report = batch.format_transform(check, write_to_disk=True, return_report=True)
    assert len(report.failures) == 2 and not report.outputs
    assert all(item.failure.code == "output_error" for item in report.outcomes)
    assert [path.read_bytes() for path in output.iterdir()] == [b"old", b"old"]


def test_check_retains_worker_exceptions_and_keeps_successes_ordered(tmp_path, monkeypatch):
    batch = _batch(tmp_path)
    first, second = batch.file_paths
    file_type = type(batch[0])
    original = file_type.check_export

    def fail_one(file, *args, **options):
        if file.file_path == first:
            raise RuntimeError("check failed")
        return original(file, *args, **options)

    monkeypatch.setattr(file_type, "check_export", fail_one)
    check = batch.check_export("xyz", n_jobs=1)
    assert check.failures[0].failure.message == "check failed"
    report = batch.format_transform(check, return_report=True)
    assert report.failures == check.failures and list(report.outputs) == [second]
    assert batch.format_transform(check) == {first: "", **report.outputs}


def test_blocked_check_preserves_batch_failure_instead_of_empty_outputs(tmp_path):
    batch = _batch(tmp_path)
    check = batch.check_export("xyz", output_dir=tmp_path, n_jobs=1)
    assert check.failures and not check.succeeded
    assert batch.format_transform(check, return_report=True) == check
    with pytest.raises(FileExistsError, match="overwrite input"):
        batch.format_transform(check, write_to_disk=True)


def test_reuse_preserves_report_warnings_and_replays_only_unreported_warnings():
    source = Path(__file__).parent / "test_files" / "vasp_structure" / "POSCAR"
    batch = AutoParser([source], n_jobs=1)
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        check = batch.check_export("vaspinp", incar={"NSW": 0}, kpoints=(2, 2, 2), n_jobs=1)
        report = batch.format_transform(check, return_report=True)
    assert report.ok and report.outcomes[0].warnings == check.outcomes[0].warnings
    assert any(w.code == "missing_potcar" for w in check.outcomes[0].warnings)
    with pytest.warns(RuntimeWarning, match="POTCAR") as notes:
        assert batch.format_transform(check) == report.outputs
    assert len(notes) == 1


def test_reusing_checked_directory_bundle_protects_inputs_and_optional_members(tmp_path):
    sources = []
    for name in ("left", "right"):
        source = tmp_path / f"{name}.poscar"
        source.write_text("He\n1\n8 0 0\n0 8 0\n0 0 8\nHe\n1\nDirect\n0 0 0\n")
        sources.append(source)
    batch = AutoParser(sources, n_jobs=1)
    output = tmp_path / "jobs"
    potential = tmp_path / "library"
    original = b"PAW_PBE He synthetic\r\n\xff\x00\r\nEnd of Dataset\r\n"
    potential.write_bytes(original)
    check = batch.check_export(
        "vaspinp",
        output_dir=output,
        incar={"KSPACING": 0.3},
        potcar={"He": potential},
        overwrite=True,
        n_jobs=2,
    )
    assert check.ok and not output.exists()
    assert b"synthetic" not in pickle.dumps(check)
    first, second = [output / f"{path.stem}.vaspinp" for path in sources]
    second.mkdir(parents=True)
    stale = second / "KPOINTS"
    stale.write_bytes(b"old mesh")
    with pytest.raises(FileExistsError, match="KPOINTS"):
        batch.format_transform(check, write_to_disk=True)
    assert not first.exists() and stale.read_bytes() == b"old mesh"
    stale.unlink()

    member = second / "POTCAR"
    member.hardlink_to(potential)
    with pytest.raises(FileExistsError):
        batch.format_transform(check, write_to_disk=True)
    assert member.samefile(potential) and not first.exists()
    member.unlink()
    assert all(bundle["POTCAR"] == original for bundle in batch.format_transform(check).values())
    potential.write_bytes(b"now different")
    report = batch.format_transform(check, write_to_disk=True, return_report=True)
    assert report.ok and all(o.status == "written" for o in report.outcomes)
    for directory in first, second:
        assert (directory / "POTCAR").read_bytes() == original
        assert not (directory / "KPOINTS").exists()


def test_reused_processes_resolve_relative_inputs_and_outputs_at_check_time(tmp_path, monkeypatch):
    files = [tmp_path / name for name in ("left.poscar", "right.poscar")]
    for path in files:
        path.write_text("He\n1\n8 0 0\n0 8 0\n0 0 8\nHe\n1\nDirect\n0 0 0\n")
    batch = AutoParser(files, n_jobs=1)
    options = {"incar": {"KSPACING": 0.3}, "potcar": "POTCAR", "n_jobs": 2}
    old = tmp_path / "first"
    current = tmp_path / "second"
    old.mkdir()
    current.mkdir()
    monkeypatch.chdir(old)
    (old / "POTCAR").write_bytes(b"PAW_PBE He old\nEnd of Dataset\n")
    warm = batch.check_export("vaspinp", output_dir="jobs", **options)
    assert warm.ok
    monkeypatch.chdir(current)
    missing = batch.check_export("vaspinp", **options)
    assert all(item.failure.code == "missing_data" for item in missing.outcomes)
    new = b"PAW_PBE He local\r\nEnd of Dataset\r\n"
    (current / "POTCAR").write_bytes(new)
    check = batch.check_export("vaspinp", output_dir="jobs", **options)
    assert check.ok and not (current / "jobs").exists()
    assert all(bundle["POTCAR"] == new for bundle in batch.format_transform(check).values())

    monkeypatch.chdir(tmp_path)
    batch[1][0].coords.m[0, 2] = 3
    report = batch.format_transform(check, write_to_disk=True, return_report=True)
    assert report.ok and Path.cwd() == tmp_path
    assert "0.375" in report.outcomes[1].value["POSCAR"]
    for path in files:
        assert (current / "jobs" / f"{path.stem}.vaspinp" / "POTCAR").read_bytes() == new
    assert not (old / "jobs").exists() and not (tmp_path / "jobs").exists()


def test_reuse_rejects_retargeting_reselection_or_replacing_checked_items(tmp_path):
    batch = _batch(tmp_path)
    check = batch.check_export("xyz", n_jobs=1)
    assert check.ok
    altered = replace(check, outcomes=tuple(reversed(check.outcomes)))
    rendered = batch.format_transform(check, return_report=True)
    for source, planned, options in [
        (batch, check, {"frame": 0}),
        (batch, check, {"frame": -1}),
        (batch, check, {"embed_in_one_file": True}),
        (batch, check, {"embed_in_one_file": False}),
        (batch, check, {"comment": "new"}),
        (batch, check, {"output_dir": tmp_path / "out"}),
        (batch, check, {"write_to_disk": True}),
        (batch, check, {"write_to_disk": "false"}),
        (batch, check, {"n_jobs": "two"}),
        (batch[:], check, {}),
        (batch, ExportReport(check.outcomes), {}),
        (batch, pickle.loads(pickle.dumps(check)), {}),
        (batch, altered, {}),
        (batch, rendered, {}),
    ]:
        with pytest.raises((ValueError, TypeError)):
            source.format_transform(planned, **options)
        failure = source.format_transform(planned, return_report=True, **options)
        assert len(failure.failures) == 2 and not failure.outputs
    with pytest.raises(TypeError, match="batch"):
        batch.format_transform(check.outcomes[0])
    with pytest.raises(ValueError, match="check_export"):
        batch.format_transform(check, None, -1)
    del batch[0]
    with pytest.raises(ValueError):
        batch.format_transform(check)
    assert not (tmp_path / "out").exists()


@pytest.mark.parametrize("backend", ["threading", "loky"])
def test_pending_graphs_run_safely_without_prewarm(tmp_path, monkeypatch, backend):
    batch = _batch(tmp_path)
    monkeypatch.setattr(molopconfig, "prewarm_topologies", False)
    with parallel_backend(backend):
        check = batch.check_export("sdf", n_jobs=2)
        assert check.ok
        report = batch.format_transform(check, return_report=True)
        assert report.ok and len(report.outputs) == 2
        assert batch.format_transform(check) == report.outputs
    assert all(f.topology_reconstruction_status is None for file in batch for f in file)


@pytest.mark.parametrize("prewarm", [True, False])
def test_process_graph_writers_do_not_serialize_unrelated_results(tmp_path, monkeypatch, prewarm):
    class LocalGrid(np.ndarray):
        def __reduce_ex__(self, protocol):
            raise TypeError("Graph output must not serialize the scalar grid")

    monkeypatch.setattr(molopconfig, "prewarm_topologies", prewarm)
    sample = Path(__file__).parent / "test_files/pyscf/water.molden"
    names = [tmp_path / f"{i}.molden" for i in range(2)]
    for path in names:
        path.write_bytes(sample.read_bytes())
    batch = AutoParser(names, n_jobs=1)
    for job in batch:
        grid = ScalarGrid(origin=[0, 0, 0], axes=np.eye(3), values=np.ones((2, 2, 2)))
        job[0].grid = grid
        job[0].grid.values = grid.values.view(LocalGrid)
    with parallel_backend("loky"):
        for target in ("sdf", "smi", "cml"):
            checked = batch.check_export(target)
            direct = batch.format_transform(target, n_jobs=2, return_report=True)
            assert direct.ok and len(direct.outputs) == len(batch)
            assert direct.outputs == batch.format_transform(checked, n_jobs=1)


def test_direct_process_graph_writers_keep_the_callers_stereochemistry_policy(
    tmp_path, monkeypatch
):
    monkeypatch.setattr(molopconfig, "prewarm_topologies", False)
    monkeypatch.setattr(molopconfig, "make_stereochemistry", False)
    names = [tmp_path / f"{i}.xyz" for i in range(2)]
    for path in names:
        path.write_text(
            "5\nCHBrClF\nC 0 0 0\nH 0.63 0.63 0.63\nF 0.78 -0.78 -0.78\n"
            "Cl -1.02 1.02 -1.02\nBr -1.12 -1.12 1.12\n"
        )
    batch = AutoParser(names, n_jobs=1)
    for job in batch:
        job[0].topology_make_stereochemistry = None
    with parallel_backend("loky"):
        check = batch.check_export("smi", n_jobs=2)
        direct = batch.format_transform("smi", n_jobs=2)
        assert direct == batch.format_transform(check) == batch.format_transform("smi", n_jobs=1)
    assert all(smiles and "@" not in smiles for smiles in direct.values())
