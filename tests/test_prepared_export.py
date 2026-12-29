"""An explicit check binds one plan to its source and caches the first execution."""

from __future__ import annotations

import gc
import pickle
import weakref
from dataclasses import asdict, fields, replace
from inspect import signature
from types import SimpleNamespace
from typing import get_type_hints
from unittest.mock import patch

import pytest
from _helpers_export import File

from molop import AutoMemoryParser, AutoParser, ExportOutcome, ExportReport
from molop.config import molopconfig
from molop.io import codec_registry
from molop.io.base_models._format_transform import FrameFormatTransformMixin
from molop.io.base_models.Molecule import reconstruct_topologies_batch
from molop.io.codec_exceptions import ConversionError, MissingExportData, UnsupportedFormatError
from molop.io.codec_types import StructureLevel
from molop.io.codecs.writer_requirements import WriterMode


SAMPLE = "1\nfirst\nHe 0 0 1\n1\nsecond\nHe 0 0 2\n"


def _unexpected(*args, **kwargs):
    pytest.fail("A checked export must not re-enter dispatch or load source data")


@pytest.mark.parametrize("single", [True, False])
def test_reuse_never_rereads_a_frame_or_dispatches_again(tmp_path, monkeypatch, single):
    source = AutoMemoryParser(SAMPLE)
    if single:
        source = source[-1]
    path = tmp_path / "结果.xyz"
    options = {"comment": "带单位 Å"}
    direct = source.format_transform("xyz", **options)
    check = source.check_export(" XYZ ", file_path=path, **options)
    assert check.ok and check.value is None and check.format == "xyz"
    assert check.status == "ready" and not path.exists()
    monkeypatch.setattr(codec_registry, "writer_requires_graph", _unexpected)
    monkeypatch.setattr(codec_registry, "write_frame", _unexpected)
    monkeypatch.setattr(codec_registry, "write", _unexpected)
    monkeypatch.setattr(
        type(source), "coords" if single else "frames", property(_unexpected), raising=False
    )
    preview = source.format_transform(check, return_report=True)
    assert preview.value == direct and preview.status == "rendered"
    assert not preview.output_paths and not path.exists()
    result = source.format_transform(format=check, write_to_disk=True, return_report=True)
    assert result.status == "written" and result.output_paths == check.output_paths
    assert result.value == direct and path.read_bytes() == direct.encode()
    assert check.status == "ready" and check.value is None
    assert source.format_transform(check) == direct


def test_duck_typed_source_without_weak_reference_support():
    source = SimpleNamespace(atoms=[2], coords=[[1, 2, 3]])
    check = FrameFormatTransformMixin.check_export(source, "xyz")
    assert check.ok
    text = FrameFormatTransformMixin.format_transform(source, check)
    assert AutoMemoryParser(text)[0].coords.magnitude.tolist() == [[1, 2, 3]]
    source.coords = []
    failed = FrameFormatTransformMixin.format_transform(source, check, return_report=True)
    assert failed.failure and failed.value is None
    assert failed.failure == FrameFormatTransformMixin.check_export(source, "xyz").failure
    source.coords = [[3, 2, 1]]
    text = FrameFormatTransformMixin.format_transform(source, check)
    assert AutoMemoryParser(text)[0].coords.magnitude.tolist() == [[3, 2, 1]]


def test_prepared_payload_stays_local_and_does_not_retain_the_source():
    source = AutoMemoryParser(SAMPLE)
    owner = weakref.ref(source)
    check = source.check_export("xyz", frame="all", comment="payload-marker")
    assert check.ok and "payload-marker" in source.format_transform(check)
    assert "payload-marker" not in repr(check) + repr(asdict(check)) + repr(check.to_dict())
    assert b"payload-marker" not in pickle.dumps(check)
    assert not any(key.startswith("_") for key in asdict(check))
    for cls in (ExportOutcome, ExportReport):
        assert get_type_hints(cls)
        assert tuple(signature(cls).parameters) == tuple(field.name for field in fields(cls))
    del source
    gc.collect()
    assert owner() is None


def test_replay_rejects_the_wrong_source_metadata_and_reconfiguration(tmp_path, monkeypatch):
    source = AutoMemoryParser(SAMPLE)
    other = AutoMemoryParser(SAMPLE)
    check = source.check_export("xyz", frame=0, file_path=tmp_path / "ok")
    memory = source.check_export("xyz")
    rendered = source.format_transform(memory, return_report=True)
    detached = pickle.loads(pickle.dumps(check))
    assert detached == check
    monkeypatch.setattr(codec_registry, "write", _unexpected)
    monkeypatch.setattr(codec_registry, "write_frame", _unexpected)
    for obj, result, options in [
        (source, check, {"comment": "changed"}),
        (source, check, {"frame": 1}),
        (source, check, {"frame": -1}),
        (source, check, {"embed_in_one_file": True}),
        (source, check, {"embed_in_one_file": False}),
        (source, check, {"file_path": tmp_path / "other"}),
        (source, check, {"write_to_disk": "False"}),
        (source, memory, {"write_to_disk": True}),
        (other, check, {}),
        (source[0], check, {}),
        (source, replace(check, frame_indices=(1,)), {}),
        (source, detached, {}),
        (source, rendered, {}),
        (source, ExportOutcome("xyz", None, "ready"), {}),
    ]:
        with pytest.raises((ValueError, TypeError)):
            obj.format_transform(result, **options)
        failed = obj.format_transform(result, **options, return_report=True)
        assert not failed.ok and failed.value is None
    with pytest.raises(TypeError, match="frame/file"):
        source.format_transform(ExportReport((check,)))
    with pytest.raises(ValueError, match="check_export"):
        source.format_transform(check, -1)
    with pytest.raises(TypeError, match="return_report"):
        source.format_transform(check, return_report="False")
    assert not list(tmp_path.iterdir())


def test_prepared_selection_rejects_explicit_defaults_and_keeps_legacy_signatures():
    source = AutoMemoryParser(SAMPLE)
    check = source.check_export("xyz", frame=[1, 0], embed_in_one_file=False)
    assert source.format_transform(format=check) == source.format_transform(
        "xyz", [1, 0], None, False
    )
    with pytest.raises(ValueError, match="check_export"):
        source.format_transform(check, embed_in_one_file=True)
    for model in (source, source[0]):
        assert get_type_hints(model.format_transform)["format"] == str | ExportOutcome
        assert model.format_transform(format="xyz") == model.format_transform("xyz")


@pytest.mark.parametrize(
    "target,options,error",
    [
        ("poscar", {}, MissingExportData),
        ("xyz", {"frame": 9}, IndexError),
        ("xyz", {"unknown_option": 0}, TypeError),
        ("unregistered", {}, UnsupportedFormatError),
    ],
)
def test_reusing_a_failed_check_preserves_diagnostics_without_retrying(
    monkeypatch, tmp_path, target, options, error
):
    source = AutoMemoryParser(SAMPLE)
    check = source.check_export(target, **options, file_path=tmp_path / "out")
    assert not check.ok and check.failure is not None
    monkeypatch.setattr(codec_registry, "writer_requires_graph", _unexpected)
    monkeypatch.setattr(codec_registry, "write", _unexpected)
    assert source.format_transform(check, write_to_disk=True, return_report=True) == check
    with pytest.raises(error) as info:
        source.format_transform(check, write_to_disk=True)
    assert str(info.value) == check.failure.message
    if isinstance(info.value, MissingExportData):
        assert info.value.fields == check.missing and info.value.hint == check.failure.hint
    other = AutoMemoryParser(SAMPLE)
    with pytest.raises(ValueError, match="original check_export"):
        other.format_transform(check)
    with pytest.raises(ValueError, match="original check_export"):
        source.format_transform(replace(check, format="xyz"))
    assert not list(tmp_path.iterdir())


def test_a_moved_source_cannot_be_replaced_by_a_prepared_output(tmp_path):
    class Frame(FrameFormatTransformMixin):
        atoms = [2]
        coords = [[0, 0, 0]]

    source = Frame()
    path = tmp_path / "existing.xyz"
    path.write_text("input file")
    check = source.check_export("xyz", file_path=path)
    assert check.ok
    source.file_path = str(path)
    result = source.format_transform(check, write_to_disk=True, return_report=True)
    assert result.failure.code == "output_conflict" and path.read_text() == "input file"


def test_batch_prewarming_validates_the_common_writer_options_once(tmp_path, monkeypatch):
    paths = [tmp_path / f"job{i}.xyz" for i in range(2)]
    for path in paths:
        path.write_text("2\nH2\nH 0 0 0\nH 0 0 0.74\n")
    batch = AutoParser(paths, n_jobs=1)
    monkeypatch.setattr(molopconfig, "prewarm_topologies", True)
    with (
        patch.object(
            codec_registry, "_check_writer_options", wraps=codec_registry._check_writer_options
        ) as validate,
        patch(
            "molop.io.base_models.Molecule.reconstruct_topologies_batch",
            wraps=reconstruct_topologies_batch,
        ) as prewarm,
    ):
        with patch.object(type(batch[0]), "_prewarm_topologies", _unexpected):
            check = batch.check_export("sdf", n_jobs=1, engine="rdkit")
            assert check.ok and validate.call_count == 1 and prewarm.call_count == 0
            assert len(batch.format_transform(check)) == 2 and validate.call_count == 1
            assert prewarm.call_count == 1
            assert len(batch.format_transform(check)) == 2
            assert prewarm.call_count == validate.call_count == 1
        # A later ordinary operation has its own declarations and checks.
        assert batch[0].format_transform("sdf", engine="rdkit")
        assert validate.call_count == 2


def test_prewarm_validation_never_skips_fallback_or_nested_option_checks(monkeypatch):
    job = AutoMemoryParser(SAMPLE)
    registry = codec_registry.Registry(autoload_defaults=False)
    monkeypatch.setattr(codec_registry, "default_registry", registry)
    monkeypatch.setattr(molopconfig, "prewarm_topologies", True)
    monkeypatch.setattr(type(job), "_prewarm_topologies", lambda *a, **kw: None)

    class Graph:
        writer_requirements = (WriterMode("graph", (), required_args=("label",)),)
        accepts_frame_data = True

        def write(self, value, **kwargs):
            with pytest.raises(MissingExportData, match="label"):
                registry.write("custom", value, label=None)
            with pytest.raises(TypeError, match="extra"):
                registry.write("custom", value, label="yes", extra=True)
            raise ConversionError("Use fallback")

    class Coords:
        writer_requirements = (WriterMode("coords", ()),)
        write = _unexpected

    registry.register_writer_factory(
        Graph, format_id="custom", required_level=StructureLevel.GRAPH, priority=10
    )
    registry.register_writer_factory(
        Coords, format_id="custom", required_level=StructureLevel.COORDS
    )
    check = job.check_export("custom", label="yes")
    assert check.ok and check.writer_modes == ("graph",)
    rendered = job.format_transform(check, return_report=True)
    assert not rendered.ok and "Unknown Custom options: label" in rendered.failure.message


def test_repeated_selections_with_a_lazy_frame_sequence_keep_distinct_records():

    class LazyFrames:
        def __len__(self):
            return 5

        def __getitem__(self, index):
            if index >= len(self):
                raise IndexError(index)
            return SimpleNamespace(atoms=[2], coords=[[index, 0, 0]], charge=0, multiplicity=1)

    file = File(frames=LazyFrames())
    selection = [4, 1, 4, 2, 0, 3]
    options = {"frame": selection, "structure_only": True, "embed_in_one_file": False}
    plan = file.check_export("molden", **options)
    assert plan.ok
    results = file.format_transform(plan)
    assert results == file.format_transform("molden", **options)
    assert len(set(results)) == 5 and results[0] == results[2]


@pytest.mark.parametrize("failure", [False, True])
def test_concurrent_calls_execute_one_plan_only_once(monkeypatch, failure):
    from concurrent.futures import ThreadPoolExecutor
    from threading import Barrier

    from molop.io.codec_types import WriterPlan

    barrier = Barrier(6)
    calls = []

    def render():
        calls.append("render")
        if failure:
            raise FloatingPointError("numerical error")
        return "ready"

    def prepare(*args, **kwargs):
        calls.append("prepare")
        return WriterPlan(render)

    job = AutoMemoryParser(SAMPLE)
    writer = codec_registry.default_registry.resolve_writer("xyz", domain="file")
    monkeypatch.setattr(type(writer), "prepare", prepare)
    plan = job.check_export("xyz")
    assert plan.ok and calls == ["prepare"]

    def preview(index):
        barrier.wait(timeout=20)
        return job.format_transform(plan, return_report=True)

    with ThreadPoolExecutor(max_workers=6) as pool:
        results = list(pool.map(preview, range(6)))
    assert results == [results[0]] * 6
    if failure:
        assert results[0].failure.message == "numerical error"
        with pytest.raises(FloatingPointError, match="numerical error"):
            job.format_transform(plan)
    else:
        assert results[0].ok and results[0].value == "ready"
    assert calls == ["prepare", "render"]


def test_execution_rechecks_a_path_changed_during_the_calculation(monkeypatch, tmp_path):
    from molop.io.codec_types import WriterPlan

    frame = AutoMemoryParser(SAMPLE)[0]
    output = tmp_path / "occupied.xyz"
    writer = codec_registry.default_registry.resolve_writer("xyz", domain="frame")

    def render():
        output.write_text("concurrent edit")
        return "rendered"

    monkeypatch.setattr(type(writer), "prepare", lambda *a, **kw: WriterPlan(render))
    plan = frame.check_export("xyz", file_path=output)
    assert plan.ok and not output.exists()
    written = frame.format_transform(plan, write_to_disk=True, return_report=True)
    assert written.failure.code == "output_conflict" and output.read_text() == "concurrent edit"
    assert frame.format_transform(plan) == "rendered"
