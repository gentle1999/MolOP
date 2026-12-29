"""Disk conditions can change while a caller inspects a prepared export."""

from __future__ import annotations

import os
import pickle
from pathlib import Path
from types import SimpleNamespace

import pytest

from molop import AutoMemoryParser, FileBundle
from molop.io import _output_paths, codec_registry
from molop.io._output_paths import (
    OutputLayout,
    WriterDestination,
    check_prepared_paths,
    check_transform_paths,
    protect_input_paths,
    write_rendered_files,
)
from molop.io.base_models._format_transform import FrameFormatTransformMixin
from molop.io.codec_types import StructureLevel
from molop.io.codecs.writer_requirements import WriterMode


def _text(path, model=None):
    destination = WriterDestination(str(path), True, (0,), True)
    destination.resolve(OutputLayout("txt"))
    return destination.prepare(model or SimpleNamespace(), ("checked",))


def _directory(path, record):
    destination = WriterDestination(str(path), True, (0,), True)
    destination.resolve(OutputLayout("example", ("index", "data.bin", "optional.txt")))
    return destination.prepare(SimpleNamespace(), (record,))


def _symlink(link, target, *, directory=False):
    try:
        link.symlink_to(target, target_is_directory=directory)
    except OSError:
        pytest.skip("This filesystem does not support symbolic links")


def test_rendered_files_share_staging_without_clobbering_equal_link_names(tmp_path, monkeypatch):
    first, second = tmp_path / "first", tmp_path / "second"
    first.mkdir()
    second.mkdir()
    _symlink(first / "out", tmp_path / "a")
    _symlink(second / "out", tmp_path / "b")
    staged = []
    write = Path.write_bytes

    def record(path, data):
        staged.append(path.parent)
        return write(path, data)

    monkeypatch.setattr(Path, "write_bytes", record)
    write_rendered_files(
        [(first / "out", b"a"), (tmp_path / "other", b"c"), (second / "out", b"b")]
    )
    assert staged[0] == staged[1] != staged[2]
    assert all(not folder.exists() for folder in staged)
    assert (tmp_path / "a").read_bytes() == b"a"
    assert (tmp_path / "b").read_bytes() == b"b"
    assert (tmp_path / "other").read_bytes() == b"c"


def test_relative_path_sensitive_writer_sees_the_chosen_name_only_once(tmp_path, monkeypatch):
    class Source(FrameFormatTransformMixin):
        pass

    calls = []

    class Writer:
        format_id = "custom"
        priority = 0
        required_level = StructureLevel.COORDS
        output_extension = "txt"
        writer_requirements = (WriterMode("job", ()),)

        def write(self, value, *, file_path=None):
            calls.append(file_path)
            return f"Job {file_path}"

    registry = codec_registry.Registry(autoload_defaults=False)
    registry.register_writer_factory(
        Writer, format_id="custom", domain="frame", required_level=StructureLevel.COORDS
    )
    monkeypatch.setattr(codec_registry, "default_registry", registry)
    parent = tmp_path / "original"
    parent.mkdir()
    monkeypatch.chdir(parent)
    source = Source()
    check = source.check_export("custom", file_path="case.part.input")
    assert check.output_paths == ("case.part.txt",) and not list(parent.iterdir())
    monkeypatch.chdir(tmp_path)
    result = source.format_transform(check, write_to_disk=True, return_report=True)
    assert result.ok and result.output_paths == check.output_paths
    output = parent / "case.part.txt"
    assert output.read_text() == result.value == "Job case.part.txt"
    assert not (tmp_path / "case.part.txt").exists()
    output.write_text("user edit")
    conflict = source.format_transform(check, write_to_disk=True, return_report=True)
    assert conflict.failure.code == "output_conflict"
    assert output.read_text() == "user edit"
    assert source.format_transform(check) == result.value
    assert calls == ["case.part.txt"]


def test_direct_publication_only_checks_paths_without_snapshotting(tmp_path, monkeypatch):
    source = AutoMemoryParser("1\noriginal\nHe 1 2 3\n")

    def unexpected(*args):
        pytest.fail("A direct conversion should not record a reusable disk plan")

    monkeypatch.setattr(_output_paths, "_snapshot_inputs", unexpected)
    monkeypatch.setattr(_output_paths._OutputFile, "capture", unexpected)
    output = tmp_path / "file.xyz"
    value = source.format_transform("xyz", file_path=output, write_to_disk=True)
    assert output.read_text() == value
    assert check_transform_paths([], str(tmp_path), "xyz", 0, True, capture_inputs=False) == ()


def test_cyclic_destination_is_reported_as_an_output_error(tmp_path):
    target = tmp_path / "loop.xyz"
    _symlink(target, target)
    source = AutoMemoryParser("1\noriginal\nHe 1 2 3\n")
    result = source.check_export("xyz", file_path=target)
    assert result.failure.code == "output_error"
    assert target.is_symlink()


def test_destination_keeps_the_original_cwd_and_symlink_dotdot_semantics(tmp_path, monkeypatch):
    work = tmp_path / "work"
    physical = tmp_path / "physical"
    work.mkdir()
    (physical / "leaf").mkdir(parents=True)
    _symlink(work / "link", physical / "leaf", directory=True)
    monkeypatch.chdir(work)
    request = Path("link") / ".." / "name.part.input"
    plan = _text(request)
    assert plan.paths == (str(request.with_suffix(".txt")),)
    monkeypatch.chdir(tmp_path)
    plan = pickle.loads(pickle.dumps(plan))
    check_prepared_paths(iter((plan,)))
    files = plan.files(("checked",))
    assert files == [(str(physical / "name.part.txt"), "checked")]
    write_rendered_files((path, text.encode()) for path, text in files)
    assert (physical / "name.part.txt").read_text() == "checked"
    assert not (work / "name.part.txt").exists()
    assert not (tmp_path / "name.part.txt").exists()


@pytest.mark.parametrize("change", ["create", "replace", "modify", "hardlink"])
def test_new_or_changed_output_is_protected_before_any_publication(tmp_path, change):
    first, last = tmp_path / "first.txt", tmp_path / "last.txt"
    if change in ("replace", "modify"):
        last.write_bytes(b"old")
    plans = [_text(first), _text(last)]
    if change == "replace":
        other = tmp_path / "other.txt"
        other.write_bytes(b"new")
        other.replace(last)
    elif change == "hardlink":
        other = tmp_path / "other.txt"
        other.write_bytes(b"new")
        last.hardlink_to(other)
    else:
        last.write_bytes(b"later")
    current = last.read_bytes()
    with pytest.raises(FileExistsError, match="last.txt"):
        check_prepared_paths(plans)
    assert not first.exists() and last.read_bytes() == current


@pytest.mark.parametrize("link_type", ["leaf", "parent", "introduced"])
def test_retargeting_a_link_cannot_redirect_a_checked_export(tmp_path, link_type):
    first, other = tmp_path / "first", tmp_path / "other"
    first.mkdir()
    other.mkdir()
    leaf = link_type == "leaf"
    link = tmp_path / ("alias.txt" if leaf else "alias")
    if link_type != "introduced":
        _symlink(link, first / "name.txt" if leaf else first, directory=not leaf)
    plan = _text(link if leaf else link / "name.txt")
    check_prepared_paths((plan,))
    if link_type != "introduced":
        link.unlink()
    _symlink(link, other / "name.txt" if leaf else other, directory=not leaf)
    with pytest.raises(FileExistsError):
        check_prepared_paths((plan,))
    assert not list(first.iterdir()) and not list(other.iterdir())


def test_recheck_access_and_preserve_a_known_existing_destination(tmp_path, monkeypatch):
    output = tmp_path / "known.txt"
    output.write_text("previous")
    plan = _text(output)
    access = os.access
    with monkeypatch.context() as patch:
        patch.setattr(os, "access", lambda p, flags: Path(p) != output and access(p, flags))
        with pytest.raises(PermissionError):
            check_prepared_paths((plan,))
    check_prepared_paths((plan,))
    write_rendered_files((path, text.encode()) for path, text in plan.files(("checked",)))
    assert output.read_text() == "checked"
    with pytest.raises(FileExistsError):
        check_prepared_paths((plan,))


@pytest.mark.parametrize("stale", ["optional.txt", "index", "data.bin"])
def test_bundle_rechecks_reserved_and_replaced_members_even_with_overwrite(tmp_path, stale):
    job = tmp_path / "job"
    job.mkdir()
    (job / "index").write_bytes(b"old")
    bundle = FileBundle({"index": "new", "data.bin": b"\x00\xff"}, overwrite=True)
    plan = _directory(job, bundle)
    assert plan.paths == (str(job / "index"), str(job / "data.bin"))
    check_prepared_paths((plan,))
    (job / stale).write_bytes(b"changed")
    with pytest.raises(FileExistsError, match=stale):
        check_prepared_paths((plan,))
    assert (job / stale).read_bytes() == b"changed"


def test_omitted_member_is_still_reserved_across_prepared_jobs(tmp_path):
    folder = _directory(tmp_path / "job", FileBundle({"index": "new"}))
    other = _text(tmp_path / "job" / "optional.txt")
    with pytest.raises(FileExistsError, match="same file"):
        check_prepared_paths((folder, other))
    assert not (tmp_path / "job").exists()


def test_checked_bundle_uses_only_saved_content_and_input_paths(tmp_path, monkeypatch):
    library = tmp_path / "local.dat"
    library.write_bytes(b"original")
    bundle = FileBundle({"index": "text", "data.bin": b"\xfe\xff"}, input_paths=[library])
    job = tmp_path / "job"
    plan = _directory(job, bundle)
    library.unlink()
    monkeypatch.setattr(Path, "read_bytes", lambda *_: pytest.fail("Unexpected source read"))
    check_prepared_paths((plan,))
    assert plan.files((bundle,)) == [
        (str(job / "index"), "text"),
        (str(job / "data.bin"), b"\xfe\xff"),
    ]
    assert not job.exists()


@pytest.mark.parametrize("source", ["job", "frame", "companion", "bundle", "cli"])
def test_combined_check_revalidates_new_input_aliases_after_objects_change(tmp_path, source):
    protected = tmp_path / "input"
    protected.write_bytes(b"original")
    output = tmp_path / "other.txt"
    output.write_bytes(b"checked")
    original = SimpleNamespace(frames=[SimpleNamespace(), SimpleNamespace()])
    if source == "job":
        original.file_path = protected
    elif source == "frame":
        original.frames[1].file_path = protected
    elif source == "companion":
        original.frames[1].sidecar_sources = (SimpleNamespace(path=str(protected)),)
    with protect_input_paths([str(protected)] if source == "cli" else []):
        if source == "bundle":
            job = _directory(tmp_path / "job", FileBundle({"index": "x"}, input_paths=[protected]))
        else:
            job = _text(tmp_path / "job.txt", original)
    original.frames.clear()
    original.file_path = None
    plans = (job, _text(output))
    check_prepared_paths(plans)
    protected.unlink()
    protected.hardlink_to(output)
    with pytest.raises(FileExistsError, match="overwrite input"):
        check_prepared_paths(plans)
    assert protected.read_bytes() == output.read_bytes() == b"checked"


def test_batch_captures_failed_sources_and_additional_inputs_once(tmp_path, monkeypatch):
    class Source(list):
        def __init__(self, path, frames):
            super().__init__(frames)
            self.frames = frames
            self.file_path = self.filename = path

    calls = []

    def additional(frame, options):
        calls.append(frame)
        return ["support.dat"]

    monkeypatch.chdir(tmp_path)
    layout = OutputLayout("txt", additional_inputs=additional)
    selected = SimpleNamespace()
    sources = [Source("a.in", [selected]), Source("b.in", [])]
    with protect_input_paths(["excluded.in"]):
        inputs = check_transform_paths(sources, "out", (layout,), 0, True, skip_missing_frames=True)
    assert set(map(Path, inputs)) == {
        tmp_path / name for name in ("a.in", "b.in", "support.dat", "excluded.in")
    }
    assert calls == [selected]
    output = tmp_path / "out" / "a.txt"
    output.parent.mkdir()
    output.write_bytes(b"do not overwrite")
    plan = _text(output)
    monkeypatch.chdir(output.parent)
    for name in ("b.in", "support.dat", "excluded.in"):
        alias = tmp_path / name
        alias.hardlink_to(output)
        with pytest.raises(FileExistsError, match="overwrite input"):
            check_prepared_paths((plan,), extra_inputs=inputs)
        alias.unlink()
    assert calls == [selected]


def test_publishing_a_file_as_the_parent_directory_of_another_file_is_rejected(tmp_path):
    output = tmp_path / "new.txt"
    parent, child = _text(output), _text(output / "child.txt")
    with pytest.raises(FileExistsError):
        check_prepared_paths((child, parent))
    assert not output.exists()
