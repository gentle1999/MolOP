"""Directory output is a writer capability independent of any one program."""

from pathlib import Path

import pytest
from _helpers_export import File as _File
from _helpers_export import Frame as _Frame

from molop import FileBundle
from molop.io import codec_registry
from molop.io.codec_types import BundleLayout, StructureLevel, WriterPlan
from molop.io.codecs.writer_requirements import WriterMode


@pytest.fixture
def register(monkeypatch):
    registry = codec_registry.Registry(autoload_defaults=False)
    monkeypatch.setattr(codec_registry, "default_registry", registry)

    def install(members=("index.txt", "data.bin", "optional"), result=None, *, legacy=False):
        calls = []

        class Writer:
            format_id = "example"
            priority = 1
            required_level = StructureLevel.COORDS
            output_members = members
            writer_requirements = (WriterMode("folder", (), extra_args=("overwrite",)),)

            def prepare(self, value, *, frame=-1, embed_in_one_file=True, overwrite=False, **kw):
                def layout(item):
                    return BundleLayout(
                        ("index.txt", "data.bin"),
                        tuple(map(str, getattr(item, "inputs", ()))),
                        overwrite,
                    )

                records = (
                    [layout(value.frames[i]) for i in frame]
                    if hasattr(value, "frames")
                    else [layout(value)]
                )
                return WriterPlan(
                    lambda: self.write(
                        value,
                        frame=frame,
                        embed_in_one_file=embed_in_one_file,
                        overwrite=overwrite,
                        **kw,
                    ),
                    bundles=tuple(records),
                )

            def write(self, value, *, frame=-1, embed_in_one_file=True, overwrite=False, **kw):
                calls.append("write")
                if result is not None:
                    return result

                def record(item):
                    return FileBundle(
                        {"index.txt": item.name, "data.bin": b"\xff\x00bundle-private-bytes"},
                        input_paths=getattr(item, "inputs", ()),
                        overwrite=overwrite,
                    )

                if not hasattr(value, "frames"):
                    return record(value)
                records = [record(value.frames[i]) for i in frame]
                return records[0] if embed_in_one_file else records

        if legacy:
            del Writer.prepare
        for domain in ("frame", "file"):
            registry.register_writer_factory(
                Writer, format_id="example", domain=domain, required_level=StructureLevel.COORDS
            )

        return calls

    return install


def test_directory_plugin_uses_registry_preflight_and_staging(register, tmp_path):
    register()
    frame = _Frame(name="α")
    bundle = frame.format_transform("example")
    assert dict(bundle) == {"index.txt": "α", "data.bin": b"\xff\x00bundle-private-bytes"}
    assert "bundle-private-bytes" not in repr(bundle)
    path = tmp_path / "user.folder"
    check = frame.check_export("example", file_path=path)
    assert check.ok and check.value is None and not path.exists()
    assert check.writer_modes == ("folder",)
    assert check.output_paths == tuple(str(path / p) for p in bundle)
    result = frame.format_transform("example", path, True, return_report=True)
    assert result.output_paths == check.output_paths
    assert result.value == bundle
    report = result.to_dict()
    assert "value" not in report and "bundle-private-bytes" not in str(report)
    assert (path / "index.txt").read_bytes() == "α".encode()
    assert (path / "data.bin").read_bytes() == bundle["data.bin"]
    assert not (path / "optional").exists()
    conflict = frame.check_export("example", file_path=path)
    assert (
        conflict.failure.code == "output_conflict" and conflict.output_paths == check.output_paths
    )


@pytest.mark.parametrize(
    "files, error",
    [
        ({}, ValueError),
        ({"": "x"}, ValueError),
        ({"../file": "x"}, ValueError),
        ({"/file": "x"}, ValueError),
        ({"d\\f": "x"}, ValueError),
        ({"D:file": "x"}, ValueError),
        ({"..": "x"}, ValueError),
        ({"N": "x", "n": "y"}, ValueError),
        ({"bin": b""}, ValueError),
        ({"text": "  "}, ValueError),
        ({"bin": 1}, TypeError),
    ],
)
def test_invalid_file_bundle(files, error):
    with pytest.raises(error):
        FileBundle(files)


@pytest.mark.parametrize(
    "members,result",
    [
        ((), FileBundle({"name": "x"})),
        (("index",), FileBundle({"other": "x"})),
        (("index",), "ordinary"),
        ("index", FileBundle({"i": "x"})),
        (("index", "../other"), FileBundle({"index": "x"})),
        (("index", "INDEX"), FileBundle({"index": "x"})),
    ],
)
def test_reject_inconsistent_writer_layout_before_output(register, members, result, tmp_path):
    register(members, result, legacy=True)
    frame = _Frame()
    with pytest.raises((TypeError, ValueError)):
        codec_registry.write_frame("example", frame)
    path = tmp_path / "job"
    check = frame.check_export("example", file_path=path)
    if members in ((), ("index",)):
        # The old plugin only exposes its result type and members on execution.
        assert check.ok
    else:
        assert not check.ok and check.failure.code == "writer_error"
    actual = frame.format_transform(check, write_to_disk=True, return_report=True)
    direct = frame.format_transform("example", path, True, return_report=True)
    assert not actual.ok and actual.failure.code == "writer_error"
    assert actual.failure == direct.failure
    assert not list(tmp_path.iterdir())


def test_directory_protects_unselected_frames_and_all_auxiliary_inputs(register, tmp_path):
    register()
    directory = tmp_path / "job"
    source = _File(frames=[_Frame(name="A"), _Frame(name="B")])
    a, b = source.frames
    options = {"file_path": directory, "overwrite": True, "write_to_disk": True}
    b.file_path = directory / "index.txt"
    assert source.check_export("example", frame=0, **options).failure.code == "output_conflict"
    b.file_path = tmp_path / "elsewhere"
    options.update(frame="all", embed_in_one_file=False)
    b.inputs = [directory / "000" / "data.bin"]
    check = source.check_export("example", **options)
    assert check.failure.code == "output_conflict"
    assert source.format_transform("example", return_report=True, **options) == check
    assert not directory.exists()
    b.inputs = []
    report = source.format_transform("example", return_report=True, **options)
    assert report.ok
    for leaf, frame in (("000", a), ("001", b)):
        assert (directory / leaf / "index.txt").read_text() == frame.name


def test_missing_path_prefix_cannot_hide_stale_files_or_existing_links(register, tmp_path):
    register()
    folder = tmp_path / "job"
    folder.mkdir()
    alias = tmp_path / "new" / ".." / "job"
    frame = _Frame(name="new")
    for name, overwrite in (("optional", True), ("index.txt", False)):
        stale = folder / name
        stale.write_text("old")
        check = frame.check_export("example", file_path=alias, overwrite=overwrite)
        assert check.failure.code == "output_conflict"
        with pytest.raises(FileExistsError):
            frame.format_transform("example", alias, True, overwrite=overwrite)
        assert stale.read_text() == "old" and not (tmp_path / "new").exists()
        stale.unlink()
    try:
        (folder / "index.txt").symlink_to(tmp_path / "missing")
    except OSError:
        pytest.skip("Symbolic links are unavailable")
    assert not frame.check_export("example", file_path=alias, overwrite=True).ok
    child = folder / "000"
    child.symlink_to(tmp_path, target_is_directory=True)
    report = _File(frames=[frame]).check_export(
        "example", file_path=folder, embed_in_one_file=False, overwrite=True
    )
    assert not report.ok and "symbolic link" in report.failure.message
    assert all(Path(p).parent == child for p in report.output_paths)


def test_write_only_plugin_reserves_all_names_and_publishes_only_actual_members(register, tmp_path):
    calls = register(legacy=True)
    frame = _Frame(name="α")
    folder = tmp_path / "job"
    check = frame.check_export("example", file_path=folder)
    assert check.ok and not calls and not folder.exists()
    assert check.output_paths == tuple(
        str(folder / name) for name in ("index.txt", "data.bin", "optional")
    )
    preview = frame.format_transform(check)
    assert calls == ["write"] and not folder.exists()
    result = frame.format_transform(check, write_to_disk=True, return_report=True)
    assert result.ok and result.value == preview and calls == ["write"]
    assert result.output_paths == tuple(str(folder / name) for name in preview)
    assert (folder / "data.bin").read_bytes() == preview["data.bin"]
    assert not (folder / "optional").exists()


def test_write_only_plugin_rechecks_late_auxiliary_paths_before_publication(register, tmp_path):
    calls = register(legacy=True)
    folder = tmp_path / "job"
    frame = _Frame(name="input", inputs=[folder / "index.txt"])
    check = frame.check_export("example", file_path=folder)
    assert check.ok and not calls
    report = frame.format_transform(check, write_to_disk=True, return_report=True)
    assert report.failure.code == "output_conflict" and calls == ["write"]
    assert not folder.exists()
