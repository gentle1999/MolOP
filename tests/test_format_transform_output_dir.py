import builtins
import errno
import importlib
import os
import pickle
import shutil
import threading
from copy import deepcopy
from pathlib import Path

import pytest

from molop.config import molopconfig
from molop.io import AutoParser
from molop.io.codec_exceptions import UnsupportedFormatError


@pytest.mark.parametrize("scope", ["frame", "file", "separate_frames"])
def test_format_transform_writes_unicode_as_utf8_under_cp1252_default(tmp_path, monkeypatch, scope):
    source_path = tmp_path / "unicode.xyz"
    source_path.write_text(
        "1\n第一帧：Å⁴/amu\nHe 0.0 0.0 0.0\n1\n第二帧：拉曼活性\nHe 0.0 0.0 1.0\n",
        encoding="utf-8",
    )
    parsed = AutoParser(str(source_path), n_jobs=1)[0]
    original_open = builtins.open

    def cp1252_open(
        file, mode="r", buffering=-1, encoding=None, errors=None, newline=None, **kwargs
    ):
        if "b" not in mode and encoding is None:
            encoding = "cp1252"
        return original_open(
            file,
            mode,
            buffering=buffering,
            encoding=encoding,
            errors=errors,
            newline=newline,
            **kwargs,
        )

    monkeypatch.setattr(builtins, "open", cp1252_open)
    output_path = tmp_path / "output.xyz"
    if scope == "frame":
        rendered = parsed[0].format_transform("xyz", file_path=output_path, write_to_disk=True)
    else:
        rendered = parsed.format_transform(
            "xyz",
            frame="all",
            file_path=output_path,
            write_to_disk=True,
            embed_in_one_file=scope == "file",
        )
    if isinstance(rendered, str):
        assert "第一帧：Å⁴/amu" in rendered
        assert output_path.read_text(encoding="utf-8") == rendered
    else:
        assert "第二帧：拉曼活性" in rendered[1]
        for index, text in enumerate(rendered):
            path = output_path.with_stem(f"output{index:03d}")
            assert path.read_text(encoding="utf-8") == text


def test_format_transform_unsupported_format_raises_error(tmp_path):
    fixture_path = Path(__file__).resolve().parent / "test_files" / "xyz" / "dsgdb9nsd_004015-7.xyz"
    batch = AutoParser(str(fixture_path))
    file_model = batch[0]

    with pytest.raises(UnsupportedFormatError):
        file_model.format_transform("nonexistent_format")


def test_batch_graph_transform_prewarms_once_before_file_workers(monkeypatch):
    monkeypatch.setattr(molopconfig, "prewarm_topologies", True)
    molecule_module = importlib.import_module("molop.io.base_models.Molecule")
    fixture_path = Path(__file__).resolve().parent / "test_files" / "xyz" / "dsgdb9nsd_004015-7.xyz"
    batch = AutoParser(str(fixture_path))
    original_iterator = molecule_module.iter_xyz_to_rdmol_batch
    calls = 0

    def counting_iterator(requests, **kwargs):
        nonlocal calls
        calls += 1
        yield from original_iterator(requests, **kwargs)

    monkeypatch.setattr(molecule_module, "iter_xyz_to_rdmol_batch", counting_iterator)

    rendered = batch.format_transform("smi", n_jobs=1)

    assert calls == 1
    assert isinstance(rendered[str(fixture_path)], str)


def test_batch_graph_transform_does_not_prewarm_by_default(monkeypatch):
    monkeypatch.setattr(molopconfig, "prewarm_topologies", False)
    fixture_path = Path(__file__).resolve().parent / "test_files" / "xyz" / "dsgdb9nsd_004015-7.xyz"
    batch = AutoParser(str(fixture_path))

    def fail_if_prewarmed(**_kwargs):
        raise AssertionError("topology prewarming should be opt-in")

    monkeypatch.setattr(batch, "_prewarm_topologies", fail_if_prewarmed)
    rendered = batch.format_transform("smi", n_jobs=1)

    assert rendered[str(fixture_path)]


def test_format_transform_file_path_writes_under_requested_dir(tmp_path, monkeypatch):
    out_dir = tmp_path / "out"
    cwd_dir = tmp_path / "cwd"
    out_dir.mkdir()
    cwd_dir.mkdir()

    monkeypatch.chdir(cwd_dir)

    fixture_path = Path(__file__).resolve().parent / "test_files" / "xyz" / "dsgdb9nsd_004015-7.xyz"
    batch = AutoParser(str(fixture_path))
    file_model = batch[0]

    file_model.format_transform(
        "xyz",
        file_path=str(out_dir / "out.xyz"),
        write_to_disk=True,
        graph_policy="prefer",
    )

    assert (out_dir / "out.xyz").exists()
    assert not (cwd_dir / "out.xyz").exists()


def test_format_transform_batch_output_dir_writes_under_requested_dir(tmp_path, monkeypatch):
    out_dir = tmp_path / "out"
    cwd_dir = tmp_path / "cwd"
    out_dir.mkdir()
    cwd_dir.mkdir()

    monkeypatch.chdir(cwd_dir)

    fixture_path = Path(__file__).resolve().parent / "test_files" / "xyz" / "dsgdb9nsd_004015-7.xyz"
    batch = AutoParser(str(fixture_path))

    batch.format_transform("xyz", output_dir=str(out_dir), write_to_disk=True, n_jobs=1)

    expected = out_dir / "dsgdb9nsd_004015-7.xyz"
    leak = cwd_dir / "dsgdb9nsd_004015-7.xyz"
    assert expected.exists()
    assert not leak.exists()


def test_pure_filename_and_batch_output_preserve_hash_before_last_suffix(tmp_path):
    fixture_path = tmp_path / "source.abc123.xyz"
    fixture_path.write_text(
        "2\ncomment\nH 0.0 0.0 0.0\nH 0.0 0.0 0.7\n",
        encoding="utf-8",
    )
    out_dir = tmp_path / "out"
    out_dir.mkdir()
    batch = AutoParser(fixture_path)

    assert batch[0].pure_filename == "source.abc123"

    batch.format_transform(
        "gjf",
        output_dir=str(out_dir),
        write_to_disk=True,
        graph_policy="prefer",
        n_jobs=1,
    )

    assert (out_dir / "source.abc123.gjf").is_file()
    assert not (out_dir / "source.gjf").exists()


def test_format_transform_explicit_multi_suffix_output_preserves_hash(tmp_path):
    fixture_path = tmp_path / "source.xyz"
    fixture_path.write_text(
        "2\ncomment\nH 0.0 0.0 0.0\nH 0.0 0.0 0.7\n",
        encoding="utf-8",
    )
    file_model = AutoParser(fixture_path)[0]

    file_model.format_transform(
        "gjf",
        file_path=tmp_path / "target.abc123.placeholder",
        write_to_disk=True,
        graph_policy="prefer",
    )

    assert (tmp_path / "target.abc123.gjf").is_file()
    assert not (tmp_path / "target.gjf").exists()


def test_format_transform_multi_output_stays_in_output_dir(tmp_path, monkeypatch):
    out_dir = tmp_path / "out"
    cwd_dir = tmp_path / "cwd"
    out_dir.mkdir()
    cwd_dir.mkdir()

    monkeypatch.chdir(cwd_dir)

    fixture_path = Path(__file__).resolve().parent / "test_files" / "g16log" / "1.log"
    batch = AutoParser(str(fixture_path))

    batch.format_transform(
        "xyz",
        output_dir=str(out_dir),
        embed_in_one_file=False,
        write_to_disk=True,
        frame="all",
        n_jobs=1,
    )

    assert len(list(out_dir.glob("*.xyz"))) >= 2
    assert len(list(cwd_dir.glob("*.xyz"))) == 0


def test_format_transform_multi_output_preserves_hash_before_last_suffix(tmp_path):
    source_fixture = Path(__file__).resolve().parent / "test_files" / "g16log" / "1.log"
    fixture_path = tmp_path / "source.abc123.log"
    fixture_path.write_bytes(source_fixture.read_bytes())
    out_dir = tmp_path / "out"
    out_dir.mkdir()
    batch = AutoParser(fixture_path)

    batch.format_transform(
        "xyz",
        output_dir=str(out_dir),
        embed_in_one_file=False,
        write_to_disk=True,
        frame=[0, 1],
        n_jobs=1,
    )

    assert (out_dir / "source.abc123000.xyz").is_file()
    assert (out_dir / "source.abc123001.xyz").is_file()
    assert not (out_dir / "source000.xyz").exists()


def test_format_transform_gjf_chk_propagation_single_file(tmp_path):
    out_dir = tmp_path / "out"
    out_dir.mkdir()
    fixture_path = Path(__file__).resolve().parent / "test_files" / "g16log" / "1.log"
    batch = AutoParser(str(fixture_path))
    file_model = batch[0]

    out_file = out_dir / "custom.gjf"
    file_model.format_transform(
        "gjf",
        file_path=str(out_file),
        write_to_disk=True,
        chk=True,
    )

    assert out_file.exists()
    content = out_file.read_text(encoding="utf-8")
    assert "%chk=custom.chk" in content


def test_format_transform_gjf_chk_propagation_multi_file(tmp_path):
    out_dir = tmp_path / "out"
    out_dir.mkdir()
    fixture_path = Path(__file__).resolve().parent / "test_files" / "g16log" / "1.log"
    batch = AutoParser(str(fixture_path))

    batch.format_transform(
        "gjf",
        output_dir=str(out_dir),
        embed_in_one_file=False,
        write_to_disk=True,
        frame=[0, 1],
        chk=True,
        n_jobs=1,
    )

    gjf0 = out_dir / "1000.gjf"
    gjf1 = out_dir / "1001.gjf"
    assert gjf0.exists()
    assert gjf1.exists()

    assert "%chk=1000.chk" in gjf0.read_text(encoding="utf-8")
    assert "%chk=1001.chk" in gjf1.read_text(encoding="utf-8")


def test_format_transform_write_to_disk_defaults_to_source_directory(tmp_path):
    fixture_path = tmp_path / "source.xyz"
    fixture_path.write_text(
        "2\ncomment\nH 0.0 0.0 0.0\nH 0.0 0.0 0.7\n",
        encoding="utf-8",
    )
    batch = AutoParser(str(fixture_path))
    file_model = batch[0]

    rendered = file_model.format_transform("gjf", write_to_disk=True, graph_policy="prefer")

    expected = tmp_path / "source.gjf"
    assert expected.exists()
    assert expected.read_text(encoding="utf-8") == rendered


def test_format_transform_file_path_is_ignored_when_not_writing(tmp_path):
    out_file = tmp_path / "ignored_name.gjf"
    fixture_path = Path(__file__).resolve().parent / "test_files" / "g16log" / "1.log"
    batch = AutoParser(str(fixture_path))
    file_model = batch[0]

    rendered = file_model.format_transform("gjf", file_path=str(out_file), chk=True)

    assert not out_file.exists()
    assert "%chk=ignored_name.chk" not in rendered


def test_frame_format_transform_write_to_disk_defaults_to_source_directory(tmp_path):
    fixture_path = tmp_path / "frame_source.xyz"
    fixture_path.write_text(
        "2\ncomment\nH 0.0 0.0 0.0\nH 0.0 0.0 0.7\n",
        encoding="utf-8",
    )
    batch = AutoParser(str(fixture_path))
    frame = batch[0][0]

    rendered = frame.format_transform("gjf", write_to_disk=True, graph_policy="prefer")

    expected = tmp_path / "frame_source.gjf"
    assert expected.exists()
    assert expected.read_text(encoding="utf-8") == rendered


def test_batch_format_transform_write_to_disk_defaults_to_source_directory(tmp_path):
    fixture_path = tmp_path / "batch_source.xyz"
    fixture_path.write_text(
        "2\ncomment\nH 0.0 0.0 0.0\nH 0.0 0.0 0.7\n",
        encoding="utf-8",
    )
    batch = AutoParser(str(fixture_path))

    result = batch.format_transform("gjf", write_to_disk=True, graph_policy="prefer", n_jobs=1)

    expected = tmp_path / "batch_source.gjf"
    assert expected.exists()
    assert result[str(fixture_path)] == expected.read_text(encoding="utf-8")


def test_batch_gjf_connectivity_uses_parent_prewarmed_topology(tmp_path):
    fixture_path = tmp_path / "batch_connectivity.xyz"
    fixture_path.write_text(
        "2\ncomment\nH 0.0 0.0 0.0\nH 0.0 0.0 0.7\n",
        encoding="utf-8",
    )
    batch = AutoParser(str(fixture_path))

    result = batch.format_transform(
        "gjf",
        add_gjf_connectivity=True,
        n_jobs=2,
    )

    assert "1 2 1.0" in result[str(fixture_path)]


@pytest.mark.parametrize("format_id", ["smi", "sdf", "cml"])
def test_batch_graph_transform_handles_disconnected_single_atom_in_workers(
    tmp_path,
    format_id,
):
    fixture_path = tmp_path / "single_atom.xyz"
    fixture_path.write_text(
        "1\ncomment\nHe 0.0 0.0 0.0\n",
        encoding="utf-8",
    )
    batch = AutoParser(str(fixture_path))

    result = batch.format_transform(format_id, n_jobs=2)

    assert result[str(fixture_path)]


def test_batch_format_transform_output_dir_is_ignored_when_not_writing(tmp_path):
    out_dir = tmp_path / "out"
    out_dir.mkdir()
    fixture_path = Path(__file__).resolve().parent / "test_files" / "xyz" / "dsgdb9nsd_004015-7.xyz"
    batch = AutoParser(str(fixture_path))

    result = batch.format_transform("xyz", output_dir=str(out_dir), n_jobs=1)

    assert result
    assert not list(out_dir.iterdir())


def _two_frame_file(path: Path):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("1\nfirst\nHe 0 0 0\n1\nlast\nNe 0 0 1\n", encoding="utf-8")
    return path


def test_export_uses_selected_order_and_matches_frame_filenames(tmp_path):
    source = _two_frame_file(tmp_path / "input.xyz")
    parsed = AutoParser(source, n_jobs=1)[0]
    blocks = parsed.format_transform("xyz", frame=[-1, 0, 1], embed_in_one_file=False)
    assert [block.splitlines()[1] for block in blocks] == [
        "comment last",
        "comment first",
        "comment last",
    ]
    assert parsed.format_transform("xyz", frame=[1, 0, 1]) == "\n".join(blocks)
    rendered = parsed.format_transform(
        "xyz", frame=[1, 0], embed_in_one_file=False, write_to_disk=True
    )
    assert rendered == blocks[:2]
    for index, expected in enumerate(reversed(rendered)):
        assert (tmp_path / f"input{index:03d}.xyz").read_text(encoding="utf-8") == expected


@pytest.mark.parametrize("selector", [-3, 2, [0, 2]])
def test_invalid_export_index_cannot_wrap_or_truncate_output(tmp_path, selector):
    parsed = AutoParser(_two_frame_file(tmp_path / "input.xyz"), n_jobs=1)[0]
    target = tmp_path / "output.xyz"
    target.write_text("keep", encoding="utf-8")
    with pytest.raises(IndexError, match="out of range"):
        parsed.format_transform("xyz", frame=selector, file_path=target, write_to_disk=True)
    assert target.read_text(encoding="utf-8") == "keep"


@pytest.mark.parametrize("scope", ["batch", "file", "frame", "alias"])
def test_export_cannot_truncate_its_own_source(tmp_path, scope):
    source = _two_frame_file(tmp_path / "input.xyz")
    data = source.read_bytes()
    batch = AutoParser(source, n_jobs=1)
    with pytest.raises(FileExistsError, match="overwrite input"):
        if scope == "alias":
            alias = tmp_path / "alias.xyz"
            alias.hardlink_to(source)
            batch[0].format_transform("xyz", file_path=alias, write_to_disk=True)
        else:
            target = {"batch": batch, "file": batch[0], "frame": batch[0][0]}[scope]
            target.format_transform("xyz", write_to_disk=True)
    assert source.read_bytes() == data


@pytest.mark.parametrize("operation", ["file", "frame", "grid", "copy_to", "move_to"])
@pytest.mark.parametrize("kind", ["direct", "hardlink", "symlink"])
def test_output_conflicts_detected_before_creating_missing_parent(tmp_path, operation, kind):
    source = _two_frame_file(tmp_path / "input.xyz")
    original = source.read_bytes()
    batch = AutoParser(source, n_jobs=1)
    directory = tmp_path
    if kind != "direct":
        directory = tmp_path / "other"
        directory.mkdir()
        target = directory / source.name
        if kind == "hardlink":
            target.hardlink_to(source)
        else:
            target.symlink_to(source)
    absent = directory / "missing"
    output_dir = absent / ".."
    output = output_dir / source.name
    with pytest.raises(FileExistsError, match=r"overwrite (?:input|batch key)"):
        if operation == "grid":
            # Supply a recognized grid extension even for an XYZ input.
            (directory / "grid.svg").symlink_to(directory / source.name)
            batch.draw_grid_image(filename=output_dir / "grid.svg", n_jobs=1)
        elif operation in {"move_to", "copy_to"}:
            getattr(batch, operation)(str(output_dir), n_jobs=1)
        else:
            item = batch[0] if operation == "file" else batch[0][0]
            item.format_transform("xyz", file_path=output, write_to_disk=True)
    assert source.read_bytes() == original and not absent.exists()


def test_move_through_a_new_parent_uses_a_reachable_batch_key(tmp_path):
    source = _two_frame_file(tmp_path / "input.xyz")
    batch = AutoParser(source, n_jobs=1)
    output = tmp_path / "missing" / ".." / "actual"
    assert isinstance(batch.move_to(str(output), n_jobs=1)[0], str)
    dest = tmp_path / "actual" / source.name
    assert dest.is_file() and batch[dest] is batch[output / source.name]
    assert list(batch.keys()) == [str(dest)]


@pytest.mark.parametrize("operation", ["copy_to", "move_to", "single", "separate"])
def test_batch_rejects_duplicate_destinations_before_writing(tmp_path, operation):
    files = [_two_frame_file(tmp_path / name / "a.xyz") for name in ("a", "b")]
    files.insert(0, _two_frame_file(tmp_path / "0.xyz"))
    dest = tmp_path / "out"
    dest.mkdir()
    batch = AutoParser(files, n_jobs=1)
    with pytest.raises(FileExistsError, match="same file"):
        if operation in {"copy_to", "move_to"}:
            getattr(batch, operation)(str(dest), n_jobs=2)
        else:
            batch.format_transform(
                "xyz",
                output_dir=str(dest),
                write_to_disk=True,
                n_jobs=2,
                embed_in_one_file=operation == "single",
            )
    assert not list(dest.iterdir())
    assert all(path.exists() for path in files)


def test_batch_move_updates_paths_and_preserves_requested_order(tmp_path):
    files = [_two_frame_file(tmp_path / f"{index}.xyz") for index in range(3)]
    batch = AutoParser(files, n_jobs=1)
    assert batch[::-1].file_paths == [str(path) for path in reversed(files)]
    assert batch[[2, 0]].file_paths == [str(files[2]), str(files[0])]
    out = tmp_path / "out"
    batch.move_to(str(out), n_jobs=2)
    for source in files:
        moved = str(out / source.name)
        assert str(source) not in batch
        assert batch[moved].file_path == moved
        assert all(frame.file_path == moved for frame in batch[moved])
        assert Path(moved).exists()


@pytest.mark.parametrize("jobs", [1, 2])
@pytest.mark.parametrize("move_target", [False, True])
@pytest.mark.parametrize("absolute", [False, True])
def test_move_links_keeps_the_selected_molecule(tmp_path, jobs, move_target, absolute):
    source = _two_frame_file(tmp_path / "source" / "actual.xyz")
    original = source.read_bytes()
    link = source.with_name("alias.xyz")
    link.symlink_to(source if absolute else source.name)
    other = _two_frame_file(tmp_path / "third.xyz")
    out = tmp_path / "result"
    out.mkdir()
    if not move_target:
        # Copying the literal link text here would silently change He to Xe.
        (out / source.name).write_text("1\nother\nXe 0 0 0\n")
    batch = AutoParser([link, other, *([source] if move_target else [])], n_jobs=1)
    view = batch[::-1]
    results = view.move_to(str(out), n_jobs=jobs)
    assert len(results) == len(batch) and all(isinstance(result, str) for result in results)
    moved = out / link.name
    target = out / source.name if move_target else source
    assert moved.is_symlink() and moved.readlink().is_absolute() == absolute
    assert moved.samefile(target) and moved.read_bytes() == original
    assert not link.is_symlink() and not other.exists() and source.exists() != move_target
    assert batch[moved] is view[moved]
    assert all(Path(frame.file_path) == moved for frame in batch[moved])
    for result, item in zip(results, view, strict=True):
        assert item.filename in result


@pytest.mark.parametrize("method", ["copy_to", "move_to"])
def test_path_only_operations_do_not_send_plugin_state_to_workers(tmp_path, monkeypatch, method):
    monkeypatch.setattr("molop.config.available_cpu_count", lambda: 8)
    paths = [_two_frame_file(tmp_path / f"{i}.xyz") for i in range(3)]
    batch = AutoParser(paths, n_jobs=1)
    batch[0]._plugin_lock = threading.Lock()
    batch[1][0]._plugin_lock = threading.Lock()
    expected = [path.read_bytes() for path in paths]
    out = tmp_path / "out"
    results = getattr(batch, method)(str(out), n_jobs=2)
    assert len(results) == len(paths) and all(isinstance(result, str) for result in results)
    assert [(out / path.name).read_bytes() for path in paths] == expected
    assert all(path.exists() == (method == "copy_to") for path in paths)


def test_move_keeps_link_chain_and_resolves_relative_paths_from_physical_directory(tmp_path):
    root = tmp_path / "physical"
    source = _two_frame_file(root / "actual.xyz")
    (root / "nested").mkdir()
    (tmp_path / "parent").symlink_to(root / "nested", target_is_directory=True)
    (tmp_path / "actual.xyz").write_text("1\nother\nXe 0 0 0\n")
    first = tmp_path / "first.xyz"
    # Win32 normalizes '..' before traversing directory links. Use a native
    # relative link to the same source and exercise '..' in the output path.
    relative = Path("physical/actual.xyz") if os.name == "nt" else Path("parent/../actual.xyz")
    first.symlink_to(relative)
    second = tmp_path / "second.xyz"
    second.symlink_to(first.name)
    out = tmp_path / "parent" / ".." / "out"
    assert first.samefile(source) and second.samefile(source)
    batch = AutoParser([first, second], n_jobs=1)
    assert len(batch) == 2
    assert all(isinstance(r, str) for r in batch.move_to(str(out), n_jobs=1))
    assert (out / first.name).samefile(source)
    assert (out / second.name).readlink() == Path(first.name)
    assert all(Path(f.file_path).samefile(source) for f in batch)
    assert batch[out / first.name] is batch[0]
    assert list(batch & (out / first.name)) == [batch[0]]
    assert list(batch - (out / first.name)) == [batch[1]]
    assert out.samefile((tmp_path if os.name == "nt" else root) / "out")
    assert not ((root if os.name == "nt" else tmp_path) / "out").exists()


@pytest.mark.parametrize("move_target", [False, True])
def test_move_links_across_an_unselected_intermediate_link(tmp_path, move_target):
    source = _two_frame_file(tmp_path / "source.xyz")
    first, middle, last = [tmp_path / f"link-{n}.xyz" for n in range(3)]
    first.symlink_to(source.name)
    middle.symlink_to(first.name)
    last.symlink_to(middle.name)
    out = tmp_path / "out"
    batch = AutoParser([first, last, *([source] if move_target else [])], n_jobs=1)
    assert all(isinstance(r, str) for r in batch.move_to(str(out), n_jobs=1))
    assert middle.is_symlink() and middle.readlink() == Path(first.name)
    assert (out / last.name).readlink() == Path(first.name)
    assert (out / last.name).samefile(out / source.name if move_target else source)


@pytest.mark.parametrize("entry", ["file", "batch", "stream", "low_level", "xyz"])
def test_parent_after_directory_symlink_reads_the_requested_structure(tmp_path, entry):
    from molop.io import AutoFileParser, iter_parse_outcomes
    from molop.io.FileBatchParserDisk import FileBatchParserDisk
    from molop.io.logic.coords.parsers.XYZFileParser import XYZFileParserDisk

    root = tmp_path / "physical"
    source = _two_frame_file(root / "source.xyz")
    (root / "nested").mkdir()
    (tmp_path / "via").symlink_to(root / "nested", target_is_directory=True)
    alias = root / "alias.xyz"
    alias.symlink_to(source.name)
    other = tmp_path / alias.name
    other.write_text("1\nother\nXe 1 2 3\n")
    path = tmp_path / "via" / ".." / alias.name
    # Ask the filesystem which file an ordinary open() would read. Windows
    # folds '..' before following 'via', whereas POSIX follows 'via' first.
    expected = other if path.samefile(other) else alias
    assert path.samefile(expected)
    if entry == "file":
        parsed = AutoFileParser(path)
    elif entry == "batch":
        batch = AutoParser([path, other, alias], n_jobs=1)
        assert len(batch) == 2
        parsed = batch[path]
        assert batch[expected] is parsed
        assert len(batch[alias]) == 2 and len(batch[other]) == 1
        batch[path] = parsed
        assert len(batch) == 2
        assert batch.pop(path) is parsed and expected not in batch
    elif entry == "stream":
        first, second = iter_parse_outcomes([path, path], n_jobs=1)
        assert first.file_path == second.file_path == str(expected)
        parsed = first.value
    elif entry == "low_level":
        parsed = FileBatchParserDisk(n_jobs=1).parse([path])[0]
    else:
        parsed = XYZFileParserDisk().parse(str(path))
    assert parsed.file_path == str(expected) and len(parsed) == (2 if expected == alias else 1)
    assert all(frame.file_path == str(expected) for frame in parsed)


def test_missing_parent_traversal_matches_native_file_access(tmp_path):
    from molop.io import AutoFileParser, iter_parse_outcomes

    existing = _two_frame_file(tmp_path / "existing.xyz")
    missing = tmp_path / "missing" / ".." / existing.name
    if missing.is_file():
        # Win32 resolves this path even though 'missing' does not exist.
        assert missing.samefile(existing)
        assert AutoFileParser(missing).file_path == str(existing)
        (outcome,) = iter_parse_outcomes(missing, n_jobs=1)
        assert outcome.succeeded and outcome.file_path == str(existing)
        return
    with pytest.raises(ValueError, match="does not exist"):
        AutoFileParser(missing)
    (outcome,) = iter_parse_outcomes(missing, n_jobs=1)
    assert outcome.status == "missing" and outcome.file_path == str(missing)


@pytest.mark.parametrize("conflict", ["link", "target", "dangling"])
def test_move_link_conflict_leaves_dependent_files_in_place(tmp_path, conflict):
    source = _two_frame_file(tmp_path / "source" / "actual.xyz")
    alias = source.with_name("alias.xyz")
    alias.symlink_to(source.name)
    other = _two_frame_file(tmp_path / "third.xyz")
    out = tmp_path / "out"
    out.mkdir()
    occupied = out / (alias.name if conflict == "link" else source.name)
    if conflict == "dangling":
        occupied.symlink_to("absent.xyz")
    else:
        occupied.write_bytes(b"preserve")
    batch = AutoParser([alias, other, source], n_jobs=1)
    results = batch.move_to(str(out), n_jobs=1)
    assert [isinstance(r, Exception) for r in results] == [True, True, False]
    assert alias.is_symlink() and alias.samefile(source) and alias.readlink() == Path(source.name)
    assert list(batch.keys()) == [str(source), str(alias), str(out / other.name)]
    assert sorted(p.name for p in out.iterdir()) == sorted([occupied.name, other.name])
    if conflict == "dangling":
        assert occupied.readlink() == Path("absent.xyz")
    else:
        assert occupied.read_bytes() == b"preserve"


def test_move_link_rolls_back_if_target_move_raises(tmp_path, monkeypatch):
    source = _two_frame_file(tmp_path / "source" / "actual.xyz")
    alias = source.with_name("alias.xyz")
    alias.symlink_to(source.name)
    batch = AutoParser([alias, source], n_jobs=1)
    out = tmp_path / "out"

    def fail_move(*args, **kwargs):
        raise PermissionError("move interrupted")

    monkeypatch.setattr(shutil, "move", fail_move)
    assert all(isinstance(r, PermissionError) for r in batch.move_to(str(out), n_jobs=1))
    assert alias.is_symlink() and alias.samefile(source)
    assert alias.readlink() == Path(source.name)
    assert not list(out.iterdir())


@pytest.mark.parametrize("failure", ["copy", "unlink", None])
@pytest.mark.parametrize("linked", [False, True])
def test_cross_device_move_only_publishes_complete_files(tmp_path, monkeypatch, failure, linked):
    source = _two_frame_file(tmp_path / "source" / "actual.xyz")
    original = source.read_bytes()
    alias = source.with_name("alias.xyz")
    if linked:
        alias.symlink_to(source.name)
    batch = AutoParser([source, alias] if linked else [source], n_jobs=1)
    out = tmp_path / "out"
    target = out / source.name
    rename = os.rename
    unlink = os.unlink

    def cross_device(src, dst, *args, **kwargs):
        if Path(src) == source:
            raise OSError(errno.EXDEV, "cross-device link")
        return rename(src, dst, *args, **kwargs)

    def partial(src, dst, *args, **kwargs):
        Path(dst).write_bytes(b"partial")
        raise OSError(errno.ENOSPC, "copy interrupted")

    def cannot_unlink(path, *args, **kwargs):
        if Path(path) == source:
            raise PermissionError("cannot remove original")
        return unlink(path, *args, **kwargs)

    monkeypatch.setattr(os, "rename", cross_device)
    if failure == "copy":
        # copy2 can use CopyFile2 directly on Windows, bypassing copyfile.
        monkeypatch.setattr(shutil, "copy2", partial)
    elif failure == "unlink":
        monkeypatch.setattr(os, "unlink", cannot_unlink)
    results = batch.move_to(str(out), n_jobs=1)
    if failure:
        assert all(isinstance(r, OSError) for r in results)
        assert source.read_bytes() == original and source in batch
        if linked:
            assert alias.is_symlink() and alias.samefile(source)
        assert not list(out.iterdir())
    else:
        assert all(isinstance(r, str) for r in results)
        assert not source.exists() and target.read_bytes() == original and target in batch
        if linked:
            assert (out / alias.name).samefile(target) and not alias.is_symlink()


def test_batch_interrupted_copy_keeps_original_and_previous_destination(tmp_path, monkeypatch):
    source = _two_frame_file(tmp_path / "source.xyz")
    original = source.read_bytes()
    batch = AutoParser([source], n_jobs=1)
    destination = tmp_path / "copies"
    destination.mkdir()
    target = destination / source.name
    target.write_bytes(b"previous")

    def partial(src, dst, **kwargs):
        Path(dst).write_bytes(b"partial")
        raise OSError("write interrupted")

    with monkeypatch.context() as context:
        context.setattr(shutil, "copyfile", partial)
        result = batch.copy_to(str(destination), n_jobs=1)
        assert isinstance(result[0], OSError)
        assert target.read_bytes() == b"previous"
        assert source.read_bytes() == original
        assert list(destination.iterdir()) == [target]
    assert isinstance(batch.copy_to(str(destination), n_jobs=1)[0], str)
    assert target.read_bytes() == source.read_bytes() == original


@pytest.mark.parametrize("method", ["move_to", "copy_to", "save_pre_post_ts"])
@pytest.mark.parametrize("invalid", [True, 1.5, 1.0])
def test_invalid_worker_count_fails_before_writing(tmp_path, method, invalid):
    source = _two_frame_file(tmp_path / "source.xyz")
    batch = AutoParser([source], n_jobs=1)
    dest = tmp_path / "target"
    with pytest.raises(TypeError, match="n_jobs"):
        getattr(batch, method)(str(dest), n_jobs=invalid)
    assert source.exists()
    assert not dest.exists()


@pytest.mark.parametrize("jobs", [1, 2])
def test_moving_a_selection_updates_all_shared_path_lookups(tmp_path, jobs):
    files = [_two_frame_file(tmp_path / f"{index}.xyz") for index in range(3)]
    batch = AutoParser(files, n_jobs=1)
    subgroup = batch[[2, 0]]
    reverse = batch[::-1]
    out = tmp_path / "out"
    out.mkdir()
    # A failed move must keep its original entry, even in the other batches.
    (out / "0.xyz").write_text("keep", encoding="utf-8")
    success, failure = subgroup.move_to(str(out), n_jobs=jobs)
    assert not isinstance(success, Exception) and isinstance(failure, Exception)
    assert (out / "0.xyz").read_text(encoding="utf-8") == "keep"
    assert files[0].exists() and not files[2].exists()
    moved = out / "2.xyz"
    for view in (batch, reverse, subgroup):
        assert files[2] not in view and moved in view
        assert view[moved] is subgroup[0]
        assert view[files[0]] is batch[0]
        assert list(view.keys()) == view.file_paths
        assert all(key == value.file_path for key, value in view.items())
    reverse.move_to(str(tmp_path / "again"), n_jobs=jobs)
    assert list(batch.keys()) == batch.file_paths
    assert list(subgroup.keys()) == subgroup.file_paths


def test_move_cannot_discard_an_entry_by_colliding_with_an_explicit_batch_key(tmp_path):
    paths = [_two_frame_file(tmp_path / f"{index}.xyz") for index in range(2)]
    batch = AutoParser(paths, n_jobs=1)
    destination = tmp_path / "out"
    alias = destination / "0.xyz"
    batch[alias] = batch.pop(paths[1])
    with pytest.raises(FileExistsError, match="key"):
        batch.move_to(str(destination), n_jobs=1)
    assert len(batch) == 2 and all(p.exists() for p in paths)
    assert batch[alias].file_path == str(paths[1])


@pytest.mark.parametrize("link", ["direct", "symlink", "hardlink"])
def test_python_grid_filename_cannot_replace_any_input_even_outside_preview(tmp_path, link):
    first = tmp_path / "first.smi"
    last = tmp_path / "last.smi"
    first.write_text("O\n")
    last.write_text("CC\n")
    batch = AutoParser([first, last], n_jobs=1)
    out = tmp_path / "grid.svg"
    if link == "direct":
        out = last
    elif link == "symlink":
        out.symlink_to(last)
    else:
        out.hardlink_to(last)
    with pytest.raises(FileExistsError, match="overwrite input"):
        batch.draw_grid_image(filename=out, maxMols=1, n_jobs=1)
    assert last.read_text() == "CC\n"


def test_grid_supports_explicit_raw_png_and_filename(tmp_path):
    source = tmp_path / "water.smi"
    source.write_text("O\n")
    out = tmp_path / "grid.png"
    batch = AutoParser(source, n_jobs=1)
    data = batch.draw_grid_image(filename=out, useSVG=False, return_image=False, n_jobs=1)
    assert data.startswith(b"\x89PNG")
    assert out.read_bytes() == data


@pytest.mark.parametrize("saved_on", ["Draw", "IPythonConsole"])
def test_standard_grid_uses_full_renderer_without_changing_notebook_hooks(
    tmp_path, monkeypatch, saved_on
):
    import sys
    from types import SimpleNamespace

    from rdkit.Chem import Draw

    source = tmp_path / "water.smi"
    source.write_text("O\n")
    batch = AutoParser(source, n_jobs=1)
    monkeypatch.setattr(molopconfig, "use_dof_effect_drawer", False)

    def notebook_preview(*args, **kwargs):
        pytest.fail("The notebook preview truncates grids and wraps raw PNG/SVG data")

    def original(mols, **kwargs):
        assert len(mols) == 1 and kwargs["returnPNG"]
        return b"png"

    console = SimpleNamespace(ShowMols=notebook_preview)
    monkeypatch.setitem(sys.modules, "rdkit.Chem.Draw.IPythonConsole", console)
    monkeypatch.setattr(Draw, "MolsToGridImage", notebook_preview)
    monkeypatch.delattr(Draw, "_MolsToGridImageSaved", raising=False)
    owner = Draw if saved_on == "Draw" else console
    monkeypatch.setattr(owner, "_MolsToGridImageSaved", original, raising=False)
    assert batch.draw_grid_image(useSVG=False, return_image=False, n_jobs=1) == b"png"
    assert Draw.MolsToGridImage is notebook_preview
    monkeypatch.setattr(Draw, "MolsToGridImage", lambda *args, **kwargs: "custom")
    assert batch.draw_grid_image(n_jobs=1) == "custom"


@pytest.mark.parametrize("dof", [True, False])
@pytest.mark.parametrize("suffix", ["svg", "png", "jpg"])
def test_grid_filename_uses_requested_encoder_for_both_drawers(tmp_path, monkeypatch, dof, suffix):
    from PIL import Image

    monkeypatch.setattr(molopconfig, "use_dof_effect_drawer", dof)
    source = tmp_path / "water.smi"
    source.write_text("O\n")
    batch = AutoParser(source, n_jobs=1)
    out = tmp_path / "new" / f"grid.{suffix}"
    result = batch.draw_grid_image(
        filename=out, molsPerRow=1, subImgSize=(110, 90), return_image=False, n_jobs=1
    )
    if suffix == "svg":
        assert out.read_text(encoding="utf-8") == result and "<svg" in result
    else:
        assert result.startswith(b"\x89PNG")
        with Image.open(out) as image:
            assert image.format == ("PNG" if suffix == "png" else "JPEG")
            assert image.size == (110, 90)
            image.verify()


@pytest.mark.parametrize("suffix", ["svg", "png"])
def test_grid_rejects_conflicting_format_without_modifying_output(tmp_path, suffix):
    source = tmp_path / "water.smi"
    source.write_text("O\n")
    batch = AutoParser(source, n_jobs=1)
    out = tmp_path / f"grid.{suffix}"
    out.write_bytes(b"original")
    with pytest.raises(ValueError, match="SVG"):
        batch.draw_grid_image(filename=out, useSVG=suffix != "svg", n_jobs=1)
    assert out.read_bytes() == b"original"


@pytest.mark.parametrize("dof", [True, False])
@pytest.mark.parametrize("prewarm", [True, False])
def test_grid_keeps_source_coordinates_atom_order_and_highlights(
    tmp_path, monkeypatch, dof, prewarm
):
    import numpy as np
    import rdkit_dof
    from rdkit.Chem import Draw

    monkeypatch.setattr(molopconfig, "use_dof_effect_drawer", dof)
    monkeypatch.setattr(molopconfig, "prewarm_topologies", prewarm)
    source = {
        "a.smi": "CO\nOCCC\n",
        "b.inp": "! HF\n* xyzfile 0 1 external.xyz\n",
        "c.smi": "NCCC\n",
        "d.smi": "FCCC\n",
    }
    for name, text in source.items():
        (tmp_path / name).write_text(text)
    batch = AutoParser([tmp_path / name for name in source], n_jobs=1)
    captured = {}

    def capture(mols, **kwargs):
        captured.update(mols=mols, **kwargs)
        return "<svg/>"

    if dof:
        monkeypatch.setattr(rdkit_dof, "MolsToGridDofImage", capture)
    else:
        monkeypatch.setattr(Draw, "MolsToGridImage", capture)
    batch.draw_grid_image(
        maxMols=3,
        n_jobs=2,
        legends=["A", "B", "C", "D"],
        highlightAtomLists=[[0], [], [1], [2]],
        highlightBondLists=[[0], [], [1]],
    )
    assert captured["legends"] == ["A", "C"]
    assert captured["highlightAtomLists"] == [[0], [1]]
    assert captured["highlightBondLists"] == [[0], [1]]
    assert [m.GetAtomWithIdx(0).GetSymbol() for m in captured["mols"]] == ["O", "N"]
    for model, graph in zip((batch[0], batch[2]), captured["mols"], strict=True):
        np.testing.assert_allclose(
            graph.GetConformer().GetPositions(), model[-1].coords.m_as("angstrom"), atol=1e-6
        )
    batch.draw_grid_image(maxMols=3, n_jobs=1)
    assert captured["legends"] == ["a.smi", "c.smi"]
    with pytest.raises(ValueError, match="highlightAtomLists"):
        batch.draw_grid_image(n_jobs=1, highlightAtomLists=[[0]])
    with pytest.raises(TypeError, match="legends"):
        batch.draw_grid_image(n_jobs=1, legends="abcd")


@pytest.mark.parametrize("copy_method", [deepcopy, lambda obj: pickle.loads(pickle.dumps(obj))])
def test_copied_batch_views_stay_in_sync_without_rekeying_originals(tmp_path, copy_method):
    source = _two_frame_file(tmp_path / "first.xyz")
    original = AutoParser(source, n_jobs=1)
    batch, view = copy_method((original, original[:]))
    out = tmp_path / "dest"
    batch.move_to(str(out), n_jobs=1)
    assert batch[out / source.name] is view[out / source.name]
    assert list(view.keys()) == batch.file_paths
    assert original[source].file_path == str(source)


def test_cross_format_output_uses_destination_separators(tmp_path):
    from molop.io.logic.gaussian.input.parsers.GJFFileParser import GJFFileParserMemory
    from molop.io.logic.orca.input.parsers.ORCAInpFileParser import ORCAInpFileParserMemory

    source = AutoParser(_two_frame_file(tmp_path / "input.xyz"), n_jobs=1)[0]
    gjf = source.format_transform("gjf", frame=[1, 0])
    assert gjf.count("--Link1--") == 1
    parsed = GJFFileParserMemory().parse(gjf)
    assert [frame.atoms for frame in parsed] == [[10], [2]]
    inp = parsed.format_transform("orcainp", frame="all", keywords="HF STO-3G")
    assert inp.count("$new_job") == 1 and "--Link1--" not in inp
    orca = ORCAInpFileParserMemory().parse(inp)
    assert [frame.atoms for frame in orca] == [[10], [2]]
    xyz = orca.format_transform("xyz", frame="all")
    assert "$new_job" not in xyz
    assert len(xyz.splitlines()) == 6


def test_legacy_gjf_render_arguments_reach_the_output(tmp_path):
    source = AutoParser(_two_frame_file(tmp_path / "input.xyz"), n_jobs=1)[0]
    result = source.format_transform("gjf", options="%mem=1GB", route="#p hf/3-21g", suffix="end")
    assert result.startswith("%mem=1GB\n#p hf/3-21g")
    assert result.rstrip().endswith("end")


@pytest.mark.parametrize("embed", [True, False])
def test_missing_later_graph_does_not_truncate_earlier_output(tmp_path, embed):
    from molop import AutoTextParser

    model = AutoTextParser("1\na\nHe 0 0 0\n1\nb\nHe 0 0 0\n", parser_detection="xyz")
    assert "He" in model[0].format_transform("smi")
    model[1].topology_reconstruction_status = "failed"
    first = tmp_path / ("out.smi" if embed else "out000.smi")
    first.write_text("original", encoding="utf-8")
    with pytest.raises(ValueError, match="missing output|empty output"):
        model.format_transform(
            "smi",
            frame="all",
            file_path=tmp_path / "out.smi",
            write_to_disk=True,
            embed_in_one_file=embed,
        )
    assert first.read_text(encoding="utf-8") == "original"
    assert list(tmp_path.iterdir()) == [first]


def test_external_coordinates_are_not_exported_as_empty_geometry():
    from molop import AutoTextParser

    source = AutoTextParser("! HF\n* xyzfile 0 1 water.xyz\n", parser_detection="orcainp")
    assert "water.xyz" in source.format_transform("orcainp")
    for target in ("xyz", "gjf"):
        with pytest.raises(ValueError, match="coordinates"):
            source.format_transform(target)
    checkpoint = AutoTextParser("%chk=test.chk\n#p geom=allcheck\n\n", parser_detection="gjf")
    assert "allcheck" in checkpoint.format_transform("gjf").lower()
    with pytest.raises(ValueError, match="coordinates"):
        checkpoint.format_transform("xyz")


def test_split_export_cannot_publish_a_partial_selection_after_write_failure(tmp_path, monkeypatch):
    original = _two_frame_file(tmp_path / "input.xyz")
    model = AutoParser(original, n_jobs=1)[0]
    out = tmp_path / "output.xyz"
    first, second = tmp_path / "output000.xyz", tmp_path / "output001.xyz"
    first.write_bytes(b"first")
    second.write_bytes(b"second")
    write = Path.write_bytes

    def fail_second(path, data):
        if path.name == second.name:
            write(path, b"partial")
            raise OSError("disk full")
        return write(path, data)

    monkeypatch.setattr(Path, "write_bytes", fail_second)
    with pytest.raises(OSError, match="disk full"):
        model.format_transform(
            "xyz", frame="all", file_path=out, embed_in_one_file=False, write_to_disk=True
        )
    assert (first.read_bytes(), second.read_bytes()) == (b"first", b"second")
    assert set(tmp_path.iterdir()) == {original, first, second}


def test_batch_update_supports_other_batches_explicit_keys_and_normal_mappings(tmp_path):
    paths = [_two_frame_file(tmp_path / f"{i}.xyz") for i in range(3)]
    batch = AutoParser(paths, n_jobs=1)
    target = batch[:1]
    more = batch[1:]
    more["custom"] = more.pop(paths[2])
    target.update(more)
    assert list(target.keys()) == [str(paths[0]), str(paths[1]), "custom"]
    assert target["custom"] is batch[2]
    target.update({"custom": batch[1]}, extra=batch[2])
    assert target["custom"] is batch[1] and target["extra"] is batch[2]
    target.update([(paths[0], batch[2])])
    assert target[paths[0]] is batch[2]
    target.update(target)
    assert list(target) == [batch[2], batch[1], batch[1], batch[2]]
    assert more["custom"] is batch[2]


def test_shallow_batch_copy_owns_keys_but_tracks_moves_of_shared_files(tmp_path):
    from copy import copy

    paths = [_two_frame_file(tmp_path / f"{i}.xyz") for i in range(2)]
    batch = AutoParser(paths, n_jobs=1)
    batch["custom"] = batch.pop(paths[1])
    copied = copy(batch)
    assert list(copied.keys()) == list(batch.keys())
    assert copied["custom"] is batch["custom"]
    del copied["custom"]
    assert "custom" in batch
    out = tmp_path / "out"
    batch[:1].move_to(str(out), n_jobs=1)
    destination = out / paths[0].name
    assert destination in copied and copied[destination] is batch[destination]
    assert paths[0] not in copied
    copied.clear()
    assert len(batch) == 2 and not copied


@pytest.mark.parametrize("jobs", [1, 2])
def test_batch_selections_keep_explicit_keys_and_repeated_file_aliases(tmp_path, jobs):
    paths = [_two_frame_file(tmp_path / f"{i}.xyz") for i in range(2)]
    batch = AutoParser(paths, n_jobs=1)
    first = batch.pop(paths[0])
    batch["first"] = first
    batch["again"] = first
    keys = [str(paths[1]), "first", "again"]
    assert list(batch[::-1].keys()) == keys[::-1]
    assert list(batch[["again", 0, 1, -1]].keys()) == ["again", str(paths[1]), "first"]
    assert list(batch[["first", "first"]].keys()) == ["first"]
    assert list((batch & paths[0]).keys()) == ["first", "again"]
    assert list((batch - paths[1]).keys()) == ["first", "again"]
    selected = [
        batch[:],
        batch.sample(10, seed=0),
        batch.filter_by_codec_id("xyz", n_jobs=jobs),
        batch.filter_custom(lambda _: True, n_jobs=jobs),
        batch.groupby(lambda _: "all", n_jobs=jobs)["all"],
    ]
    for subset in selected:
        assert len(subset) == len(batch)
        assert set(subset.keys()) == set(keys)
        assert subset["first"] is subset["again"] is first
        assert subset[paths[1]] is batch[paths[1]]
        del subset["again"]
        assert list(batch.keys()) == keys
    singles = batch[["again"]]
    out = tmp_path / "out"
    assert isinstance(singles.move_to(str(out), n_jobs=jobs)[0], str)
    assert list(singles.keys()) == ["again"]
    assert batch["first"].file_path == str(out / paths[0].name)
    assert list(batch.keys()) == keys


def test_batch_union_deduplicates_by_path_and_preserves_unambiguous_aliases(tmp_path):
    paths = [_two_frame_file(tmp_path / f"{i}.xyz") for i in range(4)]
    batch = AutoParser(paths, n_jobs=1)
    left, right = batch[:2], batch[1:]
    left["first"] = left.pop(paths[0])
    left["shared"] = left.pop(paths[1])
    right["other"] = right.pop(paths[1])
    right["shared"] = right.pop(paths[2])
    joined = left + right
    assert list(joined.keys()) == ["first", str(paths[1]), str(paths[3]), str(paths[2])]
    assert joined["first"] is left["first"]
    assert joined[paths[1]] is left["shared"] and joined[paths[2]] is right["shared"]
    assert list((left + left).keys()) == list(left.keys())
    assert list((right + left).keys()) == [str(paths[3]), "other", "shared", "first"]
    # An alias may match the real path of another input.
    left[paths[3]] = left.pop("first")
    assert list((left + batch[-1:]).keys()) == ["shared", str(paths[0]), str(paths[3])]
