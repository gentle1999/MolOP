import builtins
import importlib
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
