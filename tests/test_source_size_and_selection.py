from __future__ import annotations

import pickle
from copy import deepcopy
from hashlib import sha256
from pathlib import Path

import numpy as np
import pytest

from molop import AutoBytesParser, AutoFileParser, AutoParser, AutoTextParser
from molop.io.FileBatchModelDisk import FileBatchModelDisk


XYZ = "2\r\n分子\r\nH 0 0 0\r\nH 0 0 0.74\r\n"
TRAJECTORY = XYZ + XYZ.replace("0.74", "0.76")


@pytest.mark.parametrize("encoding", ["utf-8-sig", "utf-8", "gbk"])
@pytest.mark.parametrize("capture", [False, True])
def test_source_size_survives_release_and_copy(tmp_path, encoding, capture):
    data = TRAJECTORY.encode(encoding)
    source = tmp_path / "test.xyz"
    source.write_bytes(data)
    options = {"source_encoding": encoding, "capture_source_evidence": capture}
    parsed = AutoFileParser(source, only_last_frame=True, **options)
    source.write_bytes(b"changed")
    for model in (
        parsed,
        pickle.loads(pickle.dumps(parsed)),
        deepcopy(parsed),
        AutoBytesParser(data, parser_detection="xyz", release_file_content=False, **options),
        AutoTextParser(TRAJECTORY, parser_detection="xyz", **options),
    ):
        assert model.file_size == len(data)
        model.release_file_content()
        assert model.file_size == len(data)
        assert model.artifact_size_bytes == (len(data) if capture else None)
        assert model.to_summary_dict()[("General", "FileSize", "")] == f"{len(data):.2f} B"


@pytest.fixture
def xyz_batch(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    for name in ("a.xyz", "b.xyz", "c.xyz"):
        Path(name).write_bytes(TRAJECTORY.encode())
    return AutoParser("*.xyz", n_jobs=1)


def test_batch_operations_preserve_user_order_and_accept_paths(xyz_batch):
    a, b, c = map(Path, xyz_batch.file_paths)
    ordered = xyz_batch[::-1]
    assert Path("b.xyz") in ordered and c in ordered
    assert 0 not in ordered and ordered[0] in ordered
    assert ordered[Path("b.xyz")] is ordered.require(b, type(ordered[0]))
    assert (ordered - Path("b.xyz")).file_paths == [str(c), str(a)]
    assert (ordered - (p for p in (b,))).file_paths == [str(c), str(a)]
    assert (ordered & [a, Path("c.xyz")]).file_paths == [str(c), str(a)]
    assert (ordered & c).file_paths == [str(c)]
    assert (ordered & xyz_batch).file_paths == ordered.file_paths
    assert (ordered - xyz_batch[1:2]).file_paths == [str(c), str(a)]
    assert (ordered[0:2] + xyz_batch).file_paths == ordered.file_paths
    assert (
        ordered.groupby(lambda f: f.file_format, n_jobs=1)[".xyz"].file_paths == ordered.file_paths
    )
    assert ordered[[a, np.int64(0), "b.xyz"]].file_names == ["a.xyz", "c.xyz", "b.xyz"]
    with pytest.raises(TypeError):
        _ = ordered - [object()]


def test_batch_mutators_and_reversed_follow_file_iteration(xyz_batch):
    original = list(xyz_batch)
    assert list(reversed(xyz_batch)) == original[::-1]
    key, popped = xyz_batch.popitem()
    assert key == popped.file_path == original[-1].file_path
    xyz_batch[Path(key)] = popped
    assert xyz_batch.pop(Path(key)) is popped
    del xyz_batch[Path("a.xyz")]
    assert list(xyz_batch) == [original[1]]
    xyz_batch.clear()
    assert len(xyz_batch) == 0
    with pytest.raises(KeyError):
        xyz_batch.popitem()


def test_disk_frames_compare_by_source_position_independently_of_selection(xyz_batch):
    file = xyz_batch[0]
    last = AutoFileParser(file.file_path, only_last_frame=True)[0]
    captured = AutoFileParser(file.file_path, capture_source_evidence=True)[-1]
    assert file[0] != file != Path(file.file_path)
    assert file[0] != file[-1] == last == captured
    assert file.index(last) == 1
    assert file[0] < last and last > file[0]
    assert file[-1] not in xyz_batch
    assert file[0] != xyz_batch[1][0]
    assert last.frame_id == 0 and last.file_frame_index is None
    assert last == pickle.loads(pickle.dumps(last))


@pytest.mark.parametrize("bad", [True, np.bool_(False), [True, False], b"\x00", [1.2], ["1"]])
def test_invalid_frame_selectors_rejected_before_work_or_writes(xyz_batch, bad, tmp_path):
    file = xyz_batch[0]
    with pytest.raises(TypeError):
        _ = file[bad]
    with pytest.raises(TypeError):
        file.to_summary_df(frame=bad)
    with pytest.raises(TypeError):
        xyz_batch.to_summary_df(mode="frame", frame=bad)
    with pytest.raises(TypeError):
        xyz_batch.format_transform("gjf", frame=bad, output_dir=str(tmp_path), write_to_disk=True)
    assert not list(tmp_path.glob("*.gjf"))


def test_numpy_indices_keep_negative_index_and_order(xyz_batch):
    file = xyz_batch[np.int64(0)]
    assert file[np.int64(-1)] is file[-1]
    assert file[np.array([-1, 0])] == file[::-1]
    assert file.format_transform("xyz", frame=np.array([-1, 0])) == file.format_transform(
        "xyz", frame=[1, 0]
    )
    assert xyz_batch[np.array([2, 0])].file_names == ["c.xyz", "a.xyz"]
    for bad in (True, [False], b"\x00", np.array([True, False])):
        with pytest.raises(TypeError):
            _ = xyz_batch[bad]


def test_invalid_filters_fail_even_for_empty_batches():
    batch = FileBatchModelDisk()
    with pytest.raises(ValueError, match="state"):
        batch.filter_state("typo")
    with pytest.raises(ValueError, match="target"):
        batch.filter_value("typo", 0)
    with pytest.raises(ValueError, match="comparison"):
        batch.filter_value("charge", 0, compare="=")
    with pytest.raises(ValueError, match="on_missing"):
        batch.filter_by_codec_id("xyz", on_missing="typo")


@pytest.mark.parametrize(
    "fmt,source",
    [
        ("xyz", TRAJECTORY),
        ("smi", "C methane\nO water\n"),
        ("orcainp", "! HF def2-SVP\n* xyz 0 1\nHe 0 0 0\n*\n"),
        ("gjf", "%nproc=32\n#p hf/3-21g\n\nsample\n\n0 1\nO 0 0 0\n\n"),
    ],
)
def test_default_utf8_bom_preserves_first_record_and_source_evidence(tmp_path, fmt, source):
    raw = source.encode("utf-8-sig")
    path = tmp_path / f"sample.{fmt if fmt != 'orcainp' else 'inp'}"
    path.write_bytes(raw)
    options = {"capture_source_evidence": True, "release_file_content": False}
    reference = AutoTextParser(source, parser_detection=fmt, **options)
    for model in (
        AutoFileParser(path, **options),
        AutoBytesParser(raw, **options),
        AutoTextParser(raw.decode(), **options),
    ):
        assert model.source_format == fmt
        assert len(model) == len(reference)
        assert model[0].atoms == reference[0].atoms
        assert model.file_content == source
        assert model.source_encoding == "utf-8-sig"
        assert model.file_size == len(raw)
        assert model.artifact_sha256 == sha256(raw).hexdigest()
        assert model[0].source_span.start_byte == reference[0].source_span.start_byte + 3
        assert model[0].source_block_sha256 == reference[0].source_block_sha256
        if fmt == "gjf":
            assert model.request_num_cpu == 32
