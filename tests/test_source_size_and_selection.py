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


@pytest.mark.parametrize("encoding", ["utf-16-le", "utf-16-be", "utf-32-le", "utf-32-be"])
@pytest.mark.parametrize("signature", ["", "\ufeff"])
def test_explicit_byte_order_keeps_original_spans_and_decodes_one_signature(
    tmp_path, encoding, signature
):
    text = TRAJECTORY.replace("分子", "分子\ufeff🧪")
    raw = (signature + text).encode(encoding)
    path = tmp_path / "分子.xyz"
    path.write_bytes(raw)
    options = {
        "source_encoding": encoding,
        "capture_source_evidence": True,
        "release_file_content": False,
        "source_decode_errors": "surrogateescape",
    }
    for parsed in (
        AutoFileParser(path, **options),
        AutoBytesParser(raw, **options),
        AutoTextParser(signature + text, **options),
    ):
        assert parsed.source_format == "xyz" and len(parsed) == 2
        assert parsed.file_content == text
        assert parsed.artifact_sha256 == sha256(raw).hexdigest()
        start = len(signature.encode(encoding))
        for frame in parsed:
            span = frame.source_span
            assert span.start_byte == start
            assert raw[start : span.end_byte] == frame.frame_content.encode(encoding)
            assert frame.source_block_sha256 == sha256(raw[start : span.end_byte]).hexdigest()
            start = span.end_byte
        assert start == parsed.file_size == len(raw)


@pytest.mark.parametrize("encoding", ["utf-8-sig", "utf-8", "gbk", "utf-16", "utf-32"])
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
        if capture:
            span = model[-1].source_span
            assert span is not None
            assert span.start_byte == len(XYZ.encode(encoding))
            assert span.end_byte == len(data)
            assert model[-1].source_block_sha256 == sha256(data[span.start_byte :]).hexdigest()


@pytest.fixture
def xyz_batch(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    for name in ("a.xyz", "b.xyz", "c.xyz"):
        Path(name).write_bytes(TRAJECTORY.encode())
    return AutoParser("*.xyz", n_jobs=1)


def test_sample_normalizes_numpy_seed_and_rejects_boolean_and_float(xyz_batch):
    assert (
        xyz_batch.sample(2, seed=np.int64(5)).file_paths == xyz_batch.sample(2, seed=5).file_paths
    )
    for seed in (True, 1.5):
        with pytest.raises(TypeError, match="seed"):
            xyz_batch.sample(2, seed=seed)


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
    with pytest.raises(ValueError, match="mode"):
        batch.filter_state("ts", mode="typo")
    assert batch.filter_state("ts", mode="frame") == []
    with pytest.raises(ValueError, match="target"):
        batch.filter_value("typo", 0)
    with pytest.raises(ValueError, match="comparison"):
        batch.filter_value("charge", 0, compare="=")
    with pytest.raises(ValueError, match="on_missing"):
        batch.filter_by_codec_id("xyz", on_missing="typo")


@pytest.mark.parametrize("target", ["charge", "multiplicity"])
@pytest.mark.parametrize("value", [True, np.bool_(False), "normal", np.nan, "inf", "-1e999"])
def test_invalid_numeric_filters_are_rejected_before_dispatch(target, value):
    with pytest.raises(ValueError, match="finite number"):
        FileBatchModelDisk().filter_value(target, value)


def test_format_filter_requires_an_extension_string():
    with pytest.raises(ValueError, match="extension"):
        FileBatchModelDisk().filter_value("format", 0.001)


@pytest.mark.parametrize("n_jobs", [1, 2])
def test_filters_match_last_frame_values_and_keep_batch_order(tmp_path, n_jobs):
    for name, smiles in (("a", "[NH4+]"), ("b", "C\n[Cl-]"), ("c", "[CH3]")):
        (tmp_path / f"{name}.smi").write_text(smiles + "\n", encoding="utf-8")
    batch = AutoParser(str(tmp_path / "*.smi"), n_jobs=1)[[2, 1, 0]]
    for op, value, expected in [
        ("==", "0", ["c.smi"]),
        ("!=", "0e0", ["b.smi", "a.smi"]),
        (">", "0.5", ["a.smi"]),
        ("<", np.int32(0), ["b.smi"]),
        (">=", np.float32(0.0), ["c.smi", "a.smi"]),
        ("<=", "0.0", ["c.smi", "b.smi"]),
    ]:
        assert batch.filter_value("charge", value, compare=op, n_jobs=n_jobs).file_names == expected
    assert batch.filter_value("multiplicity", "2", n_jobs=n_jobs).file_names == ["c.smi"]
    assert batch.filter_value("format", ".smi", n_jobs=n_jobs).file_names == batch.file_names


def test_all_state_filters_and_complements_use_observed_evidence():
    samples = Path(__file__).parent / "test_files"
    directory = samples / "orca" / "output_files" / "local"
    ts, water, opt = "test_ts_reopt_optts_orca.out", "H2O_hess_orca.out", "opt_orca.out"
    failed = samples / "pyscf" / "water_fail.out"
    batch = AutoParser([directory / ts, directory / water, directory / opt, failed], n_jobs=1)[::-1]
    frames = [frame for job in batch for frame in job]
    for state, matches in {
        "ts": {ts: [0, 2]},
        "no-img": {water: [0]},
        "opt": {ts: [1, 2], opt: [3, 4]},
        "thermal": {ts: [0, 2], water: [0]},
        "normal": {ts: [0, 1, 2], water: [0], opt: [0, 1, 2, 3, 4]},
        "error": {failed.name: [0]},
    }.items():
        for negate in (False, True):
            names = [name for name in batch.file_names if (name in matches) != negate]
            assert batch.filter_state(state, negate, 1).file_names == names
            expected = [
                id(f) for f in frames if (f.frame_id in matches.get(f.filename, ())) != negate
            ]
            for jobs in (1, 2):
                selected = batch.filter_state(state, negate, jobs, mode="frame")
                assert [id(f) for f in selected] == expected
    assert batch.filter_state("ts", mode="file", n_jobs=1)[0] is batch[directory / ts]
    assert len(batch[directory / ts]) == 3


def test_frame_filter_tests_each_frame_once_without_copying(xyz_batch, monkeypatch):
    checked = []

    def is_candidate(frame):
        checked.append(id(frame))
        return frame.frame_id == 1

    monkeypatch.setattr(type(xyz_batch[0][0]), "is_TS", property(is_candidate))
    matches = xyz_batch.filter_state("ts", mode="frame", n_jobs=2)
    assert sorted(checked) == sorted(id(f) for file in xyz_batch for f in file)
    assert [id(f) for f in matches] == [id(file[1]) for file in xyz_batch]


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
