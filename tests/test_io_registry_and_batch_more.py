from __future__ import annotations

import importlib
import threading
from dataclasses import dataclass
from pathlib import Path
from typing import Any, cast

import pandas as pd
import pytest

import molop.config as config_module
from molop.config import molopconfig
from molop.io.base_models._format_transform import FrameFormatTransformMixin
from molop.io.codec_exceptions import ConversionError, FormatMismatchError, UnsupportedFormatError
from molop.io.codec_registry import Registry
from molop.io.codec_types import ParseResult, ParseWarning, StructureLevel
from molop.io.codecs.catalog import load_builtin_codecs
from molop.io.FileBatchModelDisk import FileBatchModelDisk
from molop.io.FileBatchParserDisk import FileBatchParserDisk
from molop.io.parse_outcomes import BatchParseError, BatchParseResult, FileParseOutcome
from molop.unit import atom_ureg


io_module = importlib.import_module("molop.io")
codec_registry_module = importlib.import_module("molop.io.codec_registry")
filebatchparserdisk_module = importlib.import_module("molop.io.FileBatchParserDisk")
progressbar_module = importlib.import_module("molop.utils.progressbar")


def test_file_parser_keeps_full_cpu_limit_for_non_molgr_work(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(config_module, "available_cpu_count", lambda: 12)
    parser = FileBatchParserDisk(n_jobs=-1)

    assert parser.n_jobs == 12
    assert molopconfig.set_molgr_n_jobs(-1) == 8


@dataclass
class DummyReader:
    format_id: str
    extensions: frozenset[str]
    priority: int

    def read(self, path: str | Path, **_kwargs: Any) -> ParseResult[object]:
        return ParseResult(
            value={"path": str(path)},
            level=StructureLevel.COORDS,
            detected_format=self.format_id,
        )


@dataclass
class FailingReader:
    format_id: str
    error: Exception

    def read(self, path: str | Path, **_kwargs: Any) -> ParseResult[object]:
        raise self.error


@dataclass
class FakeDiskFileReader:
    format_id: str

    def read(self, path: str | Path, **_kwargs: Any) -> ParseResult[object]:
        return ParseResult(
            value=FakeDiskFile(str(path), Path(path).suffix.lstrip("."), self.format_id),
            level=StructureLevel.COORDS,
            detected_format=self.format_id,
        )


@dataclass
class ProbingReader(FakeDiskFileReader):
    probe_result: bool

    def probe_file_format(self, path: str | Path) -> bool:
        _ = path
        return self.probe_result


class FakeDiskFile:
    def __init__(
        self, file_path: str, file_format: str, detected_format_id: str | None | object
    ) -> None:
        self.file_path = file_path
        self.filename = Path(file_path).name
        self.file_format = file_format
        if detected_format_id is not _MISSING:
            self.detected_format_id = detected_format_id

    def __len__(self) -> int:
        return 1

    def __getitem__(self, idx: int) -> object:
        return object()

    def format_transform(self, *_args: Any, **_kwargs: Any) -> str:
        return ""

    def to_summary_series(self, **_kwargs: Any) -> object:
        return {}

    def release_file_content(self) -> None:
        return None


class FakeFrame:
    def __init__(self, num_imaginary: int | None = None, num_frequencies: int = 1) -> None:
        self.vibrations = (
            None
            if num_imaginary is None
            else type(
                "FakeVibrations",
                (),
                {"num_imaginary": num_imaginary, "__len__": lambda _self: num_frequencies},
            )()
        )


class FakeStateDiskFile(FakeDiskFile):
    def __init__(self, file_path: str, frames: list[FakeFrame]) -> None:
        super().__init__(file_path, "log", "g16log")
        self.frames = frames

    def __len__(self) -> int:
        return len(self.frames)

    def __iter__(self) -> object:
        return iter(self.frames)

    def __getitem__(self, idx: int) -> FakeFrame:
        return self.frames[idx]


class FakeSummaryFrame:
    def __init__(self, frame_id: int) -> None:
        self.frame_id = frame_id

    def to_summary_series(self, brief: bool = True, **_kwargs: Any) -> pd.Series:
        return pd.Series(
            {
                ("General", "FrameID"): self.frame_id,
                ("General", "Brief"): brief,
            }
        )


class FakeSummaryDiskFile(FakeDiskFile):
    def __init__(self, file_path: str, frame_count: int) -> None:
        super().__init__(file_path, "log", "g16log")
        self.frames = [FakeSummaryFrame(frame_id) for frame_id in range(frame_count)]

    def __len__(self) -> int:
        return len(self.frames)

    def __getitem__(self, idx: int) -> FakeSummaryFrame:
        return self.frames[idx]

    def to_summary_series(self, brief: bool = True, **_kwargs: Any) -> pd.Series:
        return pd.Series(
            {
                ("File", "Path"): self.file_path,
                ("File", "Brief"): brief,
            }
        )


class DummyFrameTransform(FrameFormatTransformMixin):
    def __init__(self) -> None:
        self.frame_id = 0
        self.charge = 0
        self.multiplicity = 1
        self.rdmol = object()
        self.omol = type(
            "DummyOMol", (), {"write": lambda self, fmt: "<cml />" if fmt == "cml" else None}
        )()

    def model_dump(self, **_kwargs: Any) -> dict[str, Any]:
        return {
            "atoms": [1],
            "coords": [[0.0, 0.0, 0.0]],
            "charge": self.charge,
            "multiplicity": self.multiplicity,
        }

    def _render(self, **_kwargs: Any) -> str:
        return "dummy-frame"


class DummyStructuredFile:
    def __init__(self) -> None:
        self.frames = [object()]

    def model_dump(self, **_kwargs: Any) -> dict[str, Any]:
        return {"frames": 1}


@dataclass
class DummyWriter:
    format_id: str
    required_level: StructureLevel
    priority: int = 100

    def write(self, value: object, **_kwargs: Any) -> str:
        return f"{self.required_level.value}:{type(value).__name__}"


_MISSING = object()


def test_registry_select_reader_raises_when_empty_and_autoload_disabled() -> None:
    reg = Registry(autoload_defaults=False)

    with pytest.raises(UnsupportedFormatError, match="No reader codecs registered"):
        reg.select_reader("input.xyz")


def test_registry_write_raises_when_empty_and_autoload_disabled() -> None:
    reg = Registry(autoload_defaults=False)

    with pytest.raises(UnsupportedFormatError, match="No writer codecs registered"):
        reg.write("xyz", value={})


def test_coordinate_graph_upgrade_can_call_molgr_in_fresh_worker(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    native_calls = 0

    def fail_if_called(*_args: Any, **_kwargs: Any) -> None:
        nonlocal native_calls
        native_calls += 1

    monkeypatch.setattr(progressbar_module, "is_loky_worker", lambda: True)
    monkeypatch.setattr(codec_registry_module, "xyz_to_rdmol", fail_if_called)

    with pytest.raises(ConversionError, match="Graph reconstruction failed"):
        codec_registry_module.upgrade_coords_to_graph("1\nhydrogen\nH 0.0 0.0 0.0\n")

    assert native_calls == 1


def test_registry_normalizes_format_id_and_extensions_via_public_api() -> None:
    reg = Registry(autoload_defaults=False)
    reg.register_reader_factory(
        lambda: DummyReader(format_id="xyz", extensions=frozenset({".xyz"}), priority=2),
        format_id="  XyZ  ",
        extensions={"xyz", " .XYZ ", ""},
        priority=2,
    )

    selected = reg.select_reader("sample.XYZ", hint_format="  xyz  ")
    assert len(selected) == 1
    assert selected[0].format_id == "xyz"
    assert selected[0].extensions == frozenset({".xyz"})


@pytest.mark.parametrize("domain", ["file", "frame"])
def test_registry_default_graph_policy_and_manual_override(domain):
    reg = Registry(autoload_defaults=False)
    for level, priority, policy in [
        (StructureLevel.GRAPH, 100, "prefer"),
        (StructureLevel.COORDS, 10, "coords"),
    ]:
        reg.register_writer_factory(
            lambda level=level, priority=priority: DummyWriter("dual", level, priority),
            format_id="dual",
            required_level=level,
            domain=domain,
            default_graph_policy=policy,
            priority=priority,
        )

    if domain == "frame":
        write, value = reg.write_frame, DummyFrameTransform()
    else:
        write, value = reg.write, DummyStructuredFile()
    assert write("dual", value) == f"graph:{type(value).__name__}"
    assert write("dual", value, graph_policy="coords") == f"coords:{type(value).__name__}"


def test_registry_raises_when_coords_override_has_no_coords_writer() -> None:
    reg = Registry(autoload_defaults=False)
    reg.register_writer_factory(
        lambda: DummyWriter("sdf", StructureLevel.GRAPH),
        format_id="sdf",
        required_level=StructureLevel.GRAPH,
        domain="file",
        default_graph_policy="prefer",
        priority=100,
    )
    with pytest.raises(ConversionError, match="No coords-level writers registered"):
        reg.write("sdf", DummyStructuredFile(), graph_policy="coords")


def test_registry_builtin_default_graph_policies_match_format_semantics() -> None:
    reg = Registry(autoload_defaults=False)
    load_builtin_codecs(reg)
    for fmt, expected in {"sdf": "strict", "smi": "strict", "gjf": "prefer"}.items():
        specs = reg._writers_by_format[fmt]
        assert {spec.domain: spec.default_graph_policy for spec in specs} == {
            "file": expected,
            "frame": expected,
        }, fmt


def test_filebatch_filter_by_codec_id_missing_metadata_keep_drop_and_error() -> None:
    batch = cast(
        Any,
        FileBatchModelDisk(
            cast(
                Any,
                [
                    FakeDiskFile("/tmp/a.xyz", "xyz", "xyz"),
                    FakeDiskFile("/tmp/b.log", "log", "g16log"),
                    FakeDiskFile("/tmp/c.unknown", "unknown", _MISSING),
                ],
            )
        ),
    )

    dropped = batch.filter_by_codec_id("xyz", on_missing="drop")
    assert dropped.file_paths == ["/tmp/a.xyz"]

    kept = batch.filter_by_codec_id(" xyz ", on_missing="keep")
    assert kept.file_paths == ["/tmp/a.xyz", "/tmp/c.unknown"]

    with pytest.raises(ValueError, match="Missing detected_format_id"):
        batch.filter_by_codec_id("xyz", on_missing="error")


def test_filebatch_add_and_slice_semantics_with_fake_diskfiles() -> None:
    left = cast(
        Any,
        FileBatchModelDisk(
            cast(
                Any,
                [
                    FakeDiskFile("/tmp/b.xyz", "xyz", "xyz"),
                    FakeDiskFile("/tmp/a.xyz", "xyz", "xyz"),
                ],
            )
        ),
    )
    right = cast(
        Any,
        FileBatchModelDisk(
            cast(
                Any,
                [
                    FakeDiskFile("/tmp/b.xyz", "xyz", "xyz"),
                    FakeDiskFile("/tmp/c.xyz", "xyz", "xyz"),
                ],
            )
        ),
    )

    merged = left + right
    assert merged.file_paths == ["/tmp/a.xyz", "/tmp/b.xyz", "/tmp/c.xyz"]

    sliced = merged[1:]
    assert isinstance(sliced, FileBatchModelDisk)
    assert sliced.file_paths == ["/tmp/b.xyz", "/tmp/c.xyz"]


def test_filebatch_internal_sorted_constructor_preserves_sorted_order() -> None:
    batch = cast(
        Any,
        FileBatchModelDisk._new_batch_from_sorted_diskfiles(
            cast(
                Any,
                [
                    FakeDiskFile("/tmp/a.xyz", "xyz", "xyz"),
                    FakeDiskFile("/tmp/b.xyz", "xyz", "xyz"),
                    FakeDiskFile("/tmp/c.xyz", "xyz", "xyz"),
                ],
            )
        ),
    )

    assert batch.file_paths == ["/tmp/a.xyz", "/tmp/b.xyz", "/tmp/c.xyz"]


def test_filebatch_iteration_is_reentrant_for_nested_loops() -> None:
    batch = cast(
        Any,
        FileBatchModelDisk(
            cast(
                Any,
                [
                    FakeDiskFile("/tmp/a.xyz", "xyz", "xyz"),
                    FakeDiskFile("/tmp/b.xyz", "xyz", "xyz"),
                ],
            )
        ),
    )

    pairs = [(left.file_path, right.file_path) for left in batch for right in batch]

    assert pairs == [
        ("/tmp/a.xyz", "/tmp/a.xyz"),
        ("/tmp/a.xyz", "/tmp/b.xyz"),
        ("/tmp/b.xyz", "/tmp/a.xyz"),
        ("/tmp/b.xyz", "/tmp/b.xyz"),
    ]


def test_parallel_execute_suppresses_implicit_none_results_by_default() -> None:
    batch = cast(
        Any,
        FileBatchModelDisk(
            cast(
                Any,
                [
                    FakeDiskFile("/tmp/a.xyz", "xyz", "xyz"),
                    FakeDiskFile("/tmp/b.xyz", "xyz", "xyz"),
                ],
            )
        ),
    )
    seen: list[str] = []

    def collect_path(diskfile: FakeDiskFile) -> None:
        seen.append(diskfile.file_path)

    result = batch.parallel_execute(collect_path, n_jobs=1)

    assert result is None
    assert seen == ["/tmp/a.xyz", "/tmp/b.xyz"]


def test_parallel_execute_returns_values_by_default() -> None:
    batch = cast(
        Any,
        FileBatchModelDisk(
            cast(
                Any,
                [
                    FakeDiskFile("/tmp/a.xyz", "xyz", "xyz"),
                    FakeDiskFile("/tmp/b.xyz", "xyz", "xyz"),
                ],
            )
        ),
    )

    result = batch.parallel_execute(lambda diskfile: diskfile.file_path, n_jobs=1)

    assert result == ["/tmp/a.xyz", "/tmp/b.xyz"]


def test_parallel_execute_can_preserve_explicit_none_results() -> None:
    batch = cast(
        Any,
        FileBatchModelDisk(
            cast(
                Any,
                [
                    FakeDiskFile("/tmp/a.xyz", "xyz", "xyz"),
                    FakeDiskFile("/tmp/b.xyz", "xyz", "xyz"),
                ],
            )
        ),
    )

    result = batch.parallel_execute(lambda _diskfile: None, n_jobs=1, return_results=True)

    assert result == [None, None]


def test_parallel_execute_uses_provided_snapshot(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    batch = cast(
        Any,
        FileBatchModelDisk(
            cast(
                Any,
                [
                    FakeDiskFile("/tmp/a.xyz", "xyz", "xyz"),
                    FakeDiskFile("/tmp/b.xyz", "xyz", "xyz"),
                ],
            )
        ),
    )
    snapshot = batch._snapshot_diskfiles()

    def fail_snapshot() -> list[Any]:
        raise AssertionError("parallel_execute should reuse the provided snapshot")

    monkeypatch.setattr(batch, "_snapshot_diskfiles", fail_snapshot)

    result = batch.parallel_execute(
        lambda diskfile: diskfile.file_path,
        n_jobs=1,
        _diskfiles_snapshot=snapshot,
    )

    assert result == ["/tmp/a.xyz", "/tmp/b.xyz"]


def test_filter_custom_keeps_alignment_with_generator_results(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    batch = cast(
        Any,
        FileBatchModelDisk(
            cast(
                Any,
                [
                    FakeDiskFile("/tmp/a.xyz", "xyz", "xyz"),
                    FakeDiskFile("/tmp/b.xyz", "xyz", "xyz"),
                    FakeDiskFile("/tmp/c.xyz", "xyz", "xyz"),
                ],
            )
        ),
    )

    def generator_parallel_execute(
        _func: Any, _desc: str = "", _n_jobs: int = 1, **_kwargs: Any
    ) -> Any:
        return (keep for keep in [True, False, True])

    monkeypatch.setattr(batch, "parallel_execute", generator_parallel_execute)

    filtered = batch.filter_custom(lambda _diskfile: True)

    assert filtered.file_paths == ["/tmp/a.xyz", "/tmp/c.xyz"]


def test_filter_custom_reuses_existing_snapshot(monkeypatch: pytest.MonkeyPatch) -> None:
    batch = cast(
        Any,
        FileBatchModelDisk(
            cast(
                Any,
                [
                    FakeDiskFile("/tmp/a.xyz", "xyz", "xyz"),
                    FakeDiskFile("/tmp/b.xyz", "xyz", "xyz"),
                    FakeDiskFile("/tmp/c.xyz", "xyz", "xyz"),
                ],
            )
        ),
    )
    snapshot = batch._snapshot_diskfiles()
    snapshot_calls = 0

    def counted_snapshot() -> list[Any]:
        nonlocal snapshot_calls
        snapshot_calls += 1
        return snapshot

    monkeypatch.setattr(batch, "_snapshot_diskfiles", counted_snapshot)

    filtered = batch.filter_custom(lambda diskfile: diskfile.file_path != "/tmp/b.xyz")

    assert snapshot_calls == 1
    assert filtered.file_paths == ["/tmp/a.xyz", "/tmp/c.xyz"]


def test_graph_dependent_callbacks_are_prewarmed_before_parallel_execution(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(molopconfig, "prewarm_topologies", True)
    batch = cast(
        Any,
        FileBatchModelDisk(
            cast(
                Any,
                [
                    FakeDiskFile("/tmp/a.xyz", "xyz", "xyz"),
                    FakeDiskFile("/tmp/b.xyz", "xyz", "xyz"),
                ],
            )
        ),
    )
    prewarm_calls: list[dict[str, Any]] = []

    def record_prewarm(**kwargs: Any) -> list[Any]:
        prewarm_calls.append(kwargs)
        return []

    monkeypatch.setattr(batch, "_prewarm_topologies", record_prewarm)
    monkeypatch.setattr(
        batch,
        "parallel_execute",
        lambda _func, _desc="", _n_jobs=1, **_kwargs: [True, True],
    )

    batch.filter_custom(lambda diskfile: bool(diskfile.file_path), n_jobs=2)
    batch.groupby(lambda diskfile: diskfile.file_format, n_jobs=2)

    assert len(prewarm_calls) == 2
    assert all(call["max_workers"] == 2 for call in prewarm_calls)
    assert all(len(call["_diskfiles_snapshot"]) == 2 for call in prewarm_calls)


@pytest.mark.parametrize(("count", "workers"), [(1, 1), (3, 3), (12, 8)])
def test_filter_custom_caps_user_callback_parallelism_for_molgr(
    monkeypatch: pytest.MonkeyPatch, count: int, workers: int
) -> None:
    monkeypatch.setattr(config_module, "available_cpu_count", lambda: 12)
    paths = [f"/tmp/{i:02d}.xyz" for i in range(count)]
    files = [FakeDiskFile(path, "xyz", "xyz") for path in paths]
    batch = cast(Any, FileBatchModelDisk(cast(Any, files)))
    captured: dict[str, Any] = {}

    def fake_parallel_execute(_func: Any, _desc: str, n_jobs: int, **_kwargs: Any) -> list[bool]:
        captured["n_jobs"] = n_jobs
        return [True] * count

    monkeypatch.setattr(batch, "parallel_execute", fake_parallel_execute)

    filtered = batch.filter_custom(lambda diskfile: bool(diskfile.file_path), n_jobs=-1)

    assert filtered.file_paths == paths
    assert captured["n_jobs"] == workers


@pytest.mark.parametrize("requested", [-1, 0, -4, 2])
@pytest.mark.parametrize("supplied", [True, False])
def test_batch_automatic_parallelism_tracks_file_tasks_not_native_frame_count(
    tmp_path, monkeypatch, requested, supplied
):
    monkeypatch.setattr(config_module, "available_cpu_count", lambda: 12)
    monkeypatch.setattr(molopconfig, "prewarm_topologies", True)
    path = tmp_path / ("single.smi" if supplied else "single.xyz")
    path.write_text("C\nO\nN\n" if supplied else "2\nH2\nH 0 0 0\nH 0 0 .74\n" * 3)
    batch = io_module.AutoParser(path, n_jobs=1)
    assert len(batch) == 1 and len(batch[0]) == 3
    module = importlib.import_module("molop.io.FileBatchModelDisk")
    worker_counts = []
    prewarm_limits = []
    original = module.parallel_map

    def record(func, items, *, n_jobs, **kwargs):
        worker_counts.append(n_jobs)
        return original(func, items, n_jobs=1, **kwargs)

    def prewarm(*_frames, **kwargs):
        prewarm_limits.append(kwargs["max_workers"])
        return []

    monkeypatch.setattr(module, "parallel_map", record)
    monkeypatch.setattr("molop.io.codecs._export.prepared.parallel_map", record)
    monkeypatch.setattr(batch, "_prewarm_topologies", prewarm)
    monkeypatch.setattr(
        importlib.import_module("molop.io.base_models.Molecule"),
        "reconstruct_topologies_batch",
        prewarm,
    )
    args = {"n_jobs": requested}
    # Test conversions before summaries have a chance to populate the graph caches.
    for target in ("smi", "xyz"):
        assert batch.format_transform(target, frame="all", **args)[str(path)]
    assert prewarm_limits == ([] if supplied else [8 if requested <= 0 else 2])
    batch.filter_state("normal", **args)
    batch.filter_value("charge", 0, **args)
    batch.filter_custom(lambda f: True, **args)
    batch.filter_by_codec_id("smi", **args)
    batch.groupby(lambda f: f.file_format, **args)
    batch.to_summary_df(mode="file", **args)
    assert len(batch.to_summary_df(frame="all", **args)) == 3
    batch.copy_to(tmp_path / "copy", **args)
    batch.move_to(tmp_path / "move", **args)
    assert worker_counts == ([1] if requested <= 0 else [2]) * 11
    # An export only prewarms the selected graphs still needing inference.
    assert prewarm_limits == ([8] if requested <= 0 else [2]) * (3 if supplied else 4)


def test_batch_automatic_parallelism_uses_empty_or_selected_snapshot(monkeypatch):
    monkeypatch.setattr(config_module, "available_cpu_count", lambda: 12)
    module = importlib.import_module("molop.io.FileBatchModelDisk")
    workers = []
    monkeypatch.setattr(
        module, "parallel_map", lambda _f, _items, **kwargs: workers.append(kwargs["n_jobs"])
    )
    files = [FakeDiskFile(f"/tmp/{i:02d}.xyz", "xyz", "xyz") for i in range(15)]
    batch = FileBatchModelDisk(cast(Any, files))
    for count in (0, 1, 3, 15):
        batch.parallel_execute(lambda f: None, _diskfiles_snapshot=files[:count])
    assert workers == [1, 1, 3, 12]


def test_to_summary_df_frame_all_returns_every_frame() -> None:
    batch = cast(
        Any,
        FileBatchModelDisk(
            cast(
                Any,
                [
                    FakeSummaryDiskFile("/tmp/a.log", 2),
                    FakeSummaryDiskFile("/tmp/b.log", 1),
                ],
            )
        ),
    )

    df = batch.to_summary_df(frame="all", n_jobs=1)

    assert df[("General", "FrameID", "")].tolist() == [0, 1, 0]


def test_to_summary_df_keeps_last_frame_default() -> None:
    batch = cast(
        Any,
        FileBatchModelDisk(
            cast(
                Any,
                [
                    FakeSummaryDiskFile("/tmp/a.log", 2),
                    FakeSummaryDiskFile("/tmp/b.log", 1),
                ],
            )
        ),
    )

    df = batch.to_summary_df(n_jobs=1)

    assert df[("General", "FrameID", "")].tolist() == [1, 0]


def test_to_summary_df_normalizes_negative_frame_sequence() -> None:
    batch = cast(
        Any,
        FileBatchModelDisk(
            cast(
                Any,
                [
                    FakeSummaryDiskFile("/tmp/a.log", 3),
                    FakeSummaryDiskFile("/tmp/b.log", 2),
                ],
            )
        ),
    )

    df = batch.to_summary_df(frame=[0, -1], n_jobs=1)

    assert df[("General", "FrameID", "")].tolist() == [0, 2, 0, 1]


def test_to_summary_df_brief_and_flatten_columns() -> None:
    batch = cast(
        Any,
        FileBatchModelDisk(cast(Any, [FakeSummaryDiskFile("/tmp/a.log", 1)])),
    )

    df = batch.to_summary_df(frame=0, n_jobs=1, brief=False, flatten_columns=True)

    assert df.columns.tolist() == ["General.FrameID", "General.Brief"]
    assert df["General.Brief"].tolist() == [False]


def test_to_summary_df_mode_file_passes_brief() -> None:
    batch = cast(
        Any,
        FileBatchModelDisk(cast(Any, [FakeSummaryDiskFile("/tmp/a.log", 1)])),
    )

    df = batch.to_summary_df(mode="file", n_jobs=1, brief=False, flatten_columns=True)

    assert df["File.Brief"].tolist() == [False]


def test_to_summary_df_missing_frame_error() -> None:
    batch = cast(
        Any,
        FileBatchModelDisk(cast(Any, [FakeSummaryDiskFile("/tmp/a.log", 1)])),
    )

    with pytest.raises(IndexError, match="Frame index 3 is out of range"):
        batch.to_summary_df(frame=3, n_jobs=1, on_missing_frame="error")


@pytest.mark.parametrize("prewarm", [False, True])
def test_frame_summary_does_not_serialize_skipped_files_or_unselected_frames(
    tmp_path, monkeypatch, prewarm
):
    monkeypatch.setattr(config_module, "available_cpu_count", lambda: 8)
    monkeypatch.setattr(molopconfig, "prewarm_topologies", prewarm)
    for i, lines in enumerate(("C\n", "O\nN\n", "C\nS\nF\n")):
        (tmp_path / f"input{i}.smi").write_text(lines)
    batch = io_module.AutoParser(sorted(tmp_path.glob("*.smi")), n_jobs=1)
    selection = [1, 2, 1]
    expected = batch.to_summary_df(frame=selection, n_jobs=1, flatten_columns=True)
    assert len(expected) == 5

    # A plugin can keep process-local state on a file or on an unrelated
    # frame. Neither participates in the selected summaries.
    batch[0]._plugin_lock = threading.Lock()
    batch[1][0]._plugin_lock = threading.Lock()
    batch[2][0]._plugin_lock = threading.Lock()
    actual = batch.to_summary_df(frame=selection, n_jobs=2, flatten_columns=True)
    pd.testing.assert_frame_equal(actual, expected)


@pytest.mark.parametrize(("selection", "rows"), [([], 0), (3, 0), ([1, 1], 2), (-2, 1)])
def test_summary_automatic_jobs_count_only_files_with_selected_frames(monkeypatch, selection, rows):
    monkeypatch.setattr(config_module, "available_cpu_count", lambda: 12)
    module = importlib.import_module("molop.io.FileBatchModelDisk")
    original = module.parallel_map
    observed = []

    def record(func, tasks, *, n_jobs, **kwargs):
        observed.append((n_jobs, len(tasks), kwargs["total"]))
        return original(func, tasks, n_jobs=1, **kwargs)

    monkeypatch.setattr(module, "parallel_map", record)
    files = [FakeSummaryDiskFile(f"/tmp/{i}.log", length) for i, length in enumerate((1, 1, 2))]
    batch = FileBatchModelDisk(cast(Any, files))
    assert len(batch.to_summary_df(frame=selection)) == rows
    count = int(rows > 0)
    assert observed == [(1, count, count)]


def test_groupby_uses_generator_results_without_index_skew(monkeypatch: pytest.MonkeyPatch) -> None:
    batch = cast(
        Any,
        FileBatchModelDisk(
            cast(
                Any,
                [
                    FakeDiskFile("/tmp/a.xyz", "xyz", "xyz"),
                    FakeDiskFile("/tmp/b.log", "log", "g16log"),
                    FakeDiskFile("/tmp/c.xyz", "xyz", "xyz"),
                ],
            )
        ),
    )

    def generator_parallel_execute(
        _func: Any, _desc: str = "", _n_jobs: int = 1, **_kwargs: Any
    ) -> Any:
        return (key for key in ["xyz", "log", "xyz"])

    monkeypatch.setattr(batch, "parallel_execute", generator_parallel_execute)

    grouped = batch.groupby(lambda diskfile: diskfile.file_format)

    assert grouped["xyz"].file_paths == ["/tmp/a.xyz", "/tmp/c.xyz"]
    assert grouped["log"].file_paths == ["/tmp/b.log"]


def test_single_file_parser_falls_back_only_on_format_mismatch() -> None:
    parsed = filebatchparserdisk_module.single_file_parser(
        file_path="/tmp/sample.out",
        possible_readers=(
            FailingReader("orcaout", FormatMismatchError("not ORCA")),
            FakeDiskFileReader("g16log"),
        ),
    )

    assert parsed is not None
    assert parsed.detected_format_id == "g16log"


def test_single_file_parser_does_not_fall_back_on_parse_error() -> None:
    parsed = filebatchparserdisk_module.single_file_parser(
        file_path="/tmp/sample.out",
        possible_readers=(
            FailingReader("orcaout", RuntimeError("parser bug")),
            FakeDiskFileReader("g16log"),
        ),
    )

    assert parsed is None


def test_single_file_parser_outcome_preserves_reader_warnings() -> None:
    warning = ParseWarning(code="TEST.WARNING", message="reader warning")

    class WarningReader(FakeDiskFileReader):
        def read(self, path: str | Path, **_kwargs: Any) -> ParseResult[object]:
            return ParseResult(
                value=FakeDiskFile(str(path), "xyz", self.format_id),
                level=StructureLevel.COORDS,
                warnings=(warning,),
                detected_format=self.format_id,
            )

    outcome = filebatchparserdisk_module.single_file_parser(
        file_path="/tmp/sample.xyz",
        possible_readers=(WarningReader("xyz"),),
        return_outcome=True,
    )

    assert isinstance(outcome, FileParseOutcome)
    assert outcome.status == "ok"
    assert outcome.warnings == (warning,)


def test_autoparser_report_distinguishes_success_and_missing_input(tmp_path: Path) -> None:
    valid_path = tmp_path / "valid.xyz"
    valid_path.write_text("1\nwater\nH 0.0 0.0 0.0\n", encoding="utf-8")
    missing_path = tmp_path / "missing.xyz"

    report = io_module.AutoParser(
        [valid_path, missing_path],
        n_jobs=1,
        parser_detection="xyz",
        return_report=True,
    )

    assert isinstance(report, BatchParseResult)
    assert report.batch.file_paths == [str(valid_path.resolve())]
    assert [outcome.status for outcome in report.outcomes] == ["missing", "ok"]
    assert report.failures[0].failure is not None
    assert report.failures[0].failure.kind == "missing_file"


def test_auto_detection_falls_back_from_orca_to_gaussian_for_shared_out_suffix() -> None:
    batch = FileBatchParserDisk(n_jobs=1).parse(
        [Path("tests/test_files/g16irc/irc.out")],
        parser_detection="auto",
        only_last_frame=True,
    )

    assert len(batch) == 1
    assert batch[0].detected_format_id == "g16log"
    assert batch[0].qm_software == "Gaussian"


def test_simple_coordinate_readers_defer_mismatch_to_parse_phase() -> None:
    from molop.io.logic.coords.parsers.SDFFileParser import SDFFileParserDisk
    from molop.io.logic.coords.parsers.SMIFileParser import SMIFileParserDisk
    from molop.io.logic.coords.parsers.XYZFileParser import XYZFileParserDisk

    for parser_cls in (XYZFileParserDisk, SMIFileParserDisk, SDFFileParserDisk):
        parser_cls._quick_check_file_format("/tmp/not-treated-as-a-path")


@pytest.mark.parametrize(
    "kwargs", [{"maxMols": -1}, {"molsPerRow": 0}, {"subImgSize": (200, 0)}, {"subImgSize": (100,)}]
)
def test_batch_grid_validates_dimensions_even_on_an_empty_selection(kwargs):
    with pytest.raises(ValueError, match="positive"):
        FileBatchModelDisk().draw_grid_image(**kwargs)


@pytest.mark.parametrize(
    "kwargs", [{"maxMols": True}, {"molsPerRow": 1.1}, {"subImgSize": (32, 1.5)}]
)
def test_grid_dimensions_must_be_integers(kwargs):
    with pytest.raises(TypeError, match="integer"):
        FileBatchModelDisk().draw_grid_image(**kwargs)


@pytest.mark.parametrize("n", [True, False, 1.5])
def test_sample_size_must_be_an_integer(n):
    with pytest.raises(TypeError, match="integer"):
        FileBatchModelDisk().sample(n)


def test_filter_state_no_img_requires_frequency_frames() -> None:
    batch = cast(
        Any,
        FileBatchModelDisk(
            cast(
                Any,
                [
                    FakeStateDiskFile("/tmp/no-freq.log", [FakeFrame(None)]),
                    FakeStateDiskFile("/tmp/no-img.log", [FakeFrame(None), FakeFrame(0)]),
                    FakeStateDiskFile("/tmp/empty-freq.log", [FakeFrame(0, num_frequencies=0)]),
                    FakeStateDiskFile("/tmp/mixed.log", [FakeFrame(1), FakeFrame(0)]),
                ],
            )
        ),
    )

    filtered = batch.filter_state("no-img")

    assert filtered.file_paths == ["/tmp/no-img.log"]
    assert batch.filter_state("no-img", mode="frame") == [
        batch["/tmp/mixed.log"][1],
        batch["/tmp/no-img.log"][1],
    ]


@pytest.fixture
def xyz_files(monkeypatch):
    module = filebatchparserdisk_module
    monkeypatch.setattr(module.os.path, "isfile", lambda path: True)
    monkeypatch.setattr(module.os.path, "abspath", lambda path: path)
    monkeypatch.setattr(
        module.codec_registry,
        "select_reader",
        lambda _path, hint_format=None: (DummyReader("xyz", frozenset({".xyz"}), 1),),
    )
    monkeypatch.setattr(
        module, "single_file_parser", lambda **task: FakeDiskFile(task["file_path"], "xyz", "xyz")
    )
    return module


@pytest.fixture
def parallel_xyz(monkeypatch, xyz_files):
    options = {}

    class StubParallel:
        def __init__(self, **kwargs):
            options.update(kwargs)

        def __call__(self, tasks):
            return (task() for task in tasks)

    monkeypatch.setattr(xyz_files, "delayed", lambda func: lambda **task: lambda: func(**task))
    monkeypatch.setattr(xyz_files, "Parallel", StubParallel)
    return options


def test_filebatchparser_parallel_generator_path_filters_results_safely(
    monkeypatch, xyz_files, parallel_xyz
):
    sizes = {"/tmp/b.xyz": 30, "/tmp/a.xyz": 20, "/tmp/c.xyz": 10}
    monkeypatch.setattr(xyz_files.os.path, "getsize", sizes.__getitem__)
    parse = xyz_files.single_file_parser
    monkeypatch.setattr(
        xyz_files,
        "single_file_parser",
        lambda **task: None if task["file_path"] == "/tmp/a.xyz" else parse(**task),
    )
    batch = FileBatchParserDisk(n_jobs=2).parse(list(sizes))
    assert batch.file_paths == ["/tmp/b.xyz", "/tmp/c.xyz"]


def test_fail_fast_keeps_the_failed_outcome_when_joblib_cancellation_raises(tmp_path, monkeypatch):
    path = tmp_path / "input.xyz"
    path.write_text("2\nincomplete\nO 0 0 0\n")
    failure = FileParseOutcome(file_path=str(path), status="mismatch", input_index=2)
    closed = []

    class StubParallel:
        def __init__(self, **kwargs):
            assert kwargs["return_as"] == "generator_unordered"

        def __call__(self, tasks):
            try:
                yield failure
            finally:
                closed.append(True)
                raise UserWarning("unfinished tasks have been cancelled")

    monkeypatch.setattr(config_module, "available_cpu_count", lambda: 4)
    monkeypatch.setattr(filebatchparserdisk_module, "Parallel", StubParallel)
    parser = FileBatchParserDisk(n_jobs=2)
    with pytest.raises(BatchParseError) as error:
        list(parser.iter_outcomes([path] * 6, parser_detection="xyz", fail_fast=True))
    assert error.value.outcome is failure
    assert closed == [True]


def test_filebatchparser_progress_updates_after_parse_completion(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    parser = FileBatchParserDisk(n_jobs=1)
    file_paths = ["/tmp/a.xyz", "/tmp/b.xyz"]
    events: list[str] = []
    original_new_batch_from_sorted = (
        filebatchparserdisk_module.FileBatchModelDisk._new_batch_from_sorted_diskfiles
    )

    class FakeProgress:
        total: int | None

        def __init__(self, desc: str, total: int | None = None) -> None:
            self.desc = desc
            self.total = total
            events.append(f"start:{desc}")

        def update(self, value: int) -> None:
            events.append(f"progress:{self.desc}:{value}")

        def refresh(self) -> None:
            return None

        def close(self) -> None:
            events.append(f"closed:{self.desc}")

    def fake_progress(iterable: Any = None, **kwargs: Any) -> Any:
        if iterable is not None:
            raise AssertionError("FileBatchParserDisk should track completion manually")
        return FakeProgress(desc=kwargs["desc"], total=kwargs.get("total"))

    def fake_parse(**task: Any) -> FakeDiskFile:
        events.append(f"parse:{task['file_path']}")
        return FakeDiskFile(task["file_path"], "xyz", "xyz")

    def fake_new_batch_from_sorted(cls: Any, diskfiles: Any) -> FileBatchModelDisk[Any]:
        events.append("new_batch_from_sorted:start")
        batch = original_new_batch_from_sorted(list(diskfiles))
        events.append("new_batch_from_sorted:end")
        return batch

    monkeypatch.setattr(filebatchparserdisk_module, "AdaptiveProgress", fake_progress)
    monkeypatch.setattr(
        filebatchparserdisk_module.FileBatchModelDisk,
        "_new_batch_from_sorted_diskfiles",
        classmethod(fake_new_batch_from_sorted),
    )
    monkeypatch.setattr(filebatchparserdisk_module.os.path, "isfile", lambda path: True)
    monkeypatch.setattr(filebatchparserdisk_module.os.path, "abspath", lambda path: cast(str, path))
    monkeypatch.setattr(
        filebatchparserdisk_module.codec_registry,
        "select_reader",
        lambda _path, hint_format=None: (DummyReader("xyz", frozenset({".xyz"}), 1),),
    )
    monkeypatch.setattr(filebatchparserdisk_module, "single_file_parser", fake_parse)

    batch = parser.parse(file_paths)

    assert batch.file_paths == file_paths
    assert events == [
        "start:MolOP parsing with single process",
        "parse:/tmp/a.xyz",
        "progress:MolOP parsing with single process:1",
        "parse:/tmp/b.xyz",
        "progress:MolOP parsing with single process:1",
        "closed:MolOP parsing with single process",
        "new_batch_from_sorted:start",
        "new_batch_from_sorted:end",
    ]


def test_autoparser_glob_materializes_paths_for_progress_total(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    (tmp_path / "a.log").write_text("", encoding="utf-8")
    (tmp_path / "b.log").write_text("", encoding="utf-8")
    captured: dict[str, Any] = {}

    class StubFileBatchParserDisk:
        def __init__(self, n_jobs: int) -> None:
            captured["n_jobs"] = n_jobs

        def parse(self, file_paths: Any, **_kwargs: Any) -> FileBatchModelDisk[Any]:
            captured["is_list"] = isinstance(file_paths, list)
            captured["path_count"] = len(file_paths)
            return FileBatchModelDisk()

    monkeypatch.setattr(io_module, "FileBatchParserDisk", StubFileBatchParserDisk)

    io_module.AutoParser(str(tmp_path / "*.log"), n_jobs=3)

    assert captured == {
        "n_jobs": 3,
        "is_list": True,
        "path_count": 2,
    }


def _capture_autoparser_parse_call(monkeypatch: pytest.MonkeyPatch) -> dict[str, Any]:
    captured: dict[str, Any] = {}

    class StubFileBatchParserDisk:
        def __init__(self, n_jobs: int) -> None:
            captured["n_jobs"] = n_jobs

        def parse(self, file_paths: Any, **kwargs: Any) -> FileBatchModelDisk[Any]:
            captured["file_paths"] = file_paths
            captured["parse_kwargs"] = kwargs
            return FileBatchModelDisk()

    monkeypatch.setattr(io_module, "FileBatchParserDisk", StubFileBatchParserDisk)
    return captured


def test_autoparser_expands_mixed_path_and_glob_iterable_to_sorted_unique_absolute_paths(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    explicit_string = tmp_path / "c.xyz"
    explicit_path = tmp_path / "b.log"
    glob_only = tmp_path / "a.log"
    for path in (explicit_string, explicit_path, glob_only):
        path.write_text("", encoding="utf-8")
    captured = _capture_autoparser_parse_call(monkeypatch)

    result = io_module.AutoParser(
        [str(explicit_string), explicit_path, str(tmp_path / "*.log")],
        n_jobs=2,
    )

    file_paths = captured["file_paths"]
    assert isinstance(file_paths, list)
    assert [Path(path) for path in file_paths] == sorted(
        [glob_only.resolve(), explicit_path.resolve(), explicit_string.resolve()]
    )
    assert all(Path(path).is_absolute() for path in file_paths)
    assert captured["n_jobs"] == 2
    assert isinstance(result, FileBatchModelDisk)


def test_autoparser_materializes_generator_inputs_before_parsing(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    explicit = tmp_path / "b.xyz"
    globbed = tmp_path / "a.log"
    explicit.write_text("", encoding="utf-8")
    globbed.write_text("", encoding="utf-8")
    yielded: list[str | Path] = []
    inputs = [explicit, str(tmp_path / "*.log")]

    def generate_inputs():
        for value in inputs:
            yielded.append(value)
            yield value

    captured = _capture_autoparser_parse_call(monkeypatch)

    io_module.AutoParser(generate_inputs(), n_jobs=1)

    assert yielded == inputs
    assert isinstance(captured["file_paths"], list)
    assert [Path(path) for path in captured["file_paths"]] == sorted(
        [globbed.resolve(), explicit.resolve()]
    )


def test_autoparser_deduplicates_equivalent_relative_and_absolute_paths(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    path = tmp_path / "sample.log"
    path.write_text("", encoding="utf-8")
    monkeypatch.chdir(tmp_path)
    captured = _capture_autoparser_parse_call(monkeypatch)

    io_module.AutoParser(["sample.log", path.resolve(), Path("sample.log")], n_jobs=1)

    file_paths = captured["file_paths"]
    assert isinstance(file_paths, list)
    assert [Path(value) for value in file_paths] == [path.resolve()]


def test_autoparser_empty_and_unmatched_inputs_produce_empty_path_list(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    captured = _capture_autoparser_parse_call(monkeypatch)

    for value in ([], [str(tmp_path / "*.missing")], str(tmp_path / "*.missing")):
        io_module.AutoParser(value, n_jobs=1)
        assert captured["file_paths"] == []


def test_autoparser_passes_missing_literal_paths_to_batch_parser(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    missing = tmp_path / "missing.log"
    captured = _capture_autoparser_parse_call(monkeypatch)

    for value in (missing, [missing]):
        io_module.AutoParser(value, n_jobs=1)
        assert [Path(path) for path in captured["file_paths"]] == [missing.resolve()]


def test_autoparser_invalid_iterable_member_reports_its_index(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    valid = tmp_path / "valid.log"
    valid.write_text("", encoding="utf-8")
    captured = _capture_autoparser_parse_call(monkeypatch)

    with pytest.raises(TypeError) as exc_info:
        io_module.AutoParser([valid, object()], n_jobs=1)

    assert "[1]" in str(exc_info.value)
    assert "object" in str(exc_info.value)
    assert "file_paths" not in captured


def test_filebatchparser_parallel_orders_dispatch_buffer_by_file_size(
    monkeypatch, xyz_files, parallel_xyz
):
    sizes = {
        "/tmp/tiny.xyz": 1,
        "/tmp/large.xyz": 100,
        "/tmp/small.xyz": 10,
        "/tmp/medium.xyz": 50,
        "/tmp/larger.xyz": 80,
    }
    parsed_order = []
    parse = xyz_files.single_file_parser

    def record(**task):
        parsed_order.append(task["file_path"])
        return parse(**task)

    monkeypatch.setattr(xyz_files.os.path, "getsize", sizes.__getitem__)
    monkeypatch.setattr(xyz_files, "single_file_parser", record)
    batch = FileBatchParserDisk(n_jobs=2).parse(list(sizes))
    assert parsed_order == sorted(sizes, key=sizes.__getitem__, reverse=True)
    assert batch.file_paths == parsed_order


def test_filebatchparser_tunes_parallel_jobs_when_task_count_matches_requested_jobs(parallel_xyz):
    paths = ["/tmp/a.xyz", "/tmp/b.xyz", "/tmp/c.xyz"]
    batch = FileBatchParserDisk(n_jobs=3).parse(paths)
    assert parallel_xyz["n_jobs"] == 2
    assert parallel_xyz["backend"] == "loky"
    assert batch.file_paths == paths


def test_short_final_parse_window_keeps_the_pool_size(monkeypatch, parallel_xyz):
    monkeypatch.setattr(config_module, "available_cpu_count", lambda: 4)
    parser = FileBatchParserDisk(n_jobs=4)
    paths = [f"/tmp/input-{i}.xyz" for i in range(66)]
    assert len(parser.parse(iter(paths))) == 66  # A full window followed by two files.
    assert parallel_xyz["n_jobs"] == 4
    # A separate short stream must still be capped by its own file count.
    assert len(parser.parse(iter(paths[:2]))) == 2
    assert parallel_xyz["n_jobs"] == 2


def test_filebatchparser_does_not_stat_file_sizes_during_scheduling(monkeypatch, xyz_files):
    paths = ["/tmp/good.xyz", "/tmp/no-size-scan.xyz"]
    monkeypatch.setattr(
        xyz_files.os.path,
        "getsize",
        lambda _path: pytest.fail("FileBatchParserDisk should not stat file sizes"),
    )
    assert FileBatchParserDisk(n_jobs=1).parse(paths).file_paths == paths


def test_filebatchparser_auto_detection_filters_candidates_with_reader_probe(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    parser = FileBatchParserDisk(n_jobs=1)

    monkeypatch.setattr(filebatchparserdisk_module.os.path, "isfile", lambda path: True)
    monkeypatch.setattr(filebatchparserdisk_module.os.path, "abspath", lambda path: cast(str, path))
    monkeypatch.setattr(
        filebatchparserdisk_module.codec_registry,
        "select_reader",
        lambda _path, hint_format=None: (
            ProbingReader("orcaout", False),
            ProbingReader("g16log", True),
        ),
    )

    def fake_parse(**task: Any) -> FakeDiskFile:
        reader_ids = [reader.format_id for reader in task["possible_readers"]]
        assert reader_ids == ["g16log"]
        return FakeDiskFile(task["file_path"], "log", "g16log")

    monkeypatch.setattr(filebatchparserdisk_module, "single_file_parser", fake_parse)

    batch = parser.parse(["/tmp/shared.log"], parser_detection="auto")

    assert batch.file_paths == ["/tmp/shared.log"]
    assert batch[0].detected_format_id == "g16log"


def test_base_file_parser_disk_probe_uses_parser_quick_check() -> None:
    from molop.io.logic.gaussian.log.parsers.G16LogFileParser import G16LogFileParserDisk

    assert G16LogFileParserDisk.probe_file_format(
        "tests/test_files/g16log/000000000000_000016928457_00_conf_01_ts.107c60f3cfcb.log"
    )
    assert not G16LogFileParserDisk.probe_file_format(
        "tests/test_files/xyz/dsgdb9nsd_125600-5/0.xyz"
    )


def test_base_file_parser_finalizes_file_charge_and_multiplicity_from_first_frame() -> None:
    from molop.io.logic.coords.parsers.XYZFileParser import XYZFileParserMemory

    parsed = XYZFileParserMemory().parse(
        "\n".join(
            [
                "1",
                "charge 1 multiplicity 2",
                "H 0.0 0.0 0.0",
            ]
        )
    )

    assert parsed.charge == 1
    assert parsed.multiplicity == 2


def _finalize_gaussian_metadata(*frames, **metadata):
    from molop.io.logic.gaussian.log.frame_models.G16LogFileFrame import G16LogFileFrameMemory
    from molop.io.logic.gaussian.log.parsers.G16LogFileParser import G16LogFileParserMemory

    parser = G16LogFileParserMemory()
    parsed = parser._chem_file.model_validate({"qm_software": "Gaussian", **metadata})
    base = {
        "atoms": [1],
        "coords": [[0.0, 0.0, 0.0]] * atom_ureg.angstrom,
        "charge": 0,
        "multiplicity": 1,
    }
    for frame in frames:
        parsed.append(G16LogFileFrameMemory.model_validate(base | frame))

    parser._update_file_metadata_from_frames(parsed, metadata)
    return parsed


def test_g16_file_parser_finalizes_temperature_from_later_frame() -> None:
    parsed = _finalize_gaussian_metadata({}, {"temperature": 350 * atom_ureg.K})
    assert parsed.temperature.m_as("K") == 350


def test_g16_file_parser_preserves_segment_status_over_frame_status() -> None:
    from molop.io.base_models.DataClasses import Status

    parsed = _finalize_gaussian_metadata(
        {"status": Status(normal_terminated=True)},
        {"status": Status(normal_terminated=False)},
        status=Status(normal_terminated=True),
    )
    assert parsed.status.normal_terminated is True


@pytest.mark.parametrize(
    "target,options",
    [("xyz", {"graph_policy": "coords"}), ("xyz", {}), ("cml", {"engine": "openbabel"})],
    ids=["explicit-policy", "default-policy", "cml-engine"],
)
def test_frame_format_transform_routes_single_frame_through_codec_registry(
    monkeypatch, target, options
):
    frame = DummyFrameTransform()

    def fake_write(format_id, value, **kwargs):
        assert format_id == target and value is frame
        assert kwargs["graph_policy"] == options.get("graph_policy")
        assert options.items() <= kwargs.items()
        return "rendered-block"

    monkeypatch.setattr(codec_registry_module, "write_frame", fake_write)
    assert frame.format_transform(target, **options) == "rendered-block"


def test_frame_format_transform_writes_requested_output_file(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    frame = DummyFrameTransform()
    monkeypatch.setattr(
        "molop.io.base_models._format_transform.codec_registry.write_frame",
        lambda *_args, **_kwargs: "xyz-block",
    )

    target = tmp_path / "frame.anything"
    rendered = frame.format_transform("xyz", file_path=target, write_to_disk=True)

    assert rendered == "xyz-block"
    assert (tmp_path / "frame.xyz").read_text(encoding="utf-8") == "xyz-block"
