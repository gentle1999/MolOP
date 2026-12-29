"""Only complete, verified disk exports count toward pipeline throughput."""

from pathlib import Path
from runpy import run_path
from types import SimpleNamespace

import psutil
import pytest

from molop import molopconfig


ROOT = Path(__file__).resolve().parents[1]
script = run_path(str(ROOT / "scripts/benchmark_conversion.py"))
benchmark = script["benchmark"]


@pytest.fixture
def trajectory(tmp_path, monkeypatch):
    monkeypatch.setattr(molopconfig, "show_progress_bar", False)
    source = tmp_path / "frames.xyz"
    source.write_text("1\na\nHe 0 0 0\n1\nb\nHe 1 0 0\n", encoding="utf-8")
    return source


@pytest.mark.parametrize(
    "strategy,split,phases",
    [
        ("direct", False, ("parse", "convert")),
        ("checked", True, ("parse", "check", "execute")),
        ("staged", False, ("parse", "check", "render", "publish")),
    ],
)
def test_all_frames_and_stages_are_accounted_for(trajectory, strategy, split, phases):
    data = benchmark([trajectory], strategy=strategy, split=split, repeat=2)
    assert data["files"] == 1 and data["frames"] == 2
    assert data["input_bytes"] == trajectory.stat().st_size
    assert data["output_files"] == (2 if split else 1)
    assert data["output_bytes"] > 0
    assert len(data["seconds"]) == 2 and len(data["warmup_seconds"]) == 1
    for trial in data["seconds"]:
        assert sum(trial[k] for k in phases) == pytest.approx(trial["total"])
    assert data["frames_per_second"] == 2 / data["median_seconds"]["total"]
    assert list(trajectory.parent.iterdir()) == [trajectory]


def test_memory_measurements_include_warmup_and_exclude_sampling_time(trajectory, monkeypatch):
    sample_memory = script["_memory_sample"]
    clock = 0

    def tick():
        nonlocal clock
        clock += 1
        return clock

    def slow_sample():
        nonlocal clock
        clock += 100
        return sample_memory()

    monkeypatch.setitem(benchmark.__globals__, "perf_counter", tick)
    monkeypatch.setitem(benchmark.__globals__, "_memory_sample", slow_sample)
    data = benchmark([trajectory], memory=True, warmup=1, repeat=2, strategy="checked")
    assert len(data["memory_bytes"]) == 3
    for sample in data["memory_bytes"]:
        assert set(sample) == {"parsed", "written", "released"}
        for stage in sample.values():
            assert stage["processes"] >= 1
            assert stage["rss"] >= stage["parent_rss"] > 0
    for trial in data["warmup_seconds"] + data["seconds"]:
        assert trial == {"parse": 1, "check": 1, "execute": 1, "total": 3}


def test_restricted_workers_do_not_produce_partial_memory_totals(monkeypatch):
    def denied():
        raise psutil.AccessDenied(1)

    child = SimpleNamespace(memory_full_info=denied, memory_info=lambda: SimpleNamespace(rss=6))
    parent = SimpleNamespace(
        children=lambda recursive: [child],
        memory_full_info=lambda: SimpleNamespace(rss=5, pss=4),
    )
    monkeypatch.setattr(psutil, "Process", lambda: parent)
    sample = script["_memory_sample"]
    assert sample() == {"processes": 2, "parent_rss": 5, "parent_pss": 4, "rss": 11}
    child.memory_info = denied
    assert sample() == {"processes": 1, "parent_rss": 5, "parent_pss": 4, "unavailable": 1}


def test_vasp_input_counts_all_members_of_each_record():
    path = ROOT / "tests/test_files/periodic_polymers/pet/XDATCAR"
    result = benchmark(
        [path],
        target="vaspinp",
        split=True,
        strategy="staged",
        options={"incar": {"NSW": 0}, "kpoints": [3, 3, 3]},
        warmup=0,
        repeat=1,
    )
    assert result["output_files"] == 3 * result["frames"] == 36


def test_partial_parse_and_failed_export_are_not_speedups(trajectory):
    bad = trajectory.with_name("bad.xyz")
    bad.write_text("2\nincomplete\nHe 0 0 0\n")
    with pytest.raises(RuntimeError, match="Parsed 1 of 2"):
        benchmark([trajectory, bad], repeat=1, warmup=0)
    for strategy in ("direct", "checked", "staged"):
        with pytest.raises(RuntimeError, match="exports failed"):
            benchmark([trajectory], target="cube", strategy=strategy, repeat=1, warmup=0)
