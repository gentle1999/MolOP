"""The parsing benchmark must never count dropped files as a speedup."""

import hashlib
import importlib.util
import json
import statistics
from pathlib import Path

import pytest

from molop import molopconfig


@pytest.fixture
def benchmark(tmp_path, monkeypatch):
    path = Path(__file__).resolve().parents[1] / "scripts" / "benchmark_parsing.py"
    spec = importlib.util.spec_from_file_location(path.stem, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.FIXTURES = tmp_path
    monkeypatch.setattr(molopconfig, "show_progress_bar", False)
    directory = tmp_path / "xyz"
    directory.mkdir()
    frame = "1\ncomment\nHe 0 0 0\n"
    (directory / "a.xyz").write_text(frame)
    (directory / "b.xyz").write_text(frame * 2)
    return module


def test_benchmark_records_the_frame_count_for_each_input(benchmark):
    result = benchmark.benchmark("xyz", 2)
    expected = json.dumps({"xyz/a.xyz": 1, "xyz/b.xyz": 2}, sort_keys=True).encode()

    assert result["files"] == 2
    assert result["frames"] == 3
    assert result["counts_sha256"] == hashlib.sha256(expected).hexdigest()
    assert len(result["seconds"]) == 2
    assert result["median_seconds"] == statistics.median(result["seconds"])


def test_benchmark_rejects_partial_batches(benchmark):
    (benchmark.FIXTURES / "xyz" / "bad.xyz").write_text("2\nincomplete\nH 0 0 0\n")
    with pytest.raises(RuntimeError, match="parsed 2 of 3"):
        benchmark.benchmark("xyz", 1)


def test_benchmark_rejects_different_counts_even_if_the_total_is_unchanged(benchmark):
    parse = benchmark.AutoParser
    first = benchmark.FIXTURES / "xyz" / "a.xyz"
    second = first.with_name("b.xyz")
    calls = 0

    def change_after_first_measurement(*args, **kwargs):
        nonlocal calls
        result = parse(*args, **kwargs)
        calls += 1
        if calls == 2:  # Warmup and one timed batch have completed.
            one, two = first.read_bytes(), second.read_bytes()
            first.write_bytes(two)
            second.write_bytes(one)
        return result

    benchmark.AutoParser = change_after_first_measurement
    with pytest.raises(RuntimeError, match="inconsistent frame counts"):
        benchmark.benchmark("xyz", 2)
