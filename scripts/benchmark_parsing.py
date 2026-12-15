"""Time warm parsing on the repository fixtures, excluding graph recovery.

Run the same script with each version on PYTHONPATH. One JSON record per case
includes per-run wall time and a digest of the file names and frame counts.
On Linux, one single-process case with --repeat 1 also reports the process
peak RSS in KiB, including imports and warmup.
Example: PYTHONPATH=src python scripts/benchmark_parsing.py --case gaussian-last
"""

from __future__ import annotations

import argparse
import gc
import hashlib
import json
import statistics
import sys
import time
from pathlib import Path

import molop
from molop import AutoBytesParser, AutoParser, ParseOptions, molopconfig


FIXTURES = Path(__file__).resolve().parents[1] / "tests" / "test_files"
# Keep each workload separate so changes to fast paths are visible.
CASES = {
    "gaussian": ("g16log", (".log",), 1, {}),
    "gaussian-last": ("g16log", (".log",), 1, {"only_last_frame": True}),
    "gaussian-structure": ("g16log", (".log",), 1, {"only_extract_structure": True}),
    "gaussian-parallel": ("g16log", (".log",), 4, {}),
    "gaussian-evidence": ("g16log", (".log",), 1, {"capture_source_evidence": True}),
    "gaussian-input": ("g16gjf", (".gjf",), 1, {}),
    "orca": ("orca", (".out", ".log"), 1, {}),
    "orca-last": ("orca", (".out", ".log"), 1, {"only_last_frame": True}),
    "orca-structure": ("orca", (".out", ".log"), 1, {"only_extract_structure": True}),
    "orca-input": ("orca", (".inp",), 1, {}),
    "xyz": ("xyz", (".xyz",), 1, {}),
    "fchk": ("g16fchk", (".fchk",), 1, {}),
    "fchk-structure": ("g16fchk", (".fchk",), 1, {"only_extract_structure": True}),
    "xtb": ("xtbout", (".out",), 1, {}),
}
BYTES_CASES = {"gaussian-bytes-lf": b"\n", "gaussian-bytes-crlf": b"\r\n"}


def benchmark_bytes(case: str, repeat: int) -> dict:
    """Measure automatic detection and parsing after the file is in memory."""
    path = FIXTURES / "g16log" / "4-INT3-Opt.log"
    data = path.read_bytes().replace(b"\r\n", b"\n").replace(b"\n", BYTES_CASES[case])
    options = ParseOptions(only_last_frame=True, source_decode_errors="surrogateescape")
    AutoBytesParser(path.with_name("H2O.log").read_bytes(), parse_options=options)
    times = []
    for _ in range(repeat):
        gc.collect()
        start = time.perf_counter()
        parsed = AutoBytesParser(data, parse_options=options)
        times.append(time.perf_counter() - start)
        if parsed.source_format != "g16log" or len(parsed) != 1:
            raise RuntimeError(f"{case} failed to identify the Gaussian log and its last frame")
        del parsed
    return _result(case, 1, {path.relative_to(FIXTURES).as_posix(): 1}, times)


def benchmark(case: str, repeat: int) -> dict:
    if case in BYTES_CASES:
        return benchmark_bytes(case, repeat)
    folder, suffixes, n_jobs, flags = CASES[case]
    inputs = sorted(p for p in (FIXTURES / folder).rglob("*") if p.suffix.lower() in suffixes)
    if case == "gaussian-input":
        # Exclude the deliberate syntax and geometry error fixtures.
        inputs = [p for p in inputs if "_invalid" not in p.stem]
    if not inputs:
        raise RuntimeError(f"No fixtures for {case}")
    paths = [str(p) for p in inputs]
    options = ParseOptions(source_decode_errors="surrogateescape", **flags)
    warmup = sorted(inputs, key=lambda p: p.stat().st_size)[: 2 * n_jobs]
    AutoParser([str(p) for p in warmup], n_jobs=n_jobs, parse_options=options)
    times = []
    counts = {}
    for _ in range(repeat):
        gc.collect()
        start = time.perf_counter()
        batch = AutoParser(paths, n_jobs=n_jobs, parse_options=options)
        times.append(time.perf_counter() - start)
        observed = {Path(f.file_path).relative_to(FIXTURES).as_posix(): len(f) for f in batch}
        if len(observed) != len(paths) or not all(observed.values()):
            raise RuntimeError(
                f"{case} parsed {len(observed)} of {len(paths)} files or lost frames"
            )
        if counts and observed != counts:
            raise RuntimeError(f"{case} returned inconsistent frame counts")
        counts = observed
        del batch
    return _result(case, n_jobs, counts, times)


def _result(case: str, n_jobs: int, counts: dict[str, int], times: list[float]) -> dict:
    return {
        "case": case,
        "source": molop.__file__,
        "n_jobs": n_jobs,
        "files": len(counts),
        "frames": sum(counts.values()),
        "counts_sha256": hashlib.sha256(json.dumps(counts, sort_keys=True).encode()).hexdigest(),
        "seconds": times,
        "median_seconds": statistics.median(times),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    cases = [*CASES, *BYTES_CASES]
    parser.add_argument("--case", action="append", choices=cases, help="Repeat to select cases.")
    parser.add_argument("--repeat", type=int, default=3)
    args = parser.parse_args()
    if args.repeat < 1:
        parser.error("--repeat must be positive")
    molopconfig.show_progress_bar = False
    selected = args.case or cases
    for case in selected:
        result = benchmark(case, args.repeat)
        # A process high-water mark cannot be reset between cases and omits
        # worker memory. Report it only when it describes this run alone.
        if (
            sys.platform == "linux"
            and len(selected) == 1
            and args.repeat == 1
            and result["n_jobs"] == 1
        ):
            import resource

            result["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        print(json.dumps(result), flush=True)


if __name__ == "__main__":
    main()
