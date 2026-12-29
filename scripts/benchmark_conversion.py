"""Time complete all-frame parses and real exports to fresh temporary directories.

PYTHONPATH=src python scripts/benchmark_conversion.py --case mixed --format sdf
PYTHONPATH=src python scripts/benchmark_conversion.py --case gaussian --jobs 4 --write-jobs 1
PYTHONPATH=src python scripts/benchmark_conversion.py --case gaussian --jobs 8 --repeat 24 --memory
PYTHONPATH=src python scripts/benchmark_conversion.py --inputs runs/*.log --format xyz
"""

from __future__ import annotations

import argparse
import gc
import hashlib
import json
import statistics
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
from zipfile import ZipFile

import molop
from molop import AutoParser, FileBundle, ParseOptions, molopconfig


ROOT = Path(__file__).resolve().parents[1]
FIXTURES = ROOT / "tests/test_files"


def inputs(case: str, directory: Path) -> list[Path]:
    if case == "mixed":
        with ZipFile(ROOT / "docs/assets/examples/quickstart.zip") as archive:
            names = [n for n in archive.namelist() if n.startswith("jobs/") and not n.endswith("/")]
            return sorted(Path(archive.extract(n, directory)) for n in names)
    if case == "gaussian":
        return sorted((FIXTURES / "g16log").glob("*.log"))
    raise ValueError(f"Unknown case {case}")


def _verify_content(path: Path, block: str | bytes) -> int:
    """Compare a grid or multi-frame output without allocating another full copy."""
    size = 0
    chunk_size = 256 * 1024
    with path.open("rb") as stream:
        for start in range(0, len(block), chunk_size):
            part = block[start : start + chunk_size]
            data = part.encode("utf-8") if isinstance(part, str) else part
            if stream.read(len(data)) != data:
                raise RuntimeError(f"Mismatched output {path}")
            size += len(data)
        if not size or stream.read(1):
            raise RuntimeError(f"Empty or mismatched output {path}")
    return size


def _verify(batch, report, paths: list[Path], directory: Path, split: bool) -> dict:
    """Keep validation outside the timer and fail on missing files, frames or content."""
    counts = {Path(job.file_path): len(job) for job in batch}
    if set(counts) != set(paths) or len(counts) != len(paths) or not all(counts.values()):
        raise RuntimeError(f"Parsed {len(counts)} of {len(paths)} inputs or lost frames")
    if not report.ok:
        failure = report.failures[0]
        raise RuntimeError(
            f"{len(report.failures)} exports failed: {failure.file_path} {failure.failure}"
        )
    if [o.file_path for o in report.outcomes] != batch.file_paths:
        raise RuntimeError("Export outcomes do not match the input batch")
    written = set()
    total_bytes = 0
    for item in report.outcomes:
        expected = counts[Path(item.file_path)]
        if item.status != "written" or item.frame_indices != tuple(range(expected)):
            raise RuntimeError(f"Incomplete frame selection for {item.file_path}")
        records = item.value if isinstance(item.value, list) else [item.value]
        if len(records) != (expected if split else 1):
            raise RuntimeError(f"Unexpected output count for {item.file_path}")
        blocks = [
            block
            for record in records
            for block in (record.values() if isinstance(record, FileBundle) else [record])
        ]
        if not blocks or len(blocks) != len(item.output_paths):
            raise RuntimeError(f"Missing output paths for {item.file_path}")
        for filename, block in zip(item.output_paths, blocks, strict=True):
            path = Path(filename)
            if path in written or not block:
                raise RuntimeError(f"Empty or duplicate output {path}")
            written.add(path)
            total_bytes += _verify_content(path, block)
    if written != {p for p in directory.rglob("*") if p.is_file()}:
        raise RuntimeError("On-disk files differ from the export report")
    # Ignore the temporary directory name when comparing repeated mixed batches.
    relative = {
        str(p.relative_to(FIXTURES)) if p.is_relative_to(FIXTURES) else p.name: n
        for p, n in counts.items()
    }
    return {
        "files": len(counts),
        "frames": sum(counts.values()),
        "counts_sha256": hashlib.sha256(json.dumps(relative, sort_keys=True).encode()).hexdigest(),
        "output_files": len(written),
        "output_bytes": total_bytes,
        "modes": dict(Counter(m for item in report.outcomes for m in item.writer_modes)),
        "warnings": dict(Counter(w.code for item in report.outcomes for w in item.warnings)),
    }


def _memory_sample() -> dict[str, int]:
    """Sample the process tree in bytes. PSS apportions shared pages when available."""
    import psutil

    parent = psutil.Process()
    result: dict[str, int] = {}
    try:
        children = parent.children(recursive=True)
    except psutil.AccessDenied:
        children = []
        result["unavailable"] = 1
    samples = []
    for process in [parent, *children]:
        try:
            try:
                info = process.memory_full_info()
            except psutil.AccessDenied:
                info = process.memory_info()
        except psutil.NoSuchProcess:
            continue
        except psutil.AccessDenied:
            result["unavailable"] = result.get("unavailable", 0) + 1
            continue
        if process is parent:
            for field in ("rss", "pss", "uss"):
                if hasattr(info, field):
                    result[f"parent_{field}"] = getattr(info, field)
        samples.append(info)
    result["processes"] = len(samples)
    if samples and "unavailable" not in result:
        for field in ("rss", "pss", "uss"):
            if all(hasattr(sample, field) for sample in samples):
                result[field] = sum(getattr(sample, field) for sample in samples)
    return result


def _run(
    paths, directory, *, target, jobs, write_jobs, split, strategy, options, strict, memory=None
):
    export = {
        "frame": "all",
        "output_dir": directory,
        "embed_in_one_file": not split,
        "n_jobs": write_jobs,
    }
    parse_options = ParseOptions(source_decode_errors="surrogateescape")
    rendered = None
    start = perf_counter()
    batch = AutoParser(paths, n_jobs=jobs, parse_options=parse_options)
    parsed = perf_counter()
    convert_start = parsed
    if memory is not None:
        memory["parsed"] = _memory_sample()
        convert_start = perf_counter()
    if strategy == "direct":
        report = batch.format_transform(
            target, **export, **options, write_to_disk=True, return_report=True
        )
        end = perf_counter()
        stages = {"convert": end - convert_start}
    else:
        plan = batch.check_export(target, **export, **options, strict=strict)
        checked = perf_counter()
        ready = checked
        if strategy == "staged":
            # Publishing the same plan includes dependency and destination checks.
            rendered = batch.format_transform(plan, return_report=True)
            ready = perf_counter()
        report = batch.format_transform(plan, return_report=True, write_to_disk=True)
        end = perf_counter()
        stages = {"check": checked - convert_start}
        if strategy == "staged":
            stages.update(render=ready - checked, publish=end - ready)
        else:
            stages["execute"] = end - checked
    if memory is not None:
        memory["written"] = _memory_sample()
    workload = _verify(batch, report, paths, directory, split)
    if rendered is not None and (not rendered.ok or rendered.outputs != report.outputs):
        raise RuntimeError("Rendered and published outputs differ")
    times = {"parse": parsed - start, **stages}
    return workload, {**times, "total": sum(times.values())}


def benchmark(
    paths: list[Path],
    *,
    target: str = "xyz",
    jobs: int = 1,
    write_jobs: int | None = None,
    split: bool = False,
    strategy: str = "direct",
    options: dict | None = None,
    strict: bool = False,
    repeat: int = 3,
    warmup: int = 1,
    memory: bool = False,
) -> dict:
    """Time fresh batches. Never reuse a parsed frame or a plan across trials."""
    paths = [p.absolute() for p in paths]
    if not paths or len(set(paths)) != len(paths) or not all(p.is_file() for p in paths):
        raise ValueError("Expected distinct existing input files")
    if repeat < 1 or warmup < 0:
        raise ValueError("repeat must be positive and warmup nonnegative")
    if strategy not in {"direct", "checked", "staged"} or (strict and strategy == "direct"):
        raise ValueError(
            "Use direct, checked or staged. Strict checking requires an explicit plan."
        )
    config = {
        "target": target,
        "jobs": jobs,
        "write_jobs": jobs if write_jobs is None else write_jobs,
        "split": split,
        "strategy": strategy,
        "strict": strict,
        "options": options or {},
    }
    runs = []
    samples = []
    reference = None
    for _ in range(warmup + repeat):
        # Leave the caller's automatic GC policy intact for retention measurements.
        if not memory:
            gc.collect()
        sample = {} if memory else None
        with TemporaryDirectory(prefix="molop-conversion-") as folder:
            workload, times = _run(paths, Path(folder), **config, memory=sample)
        if sample is not None:
            sample["released"] = _memory_sample()
            samples.append(sample)
        if reference is not None and workload != reference:
            raise RuntimeError(f"Inconsistent workload: {workload} vs {reference}")
        reference = workload
        runs.append(times)
    measured = runs[warmup:]
    median = {k: statistics.median(r[k] for r in measured) for k in measured[0]}
    return {
        "source": molop.__file__,
        **config,
        **workload,
        "input_bytes": sum(p.stat().st_size for p in paths),
        **({"memory_bytes": samples} if memory else {}),
        "warmup_seconds": runs[:warmup],
        "seconds": measured,
        "median_seconds": median,
        "frames_per_second": workload["frames"] / median["total"],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    sources = parser.add_mutually_exclusive_group()
    sources.add_argument("--case", choices=("mixed", "gaussian"), default="mixed")
    sources.add_argument("--inputs", type=Path, nargs="+", help="Files with distinct output names")
    parser.add_argument("--format", dest="target", default="xyz")
    parser.add_argument("--options", type=json.loads, default={}, help="JSON writer options")
    parser.add_argument("--split", action="store_true", help="Write separate records per frame")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--write-jobs", type=int, help="Override jobs for conversion only")
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--warmup", type=int, default=1)
    parser.add_argument(
        "--memory",
        action="store_true",
        help="Sample process-tree memory after parse, write and release, including warmups. "
        "Report stage snapshots without forcing GC. Timings exclude sampling.",
    )
    parser.add_argument("--strategy", choices=("direct", "checked", "staged"), default="direct")
    parser.add_argument("--strict", action="store_true", help="Fingerprint checked or staged plans")
    args = vars(parser.parse_args())
    case = args.pop("case")
    paths = args.pop("inputs")
    if not isinstance(args["options"], dict):
        parser.error("--options requires a JSON object")
    molopconfig.quiet()
    with TemporaryDirectory(prefix="molop-input-") as directory:
        result = benchmark(paths or inputs(case, Path(directory)), **args)
        print(json.dumps({"case": "custom" if paths else case, **result}))


if __name__ == "__main__":
    main()
