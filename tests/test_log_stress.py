from __future__ import annotations

import json
import os
import subprocess
import sys
import textwrap
from pathlib import Path

import pytest

from molop.config import available_cpu_count
from molop.io.logic.gaussian.log.locators import locate_g16_section_frames, locate_g16_sections


ROOT = Path(__file__).resolve().parents[1]
LOG_DIR = ROOT / "tests" / "test_files" / "g16log"
# MolGR 0.1.12 rejects these geometries. A future solver may be able to
# reconstruct them, but failures must never shift later frame positions.
KNOWN_MISSING = {
    "000000000000_000016928457_00_conf_01_ts.107c60f3cfcb.log": set(range(28)),
    "dsgdb9nsd_042726-4+.log": {0},
    "dsgdb9nsd_126081-4.log": {0},
    "dsgdb9nsd_128888-1.log": {0},
}


def _count_frames(path: Path) -> int:
    text = path.read_text(encoding="utf-8", errors="surrogateescape")
    return sum(
        len(locate_g16_section_frames(text, section)) for section in locate_g16_sections(text)
    )


_STRESS_WORKER = textwrap.dedent(
    """
    import hashlib
    import json
    import sys
    from pathlib import Path

    from molop import AutoParser, molopconfig
    from molop.io.codec_types import ParseOptions

    molopconfig.show_progress_bar = False
    assert molopconfig.prewarm_topologies is False
    n_jobs = int(sys.argv[1])
    paths = %r
    # Two legacy logs wrap UTF-8 characters across archive lines. Preserve
    # every source byte while using the same decoding policy as the count above.
    batch = AutoParser(paths, n_jobs=n_jobs, parse_options=ParseOptions(
        only_last_frame=False, source_decode_errors="surrogateescape",
    ))
    summary = batch.to_summary_df(frame="all", n_jobs=n_jobs)
    rendered = batch.format_transform("smi", frame="all", embed_in_one_file=False, n_jobs=n_jobs)
    frame_count = sum(len(file_model) for file_model in batch)
    assert len(batch) == len(rendered) == len(paths)
    assert len(summary) == frame_count
    # Keep the per-frame count as well as checking for empty placeholders.
    for file in batch:
        rows = rendered[str(file.file_path)]
        assert isinstance(rows, list) and len(rows) == len(file)
    print(json.dumps({
        "frames": frame_count,
        "missing": {
            Path(path).name: [i for i, text in enumerate(rows) if not text]
            for path, rows in rendered.items() if not all(rows)
        },
        "smiles_digest": hashlib.sha256(json.dumps(rendered, sort_keys=True).encode()).hexdigest(),
    }))
    """
)


@pytest.mark.stress
def test_gaussian_log_lazy_reconstruction_stress() -> None:
    """Repeat the spawn/loky log workflow in isolated processes."""

    environment = os.environ.copy()
    for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        environment[variable] = "1"
    source_path = str(ROOT / "src")
    environment["PYTHONPATH"] = os.pathsep.join(
        path for path in (source_path, environment.get("PYTHONPATH")) if path
    )
    paths = sorted(LOG_DIR.glob("*.log"))
    assert paths
    expected_frames = sum(map(_count_frames, paths))
    assert expected_frames >= len(paths)
    worker = _STRESS_WORKER % [p.relative_to(ROOT).as_posix() for p in paths]
    # Keep the stress workload bounded while using the available runner
    # capacity up to four processes. A one-CPU runner falls back to serial mode.
    n_jobs = max(1, min(4, available_cpu_count(), len(paths)))

    digests: set[str] = set()
    worker_counts = tuple(sorted({1, n_jobs}))
    for worker_count in worker_counts:
        for iteration in range(2):
            completed = subprocess.run(
                [sys.executable, "-c", worker, str(worker_count)],
                cwd=ROOT,
                env=environment,
                capture_output=True,
                text=True,
                timeout=180,
                check=False,
            )
            assert completed.returncode == 0, (
                f"stress run n_jobs={worker_count}, iteration {iteration + 1} failed with exit code "
                f"{completed.returncode}\nstdout:\n{completed.stdout}\nstderr:\n{completed.stderr}"
            )
            output_lines = [line for line in completed.stdout.splitlines() if line.strip()]
            assert output_lines, (
                f"stress run n_jobs={worker_count}, iteration {iteration + 1} produced no result"
            )
            result = json.loads(output_lines[-1])
            assert result["frames"] == expected_frames
            for name, indices in result["missing"].items():
                assert set(indices) <= KNOWN_MISSING.get(name, set()), (name, indices)
            digests.add(result["smiles_digest"])

    # Equal counts can still hide lost stereochemistry on prewarmed graphs.
    assert len(digests) == 1
