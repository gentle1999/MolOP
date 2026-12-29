# Development environment and quality gates

Run these checks from the repository root when contributing code or documentation.

## Create the environment

```bash
git clone https://github.com/gentle1999/MolOP.git
cd MolOP
uv sync --frozen
```

## Choose a check

| Command | Scope |
| --- | --- |
| `make check` or `make check-fast` | Ruff formatting and linting, mypy, Pyright and both generated stub checks. Run tests and documentation checks separately. |
| `make test-science` | Regular tests without coverage. Excludes `stress` and `orca_output_corpus`. |
| `make test-orca` | Tests marked `orca_output_corpus`, which use the optional ORCA output collection. |
| `make test-native` | Isolated stress tests in `tests/test_log_stress.py`. |
| `make check-docs` | Markdown lint, strict site build, executable examples, bilingual checks, the plugin example and format coverage. |
| `make check-release` | Static, corpus, stress and documentation checks, lockfile verification, regular tests with 85% coverage required, package build and distribution checks. |

When changing a format, also run its focused tests. These checks cover the shared architecture,
the parser convention, the four-module example and the writer declarations.

```bash
uv run pytest --no-cov -q tests/test_io_codec_architecture.py tests/test_parser_style_invariants.py \
  tests/test_developer_format_example.py tests/format_feature_coverage
```

## Benchmark parsing

Run the benchmark from the repository root. Omit `--case` to run every case or use `--help` to list them.

```bash
PYTHONPATH=src uv run --no-sync python scripts/benchmark_parsing.py --case orca --case orca-input --repeat 3
PYTHONPATH=src uv run --no-sync python scripts/benchmark_parsing.py --case gaussian --repeat 1
```

The script warms up each case before timing it and prints one JSON record per case. Disk cases time
`AutoParser` reading files and building models. The `gaussian-bytes-lf` and `gaussian-bytes-crlf` cases
time `AutoBytesParser` detecting the format and extracting the last frame from bytes already in memory.
Timings exclude summaries, graph reconstruction and format conversion.

To compare versions, alternate runs of the same script in the same environment, pointing `PYTHONPATH`
at each source tree in turn. Verify the imported version in `source` and compare `counts_sha256`.
Matching digests confirm the same file names and frame counts per file. Use numerical tests to verify
the scientific results. Inspect individual readings in `seconds` and compare `median_seconds` across
versions. On Linux, running one single-process case with `--repeat 1` also reports the process peak
RSS in KiB, including imports and warmup, in `peak_rss_kib`.

## Benchmark full parsing and conversion

`benchmark_conversion.py` parses every frame from fresh inputs on each run and writes to a new
temporary directory. The `mixed` case uses the eight files from the quickstart archive.
The `gaussian` case uses the logs in `tests/test_files/g16log/`.
The script uses `source_decode_errors="surrogateescape"` to preserve bytes in two legacy logs
where UTF-8 characters span line boundaries. Use `--inputs` for your own files.
Set `--jobs` for the pipeline and `--write-jobs` to override parallelism for conversion.

```bash
PYTHONPATH=src uv run --no-sync python scripts/benchmark_conversion.py --case mixed --format sdf
PYTHONPATH=src uv run --no-sync python scripts/benchmark_conversion.py --case gaussian --jobs 4 --write-jobs 1
PYTHONPATH=src uv run --no-sync python scripts/benchmark_conversion.py --case mixed --format smi --strategy checked
PYTHONPATH=src uv run --no-sync python scripts/benchmark_conversion.py --inputs tests/test_files/add_7_density1.cub --format cube --strategy staged
```

| `--strategy` | Timed stages after parsing |
| --- | --- |
| `direct` (default) | `convert` includes the internal preflight in `format_transform`, computation, rendering and writing |
| `checked` | `check` prepares a reusable plan and `execute` uses it to write the results |
| `staged` | After `check`, `render` produces the data in memory. Then `publish` reuses the plan, checks dependencies and paths, and writes to disk |

The defaults are one warmup and three measured runs. Adjust them with `--warmup` and `--repeat`.
`median_seconds.total` is the median elapsed time from calling `AutoParser` to completing disk output.
Imports, unpacking, post-run validation and cleanup are outside the timer.
By default, each input's frames are written together. Use `--split` for single-frame formats.
The script verifies frame counts per file, frame indices and output bytes. It rejects missing inputs,
failed conversions and incomplete results. Compare `counts_sha256`, `output_files`, `modes` and
`warnings` before comparing throughput.

### Measure memory across batches

Run repeated conversions in one process to see how much memory remains after each batch.
Keep the worker count fixed. You can substitute your own files with `--inputs`.
Include the first run to see the cost of loading readers and starting workers.

```bash
PYTHONPATH=src uv run --no-sync python scripts/benchmark_conversion.py --case gaussian --jobs 8 --warmup 0 --repeat 12 --memory
```

The JSON array `memory_bytes` includes any warmups first. Each entry contains snapshots after
parsing (`parsed`), writing (`written`) and dropping references to the batch, plan and report
(`released`). The timer excludes sampling. This mode leaves garbage collection to Python.
Brief peaks between samples can exceed the reported values.

Compare `released.pss` for the process tree with `released.parent_pss` for the parent alone.
Where supported, proportional set size (`pss`) divides shared pages among processes, and
unique set size (`uss`) counts private pages. Summing resident set size (`rss`) counts shared
pages more than once. If access is restricted, `unavailable` counts denied measurements and
the script omits incomplete totals. If usage keeps growing, check the number of sampled processes
(`processes`) and look for references to frames or plans from earlier batches. Reusable workers
and the allocator can also retain memory.

## Documentation checks

See [Documentation contributions](documentation.md) for the docs environment, notebook execution,
live preview and `make check-docs`. A successful site build alone does not exercise the examples
or compare writer requirements with actual exports.

## Release workflow

After the release changes are merged into `main`, draft a release on the
[new release page](https://github.com/gentle1999/MolOP/releases/new). Create the release tag
from `main` using the `vX.Y.Z` pattern for a stable version, then publish the release.

The tag push triggers `.github/workflows/ci.yaml` and `.github/workflows/docs-deploy.yml`.
After the CI gates pass, CI uploads the distributions to the GitHub Release and publishes
them to PyPI through trusted publishing. The documentation workflow publishes a snapshot
and checks whether the tag can update [`latest`](../release/versioning.md). Verify both runs
before announcing the version.

## Before committing

```bash
git diff --check
git status --short
```

Confirm that local logs, build directories, and unrelated user changes are not staged.
