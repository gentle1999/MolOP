# Development environment and quality gates

This page is for source contributors, not end-user installation.

## Create the environment

```bash
git clone https://github.com/gentle1999/MolOP.git
cd MolOP
uv sync
```

## Common checks

```bash
uv run ruff format . --check
uv run ruff check .
uv run mypy src
uv run pyright
uv run pytest --no-cov -q
```

Run the repository aggregate gate with:

```bash
make check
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

## Documentation checks

```bash
uv run rumdl check README.md README.zh.md $(rg --files docs -g '*.md')
uv run pytest -q tests/test_documentation_examples.py --no-cov
uv run pytest -q tests/format_feature_coverage --no-cov
NO_MKDOCS_2_WARNING=1 uv run --frozen --group docs mkdocs build --strict
```

Hooks and tests maintain format capability pages. Reader/writer changes require format coverage tests,
not only a site build.

## Release workflow

Releases are created manually on GitHub. After the release changes are merged into `main`, open the
[new release page](https://github.com/gentle1999/MolOP/releases/new), draft a release, create a `v*` tag
such as `v0.2.13` from `main`, and publish it.

The resulting `v*` tag event triggers `.github/workflows/ci.yaml` and
`.github/workflows/docs-deploy.yml`. After all quality, build, documentation, and test gates pass, CI
uploads the distributions to the existing GitHub Release and publishes them to PyPI through trusted
publishing. The documentation workflow publishes the versioned documentation and updates the `latest`
alias. Verify both workflow runs before announcing the version.

## Before committing

```bash
git diff --check
git status --short
```

Confirm that local logs, build directories, and unrelated user changes are not staged.
