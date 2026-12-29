# Parse files

Extract the [quickstart archive](../../assets/examples/quickstart.zip). Start Python in the directory
containing `jobs/` and `extras/`. The eight files in `jobs/` include two Gaussian logs, five `.out` files
from different programs and an extensionless `OUTCAR`.

## Parse the directory

```python
from molop import AutoParser

batch = AutoParser("jobs/*", n_jobs=1)
for job in batch:
    print(job.filename, job.detected_format_id, len(job))
```

??? example "Filename, detected format and frame count"

    ```text
    OUTCAR vaspout 2
    cp2k_water.out cp2kout 1
    cu_ts.log g16log 13
    mn_complex_sp.log g16log 1
    psi4_water.out psi4out 6
    pyscf_water.out pyscfout 7
    water_mp2.out orcaout 1
    xtb_opt.out xtbout 1
    ```

The returned `FileBatchModelDisk` contains successfully parsed files with at least one frame.
`"jobs/*"` includes `OUTCAR`. The pattern `"jobs/*.*"` would miss it.

## Paths, globs and in-memory inputs

Pass multiple inputs together. The first two entries both match `xtb_opt.out`.
MolOP sorts and deduplicates absolute paths.

```python
from pathlib import Path

subset = AutoParser(["jobs/xtb_opt.out", "jobs/*.out", Path("jobs/OUTCAR")], n_jobs=1)
print(len(subset), subset.file_names.count("xtb_opt.out"))
```

??? example "File count and occurrences of the xTB log"

    ```text
    6 1
    ```

Look up a parsed file by string or `Path`. Intersection (`&`) and difference (`-`) preserve the order
of the left batch. For example, `batch[::-1] - Path("jobs/OUTCAR")` returns the other files in
reverse order. `AutoFileParser` reads a file directly. Use the text or bytes entry point for in-memory data.

```python
from molop import AutoBytesParser, AutoFileParser, AutoTextParser

path = Path("jobs/xtb_opt.out")
disk = AutoFileParser(path)
text = AutoTextParser(path.read_text(encoding="utf-8"), parser_detection="xtbout")
raw = AutoBytesParser(path.read_bytes(), parser_detection="xtbout")
print([len(job[-1].atoms) for job in (disk, text, raw)])
```

??? example "Atom counts from all three entry points"

    ```text
    [13, 13, 13]
    ```

`AutoMemoryParser` accepts both text and bytes. It treats strings as content. Use a disk parser for paths.

## Select frames

```python
job = batch["jobs/cu_ts.log"]
print(len(job), job[0].frame_id, job[-1].frame_id)

finals = AutoParser("jobs/*", only_last_frame=True, n_jobs=1)
print(len(finals), sum(len(item) for item in finals))
```

??? example "Copper frame count and IDs, then final-only file and frame counts"

    ```text
    13 0 12
    8 8
    ```

With `only_last_frame=True`, MolOP identifies the format from the document and retains the
last frame. Its `frame_id` is 0. For formats with source locators, set
`capture_source_evidence=True` to read the original zero-based position from `file_frame_index`.
Use integer indices, including NumPy integers, to select frames. Boolean masks raise `TypeError`.

`job.file_size` reports the original byte count, even after MolOP releases the text.
For a text stream or string, MolOP counts the bytes in the selected encoding.
MolOP detects a leading UTF-8 byte order mark (BOM) automatically. The file size and artifact
hash include the BOM. The decoded text and frame spans start after it.

## Read a log and its companion files together {#sidecars}

By default, each reader opens only the supplied file. Pass `sidecars=True` to
`AutoFileParser`, `AutoParser` or `iter_parse_outcomes` to look for companion
files beside each log. Supply a filename, a `Path` or a list of paths to
choose the files yourself. Relative paths start at each primary file's directory.

In the archive, the CP2K optimization log `extras/geo.out` is paired with `extras/geo-pos-1.xyz`.
After automatic discovery, inspect the sources for each field.

```python
pair = AutoFileParser("extras/geo.out", sidecars=True)
calc = pair.calculation
print([source.kind for source in calc.sources])
print([source.kind for source in calc.sources_for("coords")])
print([(frame.frame_id, len(frame.atoms)) for frame in pair])
```

??? example "Sources, frame IDs and atom counts"

    ```text
    ['cp2kout', 'cp2k_positions']
    ['cp2k_positions']
    [(0, 3), (1, 3), (2, 3)]
    ```

| Primary file | Automatic discovery |
| --- | --- |
| [Gaussian log](../reference/formats/g16log.md) | Select one matching wavefunction by stem, preferring [FCHK](../reference/formats/g16fchk.md) (`.fchk`, `.fch`, `.fck`), then [Molden](../reference/formats/molden.md), then [WFN](../reference/formats/wfn.md). |
| [Q-Chem log](../reference/formats/qchemout.md) | Select a same-stem [Q-Chem FCHK](../reference/formats/qchemfchk.md) (`.fchk`, `.fch`, `.fck`), then Molden or WFN if no checkpoint is present. |
| [Psi4 log](../reference/formats/psi4out.md) | Select a same-stem [Psi4 FCHK](../reference/formats/psi4fchk.md) (`.fchk`, `.fch`, `.fck`), then Molden or WFN if no checkpoint is present. |
| [PySCF log](../reference/formats/pyscfout.md) | Select a same-stem Molden file, falling back to WFN. A matching Cube file can also supply a grid. |
| [ORCA log](../reference/formats/orcaout.md) | Look for both [`.hess`](../reference/formats/orcahess.md) and [`.engrad`](../reference/formats/engrad.md) with the same stem. Prefer a [molecular export from `orca_2json`](../reference/formats/orcajson.md) for the wavefunction, followed by Molden and WFN. |
| [xTB and g-xTB logs](../reference/formats/xtbaux.md) | Use the task and `--namespace` to find files such as `hessian`, `vibspectrum`, `g98.out` and `molden.input`. Add `only_last_frame=True` for concatenated runs. |
| [CP2K Quickstep log](../reference/formats/cp2kout.md) | Match `PROJECT-pos-1.xyz` to consecutive force evaluations by step, energy and atom order. `PROJECT` is the project name in the log. |

Gaussian, Q-Chem, Psi4, PySCF, ORCA, xTB and g-xTB logs can also take one [Cube grid](../reference/formats/cube.md) with a matching stem
and extension `.cube` or `.cub`. An xTB `--namespace` takes precedence over the stem.
For other names, pass `sidecars="density.cube"`. Access the samples through `job[-1].grid`.

If several jobs share a directory, specify `sidecars="job.fchk"` or
`sidecars=["water.hess", "water.molden.input"]`. Explicit selection disables
discovery. `AutoMemoryParser` reads only the supplied content. The CLI accepts
`--sidecars` or repeated `--sidecar PATH` options.

The CP2K position trajectory supplies geometry to each matching frame.
Use `sidecars="geo-pos-2.xyz"` to select a different trajectory.
Other readers attach companions to the final frame. Readers compare the available atom
order, coordinates and shared results. A conflict reports the file and reason.
`capture_source_evidence=True` records a SHA-256 for each companion separately
from the primary file's hash and source spans. `only_extract_structure=True`
skips property files. An xTB log without coordinates can still receive geometry
from its companions.

Pass settings such as `source_decode_errors="surrogateescape"` directly to the
reader. To reuse a group of settings across calls, construct `ParseOptions`
once and pass it as `parse_options`.

## Inspect results and sources by calculation

`job.calculation` references the parsed frames without reopening files or copying matrices.
`calc.input` gives the retained settings for the first stage. `calc.stages` lists stages in
source order and `calc.frames` contains the retained frames. If the last stage has no
available frame, `calc.results` is `None`. For a multi-stage job, inspect `stage.input`
and `stage.results` for each stage.

Use `calc.sources_for("wavefunction.coefficients")` to trace orbital coefficients or
`calc.sources_for("vibrations.frequencies", frame=0)` to select a frame. The result
contains only contributors to that field. Missing fields return an empty tuple.
Each source lists consistency checks in `checked_fields`.

When a batch includes logs and companions, `batch.calculations` groups the companions
actually read with their logs. Independent jobs that share a filename stem remain
separate. The original `batch` still indexes individual files.

## Automatic and explicit format detection

The default `parser_detection="auto"` chooses reader candidates from the extension and probes the
content. Extensions and format IDs are case-insensitive. An unknown explicit ID is unsupported
and disables automatic detection. Use a format ID to resolve ambiguous extensions.

```python
gaussian = AutoParser("jobs/*.log", parser_detection="g16log", n_jobs=1)
print(gaussian.file_names)
```

??? example "Both logs are known Gaussian outputs"

    ```text
    ['cu_ts.log', 'mn_complex_sp.log']
    ```

See the [format overview](../reference/format_support.md) for format IDs.

## Parallel and structure-only parsing

```python
structures = AutoParser("jobs/*", n_jobs=2, only_extract_structure=True)
print(len(structures), len(structures["jobs/cu_ts.log"][-1].atoms))
```

??? example "File count and atoms in the copper complex"

    ```text
    8 46
    ```

`AutoParser` and all batch operations default to `n_jobs=-1`. MolOP resolves this to the smaller of
the process-aware CPU limit and the global `molopconfig.max_jobs` ceiling. With the default
`max_jobs=None`, the limit follows observable scheduler/container quotas and CPU affinity where the
platform exposes them. Set a positive `max_jobs` for a process-wide ceiling. Pass a positive `n_jobs`
to request a specific worker count, or use `n_jobs=1` for a small batch or debugging. The CLI parse
and operation commands follow the same independent `-1` default.

Parsing uses the full `effective_max_jobs` ceiling. Operations that may invoke MolGR
have an additional CPU limit. See [Batch parallelism](batch.md#parallel).

`only_extract_structure=True` skips non-structural results and is unsuitable for extracting energy
or thermochemistry.

## Find failed inputs {#outcomes}

Pass the batch and a deliberately missing path to `AutoParser`.
`report.batch` retains all eight successes. The failure record identifies the missing path.

```python
report = AutoParser(["jobs/*", "missing.out"], return_report=True, n_jobs=1)
print(len(report.outcomes), len(report.batch))
for item in report.failures:
    print(Path(item.file_path).name, item.status)
```

??? example "Output, excluding log messages"

    ```text
    9 8
    missing.out missing
    ```

The report has one outcome per distinct expanded path. A glob that matches nothing
produces no outcome. Inspect `report.failures` and `item.failure.message` when available,
or use `molop parse "jobs/*" --report` in the shell.

Use `from molop import iter_parse_outcomes` to process inputs without retaining a batch.
The iterator keeps duplicate paths. Parallel results can arrive out of order, so use
`item.input_index` to identify the input. Set `fail_fast=True` to raise `BatchParseError`
on the first failed outcome. See [Troubleshooting](troubleshooting.md) for other causes.

## Learn more

- [Read calculation results](results.md)
- [Batch summaries](batch.md)
- [Format overview](../reference/format_support.md)
- [Source evidence and serialization](../reference/behavior/serialization.md)
