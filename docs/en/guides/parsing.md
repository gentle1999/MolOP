# Parse files

Use `AutoParser` with one file, a glob pattern, or a mixed list of paths.

For a single file without batch setup or worker scheduling, use `AutoFileParser`:

```python
from molop import AutoFileParser

parsed_file = AutoFileParser("water_mp2.out")
print(parsed_file.filename, len(parsed_file), parsed_file.detected_format_id)
```

The format is detected from the extension and source content, and the return
value is the file-level model itself.

## Shortest example

```python
from molop import AutoParser

batch = AutoParser("water_mp2.out", n_jobs=1)
for parsed_file in batch:
    print(parsed_file.filename, len(parsed_file), parsed_file.detected_format_id)
```

The returned `FileBatchModelDisk` contains files that parsed successfully and produced at least one
frame.
For the shared example, output is:

??? example "Output"

    ```text
    water_mp2.out 1 orcaout
    ```

When the caller already has source content, use the memory entry points instead
of creating a temporary file:

```python
from molop import AutoBytesParser, AutoTextParser

xyz = "3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n"
parsed_text = AutoTextParser(xyz, parser_detection="xyz")
raw_bytes = xyz.encode("utf-8")
parsed_bytes = AutoBytesParser(raw_bytes, parser_detection="xyz")
```

`AutoMemoryParser` accepts either kind of source. A string is treated as text,
not as a path; use `AutoFileParser` for paths.

## Input forms

```python
one = AutoParser("calculation.log")
many = AutoParser("results/*.out")
mixed = AutoParser([
    "gaussian/*.log",
    "orca/job.out",
    "structures/*.xyz",
])
```

MolOP expands globs itself. Inputs are converted to absolute paths, deduplicated, and sorted.

Use a string or `pathlib.Path` to look up a file or select paths with `&` and `-`.
For example, `batch[::-1] - Path("results/skipped.log")` keeps the remaining files in reverse
order. Intersections and groups also preserve the selected order.

## Select frames

```python
parsed_file = batch[0]
first = parsed_file[0]
final = parsed_file[-1]

print([(frame.frame_id, len(frame.atoms)) for frame in parsed_file])
```

??? example "Output"

    ```text
    [(0, 3)]
    ```

When only final results matter and memory use is important:

```python
batch = AutoParser("results/*.log", only_last_frame=True)
```

With `only_last_frame=True`, MolOP identifies the format from the document and retains the
last frame. Its `frame_id` is 0. For formats with source locators, set
`capture_source_evidence=True` to read the original zero-based position from `file_frame_index`.
Use integer indices, including NumPy integers, to select frames. Boolean masks raise `TypeError`.

`parsed_file.file_size` reports the original byte count, even after MolOP releases the text.
For a text stream or string, MolOP counts the bytes in the selected encoding.
MolOP detects a leading UTF-8 byte order mark (BOM) automatically. The file size and artifact
hash include the BOM. The decoded text and frame spans start after it.

## Read a log and its companion files together

By default, each reader opens only the supplied file. Pass `sidecars=True` to
`AutoFileParser`, `AutoParser` or `iter_parse_outcomes` to look for companion
files beside each log. Supply a filename, a `Path` or a list of paths to
choose the files yourself. Relative paths start at each primary file's directory.

For example, with `water.out` and `water.hess` in the same directory, you can
read the Hessian into the final frame.

```python
from molop import AutoFileParser

job = AutoFileParser("water.out", sidecars=True)
calc = job.calculation
print([source.kind for source in calc.sources])
print([source.kind for source in calc.sources_for("hessian")])
print(calc.results.hessian.shape)
```

??? example "Example output"

    ```text
    ['orcaout', 'orcahess']
    ['orcahess']
    (9, 9)
    ```

| Primary file | Automatic discovery |
| --- | --- |
| [Gaussian log](../reference/formats/g16log.md) | Select one matching wavefunction by stem, preferring [FCHK](../reference/formats/g16fchk.md) (`.fchk`, `.fch`, `.fck`), then [Molden](../reference/formats/molden.md), then [WFN](../reference/formats/wfn.md). |
| [Q-Chem log](../reference/formats/qchemout.md) | Select a same-stem [Q-Chem FCHK](../reference/formats/qchemfchk.md) (`.fchk`, `.fch`, `.fck`), then Molden or WFN if no checkpoint is present. |
| [Psi4 log](../reference/formats/psi4out.md) | Select a same-stem [Psi4 FCHK](../reference/formats/psi4fchk.md) (`.fchk`, `.fch`, `.fck`), then Molden or WFN if no checkpoint is present. |
| [PySCF log](../reference/formats/pyscfout.md) | Select a same-stem Molden file, falling back to WFN. A matching Cube file can also supply a grid. |
| [ORCA log](../reference/formats/orcaout.md) | Look for both [`.hess`](../reference/formats/orcahess.md) and [`.engrad`](../reference/formats/engrad.md) with the same stem. Prefer a [molecular export from `orca_2json`](../reference/formats/orcajson.md) for the wavefunction, followed by Molden and WFN. |
| [xTB and g-xTB logs](../reference/formats/xtbaux.md) | Use the task and `--namespace` to find files such as `hessian`, `vibspectrum`, `g98.out` and `molden.input`. Add `only_last_frame=True` for concatenated runs. |

Each log can also take one [Cube grid](../reference/formats/cube.md) with a matching stem
and extension `.cube` or `.cub`. An xTB `--namespace` takes precedence over the stem.
For other names, pass `sidecars="density.cube"`. Access the samples through `job[-1].grid`.

If several jobs share a directory, specify `sidecars="job.fchk"` or
`sidecars=["water.hess", "water.molden.input"]`. Explicit selection disables
discovery. `AutoMemoryParser` reads only the supplied content. The CLI accepts
`--sidecars` or repeated `--sidecar PATH` options.

Companions apply only to the final frame. Readers compare the available atom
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
orca = AutoParser("job.out", parser_detection="orcaout")
xtb = AutoParser("xtb.out", parser_detection="xtbout")
fchk = AutoParser("molecule.fchk", parser_detection="g16fchk")
```

See the [format overview](../reference/format_support.md) for format IDs.

## Parallel and structure-only parsing

```python
batch = AutoParser("results/*")

structures = AutoParser(
    "results/*.log",
    n_jobs=-1,
    only_extract_structure=True,
)
```

`AutoParser` and all batch operations default to `n_jobs=-1`. MolOP resolves this to the smaller of
the process-aware CPU limit and the global `molopconfig.max_jobs` ceiling. With the default
`max_jobs=None`, the limit follows observable scheduler/container quotas and CPU affinity where the
platform exposes them. Set a positive `max_jobs` for a process-wide ceiling. Pass a positive `n_jobs`
to request a specific worker count, or use `n_jobs=1` for a small batch or debugging. The CLI parse
and operation commands follow the same independent `-1` default.

Parsing itself does not use the MolGR safety budget: `AutoParser` keeps the full `effective_max_jobs`
limit. The stricter two-thirds budget applies only after a graph-dependent operation enters MolGR.

`only_extract_structure=True` skips non-structural results and is unsuitable for extracting energy
or thermochemistry.

## Find failed inputs

```python
from pathlib import Path
from molop import AutoParser

inputs = sorted(Path("results").glob("*.out"))
batch = AutoParser(inputs, n_jobs=1)
parsed = {Path(path).resolve() for path in batch.file_paths}
failed = [path for path in inputs if path.resolve() not in parsed]

for path in failed:
    print("not added to batch:", path)
```

When every input succeeds this prints nothing. A missing result produces one line such as:

??? example "Output when a file is omitted"

    ```text
    not added to batch: results/truncated.out
    ```

Missing files, unsupported formats, and files without usable frames are omitted and reported in the
MolOP log. Retry with `n_jobs=1`, then check extensions, encoding, and format IDs in
[Troubleshooting](troubleshooting.md).

## Learn more

- [Read calculation results](results.md)
- [Batch summaries](batch.md)
- [Format overview](../reference/format_support.md)
- [Source evidence and serialization](../developer/contracts/api.md)
