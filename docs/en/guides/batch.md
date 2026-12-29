# Batch summaries

Extract the [quickstart archive](../../assets/examples/quickstart.zip) and start Python in the directory
containing `jobs/`. Save the last frame from each of the eight files, then compare frame selections.

## Build a full table of final frames

```python
from molop import AutoParser

batch = AutoParser("jobs/*", n_jobs=1)
summary = batch.to_summary_df(
    frame=-1, brief=False, flatten_columns=True, n_jobs=1
)
summary.to_csv("batch-final.csv", index=False)
print(summary.shape)
```

??? example "Row and column counts"

    ```text
    (8, 70)
    ```

Each row in `batch-final.csv` represents a file. The columns cover the fields available across the
batch. Missing values remain empty. Check the [parse report](parsing.md#outcomes) for skipped files.

## Parallel batch operations {#parallel}

Parsing and batch operations default to `n_jobs=-1` for automatic parallelism. Here we set a limit of two workers.

```python
normal = batch.filter_state("normal", n_jobs=2)
normal_rows = normal.to_summary_df(
    frame=-1, brief=False, flatten_columns=True, n_jobs=2
)
normal_rows.to_csv("normal.csv", index=False)
print(len(batch), len(normal_rows))
```

??? example "Input and normally terminated file counts"

    ```text
    8 7
    ```

Automatic parallelism (`n_jobs <= 0`) limits the worker count to the files in the operation.
For one file, filtering, summaries, and conversions run in the calling process, including custom
callbacks. A multi-frame file still counts as one file task. Topology prewarming distributes work
by frame and can process several frames in parallel.

Parsing and general batch operations use at most `effective_max_jobs` workers. Frame summaries,
graph-dependent conversions, TS endpoint export, grouping, and `filter_custom` also respect the
MolGR limit of `max(1, floor(2 * available_cpu_count / 3))`. These caps apply to explicit positive
values too. Use `n_jobs=1` when diagnosing a parser or native-library failure. CLI parsing and
subsequent operations each default to `-1`.

When [filtering by frame](filtering.md#ts-frames), `filter_state(..., mode="frame")` schedules one
task per file. Parallel workers share memory and return the original frame objects, so coordinates
and grids stay in the calling process.

`filter_value` compares the final frame's charge or multiplicity with a finite number.
For example, `batch.filter_value("charge", "0")` selects the same files as
`batch.filter_value("charge", 0)`. The `format` target compares the filename extension
as text, including its leading dot.

For a custom per-file operation, use `parallel_execute` and return explicit values:

```python
def file_format(job):
    return job.filename, job.detected_format_id

rows = batch.parallel_execute(file_format, n_jobs=2, return_results=True)
for name, fmt in rows:
    print(name, fmt)
```

For the bundled sample, the result is:

??? example "Output"

    ```text
    OUTCAR vaspout
    cp2k_water.out cp2kout
    cu_ts.log g16log
    mn_complex_sp.log g16log
    psi4_water.out psi4out
    pyscf_water.out pyscfout
    water_mp2.out orcaout
    xtb_opt.out xtbout
    ```

## Full table output

[Notebook 02](../examples/02-batch-summary-filter-select.ipynb) reads the same files and uses
`display(summary)` to show all 70 columns. The notebook uses filenames in both the displayed table and its CSV files.
The Python example on this page keeps the full paths in `batch-final.csv`.

<!-- notebook-output: examples/02-batch-summary-filter-select.ipynb#batch-summary -->

## Final and all frames

```python
final_rows = batch.to_summary_df(frame=-1, n_jobs=1)
all_rows = batch.to_summary_df(frame="all", n_jobs=1)
selected_rows = batch.to_summary_df(frame=[0, -1], n_jobs=1)
print(final_rows.shape, all_rows.shape, selected_rows.shape)
```

??? example "Output"

    ```text
    (8, 24) (32, 24) (16, 24)
    ```

The default `on_missing_frame="skip"` omits unavailable indices. Frame summaries send only the
selected frames to workers and skip files with no matches. The order and repetitions in your
selection are preserved, so `[0, -1]` returns two rows for a one-frame file. Use
`on_missing_frame="error"` when a missing frame should fail the operation.

## Brief and full fields

```python
brief = batch.to_summary_df(brief=True, flatten_columns=True, n_jobs=1)
print(brief.shape, summary.shape)
print("Energy.total_energy.hartree" in summary.columns)
```

??? example "Table sizes and presence of the total energy column"

    ```text
    (8, 24) (8, 70)
    True
    ```

The full summary adds available `Energy.*`, `Thermal.*`, and `Vibration.*` columns.
With `capture_source_evidence=True`, the `Energy.observations` column keeps the source
records. Each record stores its value under `value (hartree)` so the unit survives
`to_json(orient="records")`.

## Flat and MultiIndex columns

```python
flat = batch.to_summary_df(flatten_columns=True, n_jobs=1)
print(flat["General.Charge"].tolist())

multi = batch.to_summary_df(flatten_columns=False, n_jobs=1)
print(multi[("General", "Charge", "")].tolist())
```

??? example "Output"

    ```text
    [0, 0, 0, 1, 0, 0, 0, 0]
    [0, 0, 0, 1, 0, 0, 0, 0]
    ```

Flat columns are easier for CSV, JSON, and general analysis. Keep MultiIndex columns when the
three-level group, field, and unit meaning matters.

## Group, sample, and preview

These operations keep the batch model and are useful before committing to a full export:

```python
from xml.etree import ElementTree

groups = batch.groupby(lambda job: job.detected_format_id, n_jobs=1)
print(len(groups), groups["g16log"].file_names)
sample = batch.sample(n=2, seed=1)
print(sample.file_names)
grid = groups["g16log"].draw_grid_image(useSVG=True, n_jobs=1)
print(type(grid).__name__, ElementTree.fromstring(grid).tag.rsplit("}", 1)[-1])
```

For the bundled sample, the textual output is:

??? example "Output"

    ```text
    7 ['cu_ts.log', 'mn_complex_sp.log']
    ['cu_ts.log', 'psi4_water.out']
    str svg
    ```

With `useSVG=True`, the default return value is an SVG string. The example reads the
root element so it works with or without an XML declaration. Set `useSVG=False` for
a raster image. In IPython the standard RDKit drawer respects `maxMols` even when
it exceeds the notebook preview's default limit of 50 molecules.
The CLI equivalents are `draw-grid-image --out structures.svg` and
`draw-grid-image --out structures.png`.
Both drawers accept `filename` and infer the output format from its extension.
An explicit `useSVG` must agree with that extension. For a raster grid,
`return_image=False` returns PNG bytes even when the file is saved as JPEG.
The grid cannot overwrite any input in the batch, even through a link or when
the preview shows only a subset. Grid images and CLI summaries replace existing
files only after encoding succeeds.

`copy_to()` and `move_to()` pass only paths to worker processes. Copies, including
those required for moves between filesystems, finish before the destination appears.
Before creating parent directories, MolOP checks whether the resulting path would
overwrite an input, including through `..`, a symbolic link or a hard link.
Slices, samples, filters, groups and `copy.copy(batch)` preserve explicit aliases.
Each batch owns its keys and shares the original file objects.
`batch.update(other_batch)` updates entries by key, replacing values for matching keys.
`left + right` keeps the first entry for each file path. If two files share an alias
or an alias matches another file's path, conflicting aliases revert to file paths.
After `move_to()`, all batches that share those objects update the path keys of
successfully moved files.
Explicit aliases stay unchanged. Files that failed to move retain their original paths.

`move_to()` adjusts relative symbolic links so they still point to the same file.
Select both the link and its target to move them together. If a destination name
in that group is already in use, the group stays in place. Check each returned
result for exceptions. Unrelated files may still move. Links outside the selection
are left untouched and can break if you move their target.

Paths containing a directory link followed by `..` follow the host filesystem's
rules. On POSIX, `link/../file.xyz` uses the parent of the linked directory.
Windows normally resolves `..` before following the link. For portable batches,
use the intended directory directly.

MolOP uses `rdkit-dof` by default. Pass `render_mode="publication"` and `hydrogen_mode="compact"`
to `draw_grid_image()` for smaller labels on all explicit hydrogens in this grid. The default
settings stay unchanged.
The grid uses the final frame's RDKit graph and preserves its conformer and atom order.
Supply `legends`, `highlightAtomLists` and `highlightBondLists` in batch order.
MolOP applies `maxMols` first, then skips files with no usable graph and the corresponding
labels and highlights. Indices refer to the graph, including any explicit hydrogen atoms.
Set `molopconfig.use_dof_effect_drawer = False` to use the standard RDKit drawer for grids.
To change the IPython display of RDKit molecules as well, call `molopconfig.set_dof_effect_drawer(False)`.

## Export JSON

```python
summary.to_json("summary.json", orient="records", indent=2)
print("summary.json")
```

??? example "Created file"

    ```text
    summary.json
    ```

## Large-batch guidance

- Start with 5-20 representative files and `n_jobs=1` to inspect fields.
- Increase `n_jobs` after confirming the format; disks and large files may limit scaling.
- Use `only_last_frame=True` only when optimization trajectories are unnecessary.
- Set `return_report=True` on `AutoParser` to [inspect failed inputs](parsing.md#outcomes).
- Group calculations by theory level before comparing `total_energy`.

## CLI equivalent

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  to-summary-df --full --flatten-columns --out cli-batch-final.csv
```

??? example "Created file"

    ```text
    cli-batch-final.csv
    ```

## Next steps

- [Filter and select](filtering.md)
- [Export energy and thermochemistry CSV](../tutorials/energy-csv.md)
- [Find fields by scientific property](../reference/model_fields.md)
- [CLI task recipes](cli-recipes.md)
