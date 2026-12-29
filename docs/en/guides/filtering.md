# Filter and select

Extract the [quickstart archive](../../assets/examples/quickstart.zip) and run these examples on the
eight files in `jobs/`. By default, `filter_state` returns a new batch of whole files.
Pass `mode="frame"` to get a list of matching frames.

## Filter by status

```python
from molop import AutoParser

batch = AutoParser("jobs/*", n_jobs=1)
normal = batch.filter_state("normal", n_jobs=1)
optimized = normal.filter_state("opt", n_jobs=1)

print(len(batch), len(normal), len(optimized))
print(optimized.file_names)
```

??? example "Batch sizes and converged optimizations"

    ```text
    8 7 3
    ['OUTCAR', 'psi4_water.out', 'xtb_opt.out']
    ```

The default `mode="file"` keeps every frame of each selected file. For example, `psi4_water.out`
still has all six frames in `optimized`. To get the converged structures directly, filter the
original batch by frame.

```python
optimized_frames = batch.filter_state("opt", mode="frame", n_jobs=1)
for frame in optimized_frames:
    print(frame.filename, frame.frame_id)
```

??? example "Files and original IDs of converged frames"

    ```text
    OUTCAR 1
    psi4_water.out 4
    pyscf_water.out 5
    xtb_opt.out 0
    ```

Frame 5 of `pyscf_water.out` converged, but the job has no recorded termination status.
It only appears in the frame results. To also require normal job termination, call
`normal.filter_state("opt", mode="frame")`.

| State | File mode (default) | Frame mode |
| --- | --- | --- |
| `normal` | The job terminated normally and neither the file nor any selected frame reports failure | `is_normal` is true |
| `error` | The file or any selected frame reports SCF failure or abnormal termination | `is_error` is true |
| `opt` | The file matches `normal` and its `closest_optimized_frame` satisfies `is_optimized` | `is_optimized` is true |
| `ts` | At least one frame satisfies `is_TS` | The frame has exactly one imaginary mode and no explicit failure |
| `thermal` | At least one frame has thermochemistry | The frame has `thermal_informations` |
| `no-img` | At least one frame has frequencies and all frames with frequencies have zero imaginary modes | The frame has frequencies and zero imaginary modes |

`negate=True` inverts the selection at the chosen level. Frames with unknown status match
neither `normal` nor `error`, so negating `normal` includes them. Missing energy alone does
not indicate failure.

## Distinguish unknown status from failure

```python
not_normal = batch.filter_state("normal", negate=True, n_jobs=1)
failed = batch.filter_state("error", n_jobs=1)
print(not_normal.file_names)
print(failed.file_names)
print(batch["jobs/pyscf_water.out"].is_error)
```

??? example "Output"

    ```text
    ['pyscf_water.out']
    []
    None
    ```

The termination status of the PySCF file is unknown. It passes neither the `normal` nor the
`error` filter. Use `error` when counting failures to avoid including jobs with unknown status.

## Charge, multiplicity and format

```python
charged = batch.filter_value("charge", 0, compare="!=", n_jobs=1)
doublets = batch.filter_value("multiplicity", 2, n_jobs=1)
outputs = batch.filter_value("format", ".out", n_jobs=1)
xtb = outputs.filter_by_codec_id("xtbout", n_jobs=1)
print(charged.file_names, doublets.file_names)
print(len(outputs), xtb.file_names)
```

??? example "Output"

    ```text
    ['mn_complex_sp.log'] ['xtb_opt.out']
    5 ['xtb_opt.out']
    ```

`filter_value("format", ".out")` checks the suffix. `filter_by_codec_id` uses the detected format.
Charge and multiplicity comparisons use the last frame.

## Custom conditions

Find files whose last frame has both a cell and coordinates before exporting POSCAR.

```python
def has_cell_and_positions(job):
    return getattr(job[-1], "periodic_structure", None) is not None

periodic = batch.filter_custom(has_cell_and_positions, n_jobs=1)
print(periodic.file_names)
```

??? example "Output"

    ```text
    ['OUTCAR', 'cp2k_water.out']
    ```

## Locate candidate frames {#ts-frames}

One call to `filter_state` on the original batch collects every transition-state candidate,
including multiple matches in the same file.

```python
ts_frames = batch.filter_state("ts", mode="frame", n_jobs=1)
for frame in ts_frames:
    print(frame.filename, frame.frame_id, frame.vibrations.num_imaginary)
```

??? example "Filename, frame ID and imaginary frequency count"

    ```text
    cu_ts.log 12 1
    ```

Results follow batch order and then frame order within each file. An empty list `[]` means
no frames matched. The list holds the original frames, so edits also affect the batch.
The filter only sees frames retained during parsing. With `only_last_frame=True`, it can miss
candidates in the middle of a multistage job. Inspect the imaginary mode and endpoint
structures to assess whether a candidate matches the intended reaction.

If you already have a per-frame summary, [select rows by `Status.IsTS`](../tutorials/select-results.md).

## CLI equivalents

End the command chain with `filter-state --mode frame` to print each matching path and frame ID.
Text output separates the two columns with a tab. JSON records use `file_path` and `frame_id`.

```bash
molop -q --max-jobs 1 parse "jobs/*" --output-format json \
  filter-state --state ts --mode frame > candidate_frames.json
```

??? example "Created file"

    ```text
    candidate_frames.json
    ```

For the full trajectory of each candidate file, keep the default file mode and append a summary operation.

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  filter-state --state ts \
  to-summary-df --frame all --full --flatten-columns --out candidate_files_frames.csv
```

??? example "Created file"

    ```text
    candidate_files_frames.csv
    ```

This CSV contains every frame of the candidate files. Select the `Status.IsTS` rows as shown in the [frame export tutorial](../tutorials/select-results.md).

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  filter-by-codec --codec-id g16log \
  filter-value --target charge --value 0 \
  to-summary-df --out neutral_gaussian.csv
```

??? example "Created file"

    ```text
    neutral_gaussian.csv
    ```

## Note

A status can be `None`, meaning the source did not provide enough evidence. In strict scientific
selection, keep unknown separate from explicit `False` and inspect representative raw outputs.

## Next steps

- [Select optimized results and transition states](../tutorials/select-results.md)
- [Transition-state analysis](../tutorials/transition-states.md)
- [Convert and export](conversion.md)
- [CLI task recipes](cli-recipes.md)
