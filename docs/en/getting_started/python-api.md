# Python API first steps

Use the eight outputs in the [quickstart archive](../../assets/examples/quickstart.zip) to find converged
optimizations, compare optimization and final frames, and save the selected results to CSV.
Start Python in the directory containing `jobs/` and run the blocks in order.
If you completed the [5-minute start](quickstart.md), reuse the same directory.
You can also run `python python_api.py` in that directory.

## Load a batch from paths

`AutoParser` accepts paths, globs or a list containing both. The patterns below both match the five
`.out` files. MolOP deduplicates absolute paths, so each file appears once in the report.

```python
from molop import AutoParser

report = AutoParser(["jobs/*", "jobs/*.out"], return_report=True, n_jobs=1)
batch = report.batch
print(len(report.outcomes), len(batch), sum(len(job) for job in batch))
```

??? example "Outcomes, successful files and total frames"

    ```text
    8 8 32
    ```

Omit `return_report=True` to get the batch directly. If the batch contains fewer files than expected,
check the [parse report](../guides/parsing.md#outcomes) for paths and failure reasons.

## Look up a file by path and a frame by index

Select the VASP `OUTCAR` by path. Compare the first and last total energies of the same calculation,
then use Pint's `m_as` to express the change in eV.

```python
job = batch["jobs/OUTCAR"]
first, last = job[0], job[-1]
delta = last.energies.total_energy - first.energies.total_energy
print(job.detected_format_id, len(job), last.coords.shape)
print(round(delta.m_as("eV"), 3))
```

??? example "Output"

    ```text
    vaspout 2 (3, 3)
    -0.5
    ```

Both frames have three atoms. The final energy is 0.5 eV lower.
For other files, check that `frame.energies` and `frame.energies.total_energy` have values first.

## Inspect optional results

Read the imaginary frequency count and population schemes from each last frame.
Check the optional containers before accessing their fields.

```python
for job in batch:
    frame = job[-1]
    modes = frame.vibrations
    populations = frame.charge_spin_populations
    count = modes.num_imaginary if modes is not None else None
    names = populations.population_names if populations else []
    print(job.filename, count, names)
```

??? example "Filename, imaginary frequency count and population schemes"

    ```text
    OUTCAR None []
    cp2k_water.out None ['mulliken_charges', 'hirshfeld_charges']
    cu_ts.log 1 ['mulliken_charges', 'apt_charges']
    mn_complex_sp.log None ['mulliken_charges']
    psi4_water.out 0 []
    pyscf_water.out 0 ['meta_lowdin_charges']
    water_mp2.out None ['mulliken_charges', 'lowdin_charges']
    xtb_opt.out None ['mulliken_charges']
    ```

`None` means that the frame lacks frequency results. A count of `0` means that the calculation
reported frequencies and none were imaginary. The two Gaussian logs illustrate the difference between
a candidate with one imaginary frequency and a single-point calculation.

## Filter files and locate the optimization frames

```python
normal = batch.filter_state("normal", n_jobs=1)
optimized = normal.filter_state("opt", n_jobs=1)
print(len(batch), len(normal), len(optimized))
for job in optimized:
    best = job.closest_optimized_frame
    print(job.filename, best.frame_id, job[-1].frame_id)
```

??? example "Batch sizes, then optimization and final frame IDs"

    ```text
    8 7 3
    OUTCAR 1 1
    psi4_water.out 4 5
    xtb_opt.out 0 0
    ```

Each filter returns a new batch. The original still holds eight files. Psi4 finishes optimization at
frame 4 and records frequency results at frame 5. `filter_state("opt")` retains the whole file,
including the frames after optimization. To retrieve all converged frames directly,
[filter by frame](../guides/filtering.md) with `normal.filter_state("opt", mode="frame")`.

## Save the selection

Save every frame from the three selected files. Use `DiskStorage.FilePath` and `General.FrameID`
to locate the optimization frames from the previous step.

```python
table = optimized.to_summary_df(
    frame="all", brief=False, flatten_columns=True, n_jobs=1
)
table.to_csv("python-optimized.csv", index=False)
print(len(table))
```

??? example "Output"

    ```text
    9
    ```

`python-optimized.csv` contains two VASP frames, six Psi4 frames and one xTB frame.
[CLI first steps](cli.md) makes the same selection from the command line.

## Next steps

- [Core concepts](concepts.md)
- [Read calculation results](../guides/results.md)
- [Batch summaries](../guides/batch.md)
