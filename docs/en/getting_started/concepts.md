# Core concepts

The [quickstart archive](../../assets/examples/quickstart.zip) contains eight files from seven programs
with 32 frames in total. Start Python in the directory containing `jobs/` and run these blocks in order.
You can also run `python concepts.py` in that directory.

## Batch, file and frame

```text
AutoParser("jobs/*")
└── batch
    ├── OUTCAR             → [0] [1]
    ├── cp2k_water.out     → [0]
    ├── cu_ts.log          → [0] [1] … [12]
    ├── mn_complex_sp.log  → [0]
    ├── psi4_water.out     → [0] [1] … [5]
    ├── pyscf_water.out    → [0] [1] … [6]
    ├── water_mp2.out      → [0]
    └── xtb_opt.out        → [0]
```

```python
from molop import AutoParser

batch = AutoParser("jobs/*", n_jobs=1)
job = batch["jobs/cu_ts.log"]
frame = job[-1]

print(len(batch), sum(len(item) for item in batch))
print(job.detected_format_id, len(job))
print(frame.frame_id, frame.coords.shape)
```

??? example "Output"

    ```text
    8 32
    g16log 13
    12 (46, 3)
    ```

- **Batch** holds the successfully parsed files. Look up a file by path or position. Filtering returns a new batch.
- **File** represents a source file. `cu_ts.log` has 13 frames and `mn_complex_sp.log` has one.
- **Frame** holds a structure and its results at one step. Each row of `frame.coords` gives three coordinates for one atom.

`[-1]` selects the last retained frame. A calculation may contain multiple stages. For example,
`psi4_water.out` runs an optimization followed by a frequency calculation. Inspect `job.calculation.stages`
to choose the right frame. `AutoFileParser(path)` returns a file directly. To inspect files missing from
a batch, use `AutoParser(..., return_report=True)` and read the [parse report](../guides/parsing.md#outcomes).

## File extensions and formats

MolOP uses filenames and content to identify formats. You can select files by suffix or detected format.

```python
outputs = batch.filter_value("format", ".out", n_jobs=1)
gaussian = batch.filter_by_codec_id("g16log", n_jobs=1)
print([item.detected_format_id for item in outputs])
print(gaussian.file_names)
```

??? example "Output"

    ```text
    ['cp2kout', 'psi4out', 'pyscfout', 'orcaout', 'xtbout']
    ['cu_ts.log', 'mn_complex_sp.log']
    ```

Here, `.out` covers five formats. Pass `parser_detection` when all inputs in a selection have a known
format. The [format overview](../reference/format_support.md) lists the fields each reader can extract.

## Optional results and missing values

```python
for item in batch:
    modes = item[-1].vibrations
    if modes is not None:
        print(item.filename, modes.num_imaginary)
```

??? example "Final frames with frequency data"

    ```text
    cu_ts.log 1
    psi4_water.out 0
    pyscf_water.out 0
    ```

Three final frames have frequency data. A count of `0` means no imaginary frequencies were found.
For the other five final frames, `vibrations` is `None`. Check energies, orbitals and populations
independently. See [Read calculation results](../guides/results.md).

## Molecular graphs and periodic structures

The manganese log provides coordinates. Accessing `rdmol` can trigger MolGR reconstruction.
When the source already supplies a graph, MolOP can reuse it. A frame with a cell and coordinates
also provides a separate `periodic_structure` snapshot.

```python
complex_frame = batch["jobs/mn_complex_sp.log"][-1]
mol = complex_frame.rdmol
if mol is not None:
    print(mol.GetNumAtoms(), mol.GetNumBonds())
    print(complex_frame.topology_reconstruction_status)

for item in batch:
    cell = getattr(item[-1], "periodic_cell", None)
    if cell is not None:
        print(item.filename, round(cell.volume.m_as("angstrom**3"), 1))
```

??? example "Graph and cell volumes in Å³"

    ```text
    32 36
    succeeded
    OUTCAR 82.0
    cp2k_water.out 504.0
    ```

If reconstruction fails, `rdmol` may be `None`. The status `suspicious_fallback` calls for review.
One cell of a [periodic structure](../reference/periodic.md) may contain only part of a molecule.
Cross-cell bonds in `periodic_topology` include the cell offset of the target atom.

## Summaries and format conversion

`batch.to_summary_df()` selects the last frame of each file by default, giving eight rows.
`frame="all"` gives 32 rows. During conversion, the [target writer](../reference/conversion_matrix.md)
checks the selected frames and supplied options. Both frames below have coordinates. Only one
has the cell needed for POSCAR.

```python
for name in ("jobs/OUTCAR", "jobs/mn_complex_sp.log"):
    plan = batch[name][-1].check_export("poscar")
    print(name, plan.ok, plan.missing)
```

??? example "Preflight results"

    ```text
    jobs/OUTCAR True ()
    jobs/mn_complex_sp.log False ('cell',)
    ```

`check_export` runs preflight only. Pass a successful plan to `format_transform(plan)` on the same
frame to [reuse the result](../guides/conversion.md#reuse). Calling `format_transform("poscar")`
directly performs preflight and rendering. Python returns the result in memory by default.
Pass `write_to_disk=True` to save it.

## Next steps

- [Python API first steps](python-api.md)
- [CLI first steps](cli.md)
- [Workflow overview](../guides/index.md)
