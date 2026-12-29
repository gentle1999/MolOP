# 5-minute start

Read eight outputs from Gaussian, ORCA, xTB, Psi4, PySCF, CP2K and VASP in one batch.
Summarize the energies, identify transition-state candidates and export structures to XYZ,
SDF or POSCAR based on the data in each file.

## Prepare

1. Install MolOP using the [installation guide](installation.md).
2. Download the [quickstart archive](../../assets/examples/quickstart.zip) and extract it into an empty directory.
3. In the directory containing `jobs/`, run `python quickstart.py` or start Python and run the blocks below in order.

The `jobs/` directory contains calculation outputs and log excerpts. You can read them without installing
the programs that produced them. See the [sample notes](../../assets/examples/SOURCE.txt) for sources.
The examples omit progress bars.

The archive also includes `python_api.py`, `cli.sh`, `concepts.py` and `substitution.py`
for the [Python API](python-api.md), [CLI](cli.md), [core concepts](concepts.md) and [substituent replacement](../guides/substituent-replacement.md).
The [workflows](../guides/index.md) use a trajectory, wavefunction and polyacetylene cell in `extras/`.

## Read files in different formats

`AutoParser` expands the glob and identifies each file. As you iterate over `batch`, each `job` represents
one file. `len(job)` gives its frame count and `job[-1]` selects its last frame.
The examples use `n_jobs=1` to run this small batch in a single process.

```python
from pathlib import Path

from rdkit import Chem

from molop import AutoParser


batch = AutoParser("jobs/*", n_jobs=1)
for job in batch:
    energies = getattr(job[-1], "energies", None)
    total = energies.total_energy if energies is not None else None
    value = f"{total.m_as('hartree'):.6f}" if total is not None else "-"
    print(job.filename, job.detected_format_id, len(job), value)
```

??? example "Filename, format, frame count and final energy in hartree"

    ```text
    OUTCAR vaspout 2 -0.707792
    cp2k_water.out cp2kout 1 -17.217682
    cu_ts.log g16log 13 -1614.783250
    mn_complex_sp.log g16log 1 -2182.472195
    psi4_water.out psi4out 6 -74.965901
    pyscf_water.out pyscfout 7 -74.965901
    water_mp2.out orcaout 1 -74.999375
    xtb_opt.out xtbout 1 -25.324457
    ```

The five `.out` files come from five different programs. The same field gives the energy in all five.
A dash marks a missing energy.
The systems and methods differ, so comparing total energies across the batch would be misleading.

## Summarize all frames

```python
summary = batch.to_summary_df(
    frame="all",
    brief=False,
    flatten_columns=True,
    n_jobs=1,
)
summary.to_csv("summary.csv", index=False)
print(summary.shape)
```

??? example "Output"

    ```text
    (32, 70)
    ```

`summary.csv` contains 32 rows, one per frame. `brief=False` includes additional fields such as
energies, vibrations and thermochemistry. Change `frame="all"` to `frame=-1` to keep only the last
frame of each file, giving eight rows for this sample.

## Filter by imaginary frequencies

Use `filter_state("no-img")` to select files with frequency results and no imaginary frequencies.
The per-frame summary already contains `Status.IsTS`. Use it to select transition-state candidates,
then look up their vibrational data by path and frame ID.

```python
no_imag = batch.filter_state("no-img", n_jobs=1)
print(no_imag.file_names)

ts_rows = summary.loc[
    summary["Status.IsTS"].eq(True), ["DiskStorage.FilePath", "General.FrameID"]
]
for path, frame_id in ts_rows.itertuples(index=False, name=None):
    frame = batch[path][frame_id]
    modes = frame.vibrations
    frequencies = modes.frequencies.m_as("cm^-1")
    print(frame.filename, frame_id, frequencies[modes.imaginary_idxs])
```

??? example "Frequency screening results (cm⁻¹)"

    ```text
    ['psi4_water.out', 'pyscf_water.out']
    cu_ts.log 12 [-246.2736]
    ```

The two water calculations have no imaginary frequencies. Frame 12 of `cu_ts.log` has one at
−246.2736 cm⁻¹. Check the displacement and reaction path before assigning a transition state. See [transition-state analysis](../tutorials/transition-states.md).

## Group, check and export the structures

Use `&` to keep the files named in the candidate rows and `-` to select the remaining files.
Save all frames of each candidate file in a multi-frame XYZ to inspect the optimization.
For the remaining files, use the last frame. Write structures with a cell to POSCAR and
molecules to SDF to keep bond orders.

```python
ts = batch & ts_rows["DiskStorage.FilePath"]
others = batch - ts
groups = others.groupby(
    lambda job: "poscar" if getattr(job[-1], "periodic_cell", None) else "sdf",
    n_jobs=1,
)
if ts:
    groups["xyz"] = ts

for fmt, files in groups.items():
    frames = "all" if fmt == "xyz" else -1
    plan = files.check_export(fmt, frame=frames, output_dir="structures", n_jobs=1)
    if not plan.ok:
        for item in plan.failures:
            print(item.file_path, item.failure.message)
        continue
    outputs = files.format_transform(plan, write_to_disk=True)
    print(fmt, len(outputs))
```

??? example "Output format and file count"

    ```text
    poscar 2
    sdf 5
    xyz 1
    ```

`check_export` checks the data and paths for each group. `format_transform` reuses the plan to write
the files to `structures/`. `OUTCAR.poscar` and `cp2k_water.poscar` retain the lattice vectors.
POSCAR assumes three-dimensional periodicity. Check the boundary conditions before using it for your own systems.
Open `cu_ts.xyz` in a molecular viewer to play the 13 frames from the log.

## Read the SDF files back and check the dative bonds

Read the output directory and select SDF files by their detected format. Use `rdmol` to count
the dative bonds in each RDKit molecular graph.

```python
restored = AutoParser("structures/*", n_jobs=1)
molecules = restored.filter_by_codec_id("sdf", n_jobs=1)
for job in molecules:
    frame = job[0]
    bonds = frame.rdmol.GetBonds()
    dative = sum(b.GetBondType() == Chem.BondType.DATIVE for b in bonds)
    print(job.filename, frame.formula, len(frame.atoms), len(bonds), dative)
```

??? example "Filename, formula, atom count, bond count and dative bond count"

    ```text
    mn_complex_sp.sdf C12H15MnO3P+ 32 36 8
    psi4_water.sdf H2O 3 2 0
    pyscf_water.sdf H2O 3 2 0
    water_mp2.sdf H2O 3 2 0
    xtb_opt.sdf C5H4N3O 13 14 0
    ```

    ![Coordinates, distance-based connectivity and the MolGR graph of the manganese complex](../../assets/examples/mn_complex_graph_reconstruction.svg)

    From left to right, the panels show the original coordinates, distance-based connectivity and
    the molecular graph written to the SDF. All three views include every hydrogen atom.

The manganese complex retains all 32 atoms, including 15 hydrogens. Eight of the 36 bonds are Mn–C
dative bonds. MolGR infers them from the coordinates, charge and spin multiplicity during
[graph reconstruction](../guides/structure-recovery.md).

To build derivatives from the same complex, [replace methyl groups on phosphorus with ethyl groups](../guides/substituent-replacement.md)
and compare the dative bonds before and after substitution.

## Prepare inputs for the next calculation

Use the two structures with no imaginary frequencies to prepare ORCA single-point inputs.
Pass the method, basis set and task in `keywords`.

```python
Path("inputs").mkdir(exist_ok=True)
inputs = no_imag.format_transform(
    "orcainp",
    keywords="B3LYP def2-SVP SP",
    output_dir="inputs",
    write_to_disk=True,
    n_jobs=1,
)
print(sorted(p.name for p in Path("inputs").glob("*.inp")))
```

??? example "Generated input files"

    ```text
    ['psi4_water.inp', 'pyscf_water.inp']
    ```

The inputs use the last frames of the Psi4 and PySCF calculations, respectively.
MolOP writes the files. Review the settings before running ORCA.

## Use your own files

Replace `jobs/*` with a path or glob. Use a separate output directory for each batch so that you
only read back files from the current run. Consult the [conversion matrix](../reference/conversion_matrix.md)
for the data and options each output format requires.

- [Python API first steps](python-api.md) shows how to read optional results.
- [Notebook 02](../examples/02-batch-summary-filter-select.ipynb) shows a full batch summary and how to filter it.
- [Convert and export](../guides/conversion.md) covers preflight reports, previews and batch output.
- [CLI first steps](cli.md) shows how to process calculation outputs from the command line.
