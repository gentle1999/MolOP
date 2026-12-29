# Convert and export

Extract the [quickstart archive](../../assets/examples/quickstart.zip) and work from the directory containing `jobs/`.
Export the final geometry of all eight jobs as XYZ, then check which ones can also supply a POSCAR.

Each writer checks the selected frame's data and any arguments you supply.
Two files of the same format can therefore support different outputs.

Choose an output format and mode in the [format conversion matrix](../reference/conversion_matrix.md)
to check required fields, optional fields and arguments you can supply at export.

## Preview without writing

```python
from pathlib import Path

from molop import AutoMemoryParser, AutoParser

batch = AutoParser("jobs/*", n_jobs=1)
rendered = batch.format_transform("xyz", frame=-1, write_to_disk=False, n_jobs=1)
xtb_path = batch["jobs/xtb_opt.out"].file_path
print(len(rendered))
print(rendered[xtb_path].splitlines()[:2])
```

??? example "Output"

    ```text
    8
    ['13', 'comment charge 0 multiplicity 2']
    ```

The batch result maps each absolute source path to its rendered value.
A single frame or file returns the value directly. For XYZ this is text. For a VASP
input directory it is a `FileBundle` keyed by filename, with text files stored as
`str` and optional POTCAR data as `bytes`. `write_to_disk=False` creates no file.
In Python, pass boolean values to `write_to_disk`, `embed_in_one_file`,
`return_report` and the orbital writer's `occupied_only` option. The string
`"False"` raises an error.

## Check for missing fields and information loss

POSCAR requires a cell. Run `check_export` on the batch to list the files that passed and inspect the first failure.

```python
poscar = batch.check_export("poscar", n_jobs=1)
print(len(poscar.outcomes), len(poscar.failures))
print([Path(item.file_path).name for item in poscar.outcomes if item.ok])
print(poscar.failures[0].missing)
```

??? example "Output"

    ```text
    8 6
    ['OUTCAR', 'cp2k_water.out']
    ('cell',)
    ```

Both the VASP and CP2K final frames have a cell. The other six files can still supply XYZ.
For WFN the writer checks for a basis, orbital coefficients and occupations. Orbital energies alone are insufficient.

- Use `check_export` to check input fields and options and plan the conversion.
  This step skips graph reconstruction, wavefunction sampling, rendering and file creation.
  Pass `file_path`, `output_dir`
  or `write_to_disk=True` to check for conflicting paths, nonregular or unwritable
  output files and inaccessible staging directories.
- For both text and diagnostics, pass `return_report=True` directly to render once.
  A frame or file returns one outcome with its result in `item.value`. A batch report
  includes only successful conversions in `outputs`.
- `item.failure.hint` can suggest how to supply missing data, such as reading matching
  companions with `sidecars=True`. Warnings about lost data or zero placeholders list the
  affected fields in `item.warnings[i].fields`. Warnings leave `item.ok` unchanged.

Use `item.missing` to identify what the target needs.

| Missing fields | What to check |
| --- | --- |
| `atoms`, `coords` | The log may print just an element table or filename. Use `AutoFileParser(path, sidecars=True)` with geometry from the same calculation. |
| `graph` | Read `item.failure.hint` and `frame.topology_reconstruction_diagnostics`. Check coordinates, charge, spin and whether one cell contains a complete molecule. |
| `cell`, `pbc` | POSCAR and XDATCAR need three lattice vectors. Supply a known `cell=PeriodicCell(...)`. For an isolated CP2K Quickstep job, supply a box and `pbc=(False, False, False)`. |
| `wavefunction.*` | Orbital export requires a basis, coefficients and occupations. Load a matching wavefunction file for a log with just energy levels. For geometry alone, use `format_transform("molden", structure_only=True)`. |
| `incar`, `kpoints` | Pass `incar=` and `kpoints=` for a VASP input directory. With `KSPACING` in INCAR, omit `kpoints=`. |
| `grid` | The default Cube writer needs samples, an origin and grid steps. Pass `grid=ScalarGrid(...)` or [sample a density](../reference/formats/cube.md#sampling) with `field="electron_density"` from a Gaussian basis, coefficients and occupations. |

## Check, preview and write a batch {#reuse}

Calling `batch.format_transform("xyz")` runs preflight once on the current frames and
options, then converts the eligible inputs. Call `check_export` explicitly to inspect
missing fields before deciding to proceed, or to reuse a preview for writing.

`check.ok` means that the inputs passed preflight. Graph reconstruction can still fail
and sampling can overflow during execution. This example generates all XYZ records in
memory and writes to `converted-xyz` only if every conversion succeeds.

```python
check = batch.check_export("xyz", output_dir="converted-xyz", frame=-1, n_jobs=1)
preview = batch.format_transform(check, return_report=True) if check.ok else check
if preview.ok:
    report = batch.format_transform(check, write_to_disk=True, return_report=True)
    print(report.outcomes[0].status, len(report.outputs))
else:
    for item in preview.failures:
        print(item.file_path, item.failure.message)
```

??? example "Write status and file count"

    ```text
    written 8
    ```

The directory now contains eight files, including `converted-xyz/OUTCAR.xyz` and `converted-xyz/xtb_opt.xyz`.

For a frame or file, use `file_path` in place of `output_dir`. Pass the **original check**
back to the same object. The first `format_transform(check)` computes and renders the
output. When inputs stay the same, further previews and writes reuse the result without repeating input validation,
graph reconstruction or grid sampling. To skip the preview, call
`format_transform(check, write_to_disk=True)` first.

For large grids and long trajectories, remember that `check` holds references to the inputs the
writer needs and caches the rendered result after execution. Both `preview` and `report` keep
output data even after writing to disk. If you only need counts or paths, return those from a
function that processes one batch at a time so the batch, plan and reports can go out of scope.
For file-by-file processing, [stream the inputs](parsing.md#outcomes) to keep fewer files in memory.

MolOP checks the filesystem again before writing. A new, modified or replaced target
file causes the write to fail. When writing a batch of XYZ files directly by format name,
`output_dir` must already exist. Output names preserve the source stem and replace the final suffix.
MolOP raises `FileExistsError` before writing if an output would overwrite an input or if
several outputs target the same file. Use another directory for same-format conversions.
Export identically named inputs from different directories in separate batches to distinct
destinations. Existing files at other output paths can still be replaced.

## Reuse a plan after editing data {#refresh}

The plan keeps references to the source data. By default MolOP tracks changes to
fields the writer uses for output or diagnostics.
For example, consider these edits to a single calculation frame between two calls to
`format_transform(check)` for ordinary XYZ output.

| Edit to the same frame | What happens on the next call |
| --- | --- |
| Change the calculation `method` | Reuse the result. XYZ uses the geometry and associated comment information. |
| Replace an existing `forces` array | Reuse the result. The warning about omitted forces is independent of the values. |
| Set an existing `forces` field to `None` | Repeat preflight to remove the warning about forces. The output text can stay the same. |
| Edit positions in `coords` | Repeat preflight and render the new coordinates. |

A batch rechecks only selected frames whose dependencies changed. When combining frames,
the writer also verifies that they still fit in the same file. Both checking modes use the
same field selection. Even in strict mode, XYZ skips force and orbital coefficient arrays.

If other code edits shared memory through `np.asarray`, set `strict=True` **when creating
the plan**. Read the xTB geometry back from the XYZ preview and change the first atom's x coordinate through a shared view.

```python
import numpy as np

frame = AutoMemoryParser(rendered[xtb_path])[0]
strict_plan = frame.check_export("xyz", strict=True)
before = frame.format_transform(strict_plan)
np.asarray(frame.coords.m)[0, 0] += 2.0
after = frame.format_transform(strict_plan, return_report=True)
print(after.status, before != after.value)
```

??? example "Output"

    ```text
    rendered True
    ```

The original `strict_plan.ok` describes the initial preflight.
Read `after.ok` and `after.failure` for the current result. If an edit fails validation,
correct the data and reuse the same check. Create a new plan to change the selection,
target path or keyword arguments. See the [`check_export` contract](../developer/contracts/api.md#check_export)
for the cost of each checking mode.

## Select frames

MolOP follows the requested order. For example, `frame=[-1, 0]` writes the last frame first.
Separate files keep the original frame indices in their names. A combined file can contain
repeated selections. Multi-job exports use `--Link1--` for GJF and `$new_job` for ORCA.

```python
final_only = batch.format_transform("xyz", frame=-1, n_jobs=1)
all_in_one = batch.format_transform("xyz", frame="all", n_jobs=1)
one_per_frame = batch.format_transform(
    "xyz", frame="all", embed_in_one_file=False, n_jobs=1
)
ts_path = batch["jobs/cu_ts.log"].file_path
print(len(AutoMemoryParser(final_only[ts_path])))
print(len(AutoMemoryParser(all_in_one[ts_path])))
print(len(one_per_frame[ts_path]))
```

??? example "Output"

    ```text
    1
    13
    13
    ```

For `cu_ts.log` the final geometry gives one frame. Selecting all frames gives a single 13-frame XYZ trajectory by default, or 13 individual texts when split.

With `embed_in_one_file=False`, each source returns a list of texts or file bundles.
Batch results still use a mapping, so `one_per_frame[batch[0].file_path]` is the
list for the first input. Writing creates a separate output for each selected frame. Before writing the first file, MolOP checks every selected
frame from that source for empty or unencodable output. If a frame has no usable
graph, a combined SMILES or SDF export fails. To inspect individual results, use
`embed_in_one_file=False` and `write_to_disk=False`. The list keeps an empty string
at the position of each failed graph.

## Available targets

| Format ID | Typical use | Main information level |
| --- | --- | --- |
| `xyz` | Coordinates and visualization | Elements, coordinates, charge/multiplicity comment |
| [`sdf`](../reference/formats/sdf.md) | Molecular graph and property exchange | Atoms, bonds and available coordinates or SD properties |
| [`smi`](../reference/formats/smi.md) | SMILES datasets | Keeps explicit hydrogen atoms by default and omits 3D coordinates. Use `keep_hydrogens=False` for compact output |
| `gjf` | Next Gaussian input | Coordinates, charge/multiplicity, route/link0 |
| `orcainp` | Next ORCA input | Coordinates, keywords, resources, `%block` data |
| `qcheminp` | Next Q-Chem input | Coordinates, `rem` keywords and additional `sections` |
| `psi4inp` | Next Psi4 input | Coordinates, `options` and Psithon calls |
| [`cp2kinp`](../reference/formats/cp2kinp.md) | CP2K job or geometry template | Positions, box, boundary conditions and settings for a new Quickstep job. A geometry template can omit the box. |
| [`poscar`](../reference/formats/poscar.md) | VASP structure | Cell, coordinates and selective dynamics |
| [`incar`](../reference/formats/incar.md) | VASP controls | `incar` mapping or text, no geometry required |
| [`kpoints`](../reference/formats/kpoints.md) | VASP sampling | `kpoints` mesh, points or text, no geometry required |
| [`vaspinp`](../reference/formats/vaspinp.md) | VASP input directory | POSCAR, INCAR, KPOINTS or `KSPACING`, optional local POTCAR |
| [`xdatcar`](../reference/formats/xdatcar.md) | VASP trajectory | Cell and positions per frame |
| [`molden`](../reference/formats/molden.md) | Orbital, vibration or structure visualization | Wavefunction, normal modes or explicitly requested geometry |
| [`wfn`](../reference/formats/wfn.md) | Wavefunction analysis | Cartesian Gaussian primitives and expanded MO coefficients |
| [`cube`](../reference/formats/cube.md) | Real-space fields | Existing grid or samples calculated from a wavefunction |
| [`cml`](../reference/formats/cml.md) | XML chemical structure exchange | Molecular graph, hydrogen counts, supported stereochemistry and optional coordinates |
| `fakeg` | Gaussian-like text | Compatibility display, not an original Gaussian output |

See the [format overview](../reference/format_support.md) for exact reader and writer status.

## Export a wavefunction

The archive includes `extras/ion.fchk` with full orbital data. The command below exports only occupied orbitals.

With a complete basis, MO coefficients and occupations, use `frame.format_transform("molden")`
or `frame.format_transform("wfn")` to get the text. Both keep all available orbitals by default.
Each file holds one wavefunction. For multiple frames, pass `frame="all", embed_in_one_file=False`.
Writers protect the input and loaded companions. If a destination matches an input,
choose another `file_path` or specify `output_dir` for a batch.

```bash
molop -q --max-jobs 1 parse extras/ion.fchk \
  format-transform --format wfn --occupied-only --output-dir orbitals
```

??? example "Generated file"

    ```text
    orbitals/ion.wfn
    ```

## Generate next-step inputs

Prepare Gaussian, ORCA, [Q-Chem](../reference/formats/qcheminp.md) or
[Psi4](../reference/formats/psi4inp.md) input from the final geometry of the manganese complex. Specify `method`
and `basis_set` together to start a new job. The default `task` is `sp`.

```python
complex_frame = batch["jobs/mn_complex_sp.log"][-1]
for target in ("gjf", "orcainp", "qcheminp", "psi4inp"):
    text = complex_frame.format_transform(
        target, method="HF", basis_set="def2-SVP", task="opt+freq"
    )
    jobs = AutoMemoryParser(text)
    print(target, [t.task_type for f in jobs for t in f.task_requests])
```

??? example "Tasks after reading the generated input"

    ```text
    gjf ['opt', 'freq']
    orcainp ['opt', 'freq']
    qcheminp ['opt', 'freq']
    psi4inp ['opt', 'freq']
    ```

| `task` | Gaussian | ORCA | Q-Chem | Psi4 |
| --- | --- | --- | --- | --- |
| `sp` | `SP` | `SP` | `SP` | `energy` |
| `gradient` | `Force` | `EnGrad` | `FORCE` | `gradient` |
| `opt` | `Opt` | `Opt` | `OPT` | `optimize` |
| `freq` | `Freq` | `Freq` | `FREQ` | `frequency` |
| `opt+freq` | `Opt Freq` | `Opt Freq` | `OPT` → `@@@` → `FREQ` | `optimize` → `frequency` |

Gaussian and ORCA have different defaults for `B3LYP`. Select
[`B3LYP/G`](https://www.faccts.de/docs/orca/6.1/manual/contents/modelchemistries/DensityFunctionalTheory.html)
to use the Gaussian definition in ORCA. Choosing `B3LYP` uses the target's default
and produces a `method_variant` notice in `check_export`.

The shared settings also accept `HF`, `RHF`, `UHF`, `BLYP`, `BP86`, `PBE`, `PBE0`,
`M06`, `M06-2X` and `MP2`. Basis choices include `STO-3G`, `3-21G`, common `6-31G`
and `6-311G` variants, `def2-SVP` through `def2-QZVPP`, `cc-pV[D,T,Q]Z` and their
`aug-` variants. MolOP translates syntax. The target program determines which
methods, derivatives and elements are available.

A new job uses the frame geometry, charge and multiplicity. Set `charge` or
`multiplicity` to override them. Specify any keywords, checkpoints, resources,
solvation or constraints again. For native requests, use Gaussian
`route_section` or ORCA `keywords` in place of the common settings. Add Q-Chem
keywords and blocks with `rem` and `sections` or Psi4 settings with `options`.
After reading a multi-job input, use `frame="all"` to write the full sequence.
If dummy or ghost centers, point charges or
per-atom settings cannot be preserved across programs, `check_export()` asks
you to specify the geometry in the target program's syntax.

Prepare new inputs for converged molecular optimizations. Exclude structures with a cell
using `periodic_structure`, then supply Gaussian and ORCA keywords for the remaining Psi4 and xTB jobs.

```python
optimized = batch.filter_state("opt", n_jobs=1)
molecules = optimized.filter_custom(
    lambda job: getattr(job[-1], "periodic_structure", None) is None, n_jobs=1
)
print(molecules.file_names)
```

??? example "Selected files"

    ```text
    ['psi4_water.out', 'xtb_opt.out']
    ```

```python
Path("gaussian_inputs").mkdir(exist_ok=True)
molecules.format_transform(
    "gjf",
    output_dir="gaussian_inputs",
    write_to_disk=True,
    n_jobs=1,
    route_section="#p B3LYP/def2SVP opt",
    link0_commands={"nprocshared": "8"},
)

Path("orca_inputs").mkdir(exist_ok=True)
molecules.format_transform(
    "orcainp",
    output_dir="orca_inputs",
    write_to_disk=True,
    n_jobs=1,
    keywords="B3LYP def2-SVP Opt",
    maxcore=2000,
)
for directory in ("gaussian_inputs", "orca_inputs"):
    for path in sorted(Path(directory).iterdir()):
        print(path.as_posix())
```

??? example "Created files"

    ```text
    gaussian_inputs/psi4_water.gjf
    gaussian_inputs/xtb_opt.gjf
    orca_inputs/psi4_water.inp
    orca_inputs/xtb_opt.inp
    ```

See CLI completion or each format page for writer options.

## CLI

Select the transition state candidate and write all 13 frames to one XYZ trajectory.

```bash
molop -q --max-jobs 1 parse "jobs/*" filter-state --state ts \
  format-transform --format xyz --output-dir converted-trajectories --frame all
```

??? example "Created files"

    ```text
    converted-trajectories/cu_ts.xyz
    ```

## Information boundary

XYZ and SMILES omit most calculation results. In SDF, use `embed_populations=True`,
`embed_bond_orders=True` or `embed_nmr=True` with the RDKit writer to include selected data.
For a polymer, POSCAR and XDATCAR preserve geometry but omit cross-cell bonds.
Save [periodic structure JSON](../reference/periodic.md) to retain image shifts
and bond orders. For calculation fields, see [Model serialization](../reference/behavior/serialization.md).

## Next steps

- [Export structures and next-step inputs](../tutorials/export-inputs.md)
- [Structure recovery](structure-recovery.md)
- [Exact transform behavior](../reference/behavior/transforms.md)
