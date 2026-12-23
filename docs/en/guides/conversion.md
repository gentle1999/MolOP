# Convert and export

Render selected frames as text or write batches as structure files and next-step calculation inputs.

## Preview without writing

```python
from molop import AutoParser

batch = AutoParser("water_mp2.out", n_jobs=1)
rendered = batch.format_transform("xyz", frame=-1, write_to_disk=False)
print(rendered[batch[0].file_path])
```

??? example "Output"

    ```text
    3
    comment charge 0 multiplicity 1
    O               1.7849140000      1.2624220000      0.5119850000
    H               2.6482370000      1.0729290000      0.1316310000
    H               1.1831680000      1.2568160000     -0.2388350000
    ```

The result is `{absolute source path: rendered value}`. `write_to_disk=False` creates no file.

## Check for missing fields and information loss

The sample ORCA log has coordinates for XYZ. WFN also requires a basis,
orbital coefficients and occupations.

```python
check = batch.check_export("wfn")
for item in check.failures:
    print(", ".join(item.missing))

report = batch.format_transform("xyz", return_report=True)
print(report.outcomes[0].status, len(report.outputs))
```

??? example "Output"

    ```text
    wavefunction.basis, wavefunction.coefficients, wavefunction.occupations
    rendered 1
    ```

- For diagnostics alone, use `check_export`. It runs the target writer and discards
  the text without creating files or directories. Pass `file_path`, `output_dir`
  or `write_to_disk=True` to check planned destinations for conflicts.
- For both text and diagnostics, pass `return_report=True` directly to render once.
  A frame or file returns one outcome with text in `item.value`. A batch report
  includes only successful conversions in `outputs`.
- `item.failure.hint` can suggest how to supply missing data, such as reading matching
  companions with `sidecars=True`. Each entry in `item.warnings` lists known omissions
  or zero placeholders in `fields`. Warnings leave `item.ok` unchanged.

## Write a batch

```python
from pathlib import Path

Path("structures").mkdir(exist_ok=True)
batch.format_transform(
    "xyz",
    output_dir="structures",
    frame=-1,
    write_to_disk=True,
)
```

??? example "Created files"

    ```text
    structures/
      water_mp2.xyz
    ```

`output_dir` must already exist. Output names preserve the source stem and replace the final suffix.
MolOP raises `FileExistsError` before writing if an output would overwrite an input or if
several outputs target the same file. Use another directory for same-format conversions.
Export identically named inputs from different directories in separate batches to distinct
destinations. Existing files at other output paths can still be replaced.

## Select frames

MolOP follows the requested order. For example, `frame=[-1, 0]` writes the last frame first.
Separate files keep the original frame indices in their names. A combined file can contain
repeated selections. Multi-job exports use `--Link1--` for GJF and `$new_job` for ORCA.

```python
final_only = batch.format_transform("xyz", frame=-1)
all_in_one = batch.format_transform("xyz", frame="all", embed_in_one_file=True)
one_per_frame = batch.format_transform("xyz", frame="all", embed_in_one_file=False)
print(len(final_only), len(all_in_one), len(one_per_frame))
```

??? example "Output"

    ```text
    1 1 1
    ```

`embed_in_one_file=False` returns a list of strings. When writing, the writer produces multiple
frame-specific files. Before writing the first file, MolOP checks every selected
frame from that source for empty or unencodable output. If a frame has no usable
graph, a combined SMILES or SDF export fails. To inspect individual results, use
`embed_in_one_file=False` and `write_to_disk=False`. The list keeps an empty string
at the position of each failed graph.

## Available targets

| Format ID | Typical use | Main information level |
| --- | --- | --- |
| `xyz` | Coordinates and visualization | Elements, coordinates, charge/multiplicity comment |
| `sdf` | Molecular graph and property exchange | Atoms, bonds, coordinates |
| `smi` | SMILES datasets | Molecular graph, no 3D coordinates |
| `gjf` | Next Gaussian input | Coordinates, charge/multiplicity, route/link0 |
| `orcainp` | Next ORCA input | Coordinates, keywords, resources, `%block` data |
| `qcheminp` | Next Q-Chem input | Coordinates, `rem` keywords and additional `sections` |
| `psi4inp` | Next Psi4 input | Coordinates, `options` and Psithon calls |
| [`molden`](../reference/formats/molden.md) | Orbital visualization | Coordinates, Gaussian basis, MO coefficients, spin and occupations |
| [`wfn`](../reference/formats/wfn.md) | Wavefunction analysis | Cartesian Gaussian primitives and expanded MO coefficients |
| [`cube`](../reference/formats/cube.md) | Real-space fields | Geometry, grid vectors and samples in one or more channels |
| `cml` | XML chemical structure exchange | Molecular graph and coordinates |
| `fakeg` | Gaussian-like text | Compatibility display, not an original Gaussian output |

See the [format overview](../reference/format_support.md) for exact reader and writer status.

## Export a wavefunction

With a complete basis, MO coefficients and occupations, use `frame.format_transform("molden")`
or `frame.format_transform("wfn")` to get the text. Both keep all available orbitals by default.
Each file holds one wavefunction. For multiple frames, pass `frame="all", embed_in_one_file=False`.
Writers protect the input and loaded companions. If a destination matches an input,
choose another `file_path` or specify `output_dir` for a batch.

```bash
molop parse ion.fchk format-transform --format wfn --occupied-only --output-dir orbitals
```

??? example "Generated file"

    ```text
    orbitals/ion.wfn
    ```

## Generate next-step inputs

Prepare Gaussian, ORCA, [Q-Chem](../reference/formats/qcheminp.md) or
[Psi4](../reference/formats/psi4inp.md) input from one geometry. Specify `method`
and `basis_set` together to start a new job. The default `task` is `sp`.

```python
from molop import AutoMemoryParser

frame = AutoMemoryParser("2\nhydrogen\nH 0 0 0\nH 0 0 0.74\n")[0]
for target in ("gjf", "orcainp", "qcheminp", "psi4inp"):
    text = frame.format_transform(target, method="HF", basis_set="def2-SVP", task="opt+freq")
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

```python
from pathlib import Path

Path("gaussian_inputs").mkdir(exist_ok=True)
batch.format_transform(
    "gjf",
    output_dir="gaussian_inputs",
    write_to_disk=True,
    route_section="#p B3LYP/6-31G(d) opt",
    link0_commands={"nprocshared": "8"},
)
```

```python
Path("orca_inputs").mkdir(exist_ok=True)
batch.format_transform(
    "orcainp",
    output_dir="orca_inputs",
    write_to_disk=True,
    keywords="B3LYP def2-SVP Opt",
    maxcore=2000,
)
print("gaussian_inputs/water_mp2.gjf")
print("orca_inputs/water_mp2.inp")
```

??? example "Created files"

    ```text
    gaussian_inputs/water_mp2.gjf
    orca_inputs/water_mp2.inp
    ```

Writer-specific options vary by format. Use CLI completion or the individual format page.

## CLI

```bash
mkdir -p structures
molop -q parse "results/*.out" \
  format-transform --format xyz --output-dir structures --frame -1
```

??? example "Created file"

    ```text
    structures/water_mp2.xyz
    ```

## Information boundary

XYZ and SMILES cannot carry full energy, thermochemistry, vibration, or NMR containers. SDF can
embed selected atom-level QM properties, but ordinary `format_transform("sdf")` is not a lossless
serialization of every calculation result. Use model serialization for complete data exchange.

## Next steps

- [Export structures and next-step inputs](../tutorials/export-inputs.md)
- [Structure recovery](structure-recovery.md)
- [Exact transform behavior](../reference/behavior/transforms.md)
