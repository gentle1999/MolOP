# Create a VASP input directory

<!-- format-support:vaspinp -->

Use `format_transform("vaspinp", ...)` to prepare a VASP input directory.
Supply a `PeriodicStructure`, a frame with elements and positions, or a parsed file.
A file supplies its last frame by default. Pass `frame=0` to select the first one.
If the frame has no cell, supply a 3×3 lattice matrix in Å as `cell=`.

## 1. Inspect the structure and settings

This example creates a primitive cell of aluminium. The mesh illustrates the interface.
Check the sampling and energy cutoff for convergence before using the results.

```python
from molop import PeriodicCell, PeriodicStructure

al = PeriodicStructure(
    cell=PeriodicCell(
        vectors=[[0, 2.025, 2.025], [2.025, 0, 2.025], [2.025, 2.025, 0]],
        pbc=(True, True, True),
    ),
    atoms=[13],
    coords=[[0, 0, 0]],
)
settings = {"incar": {"SYSTEM": "Al", "NSW": 0}, "kpoints": (6, 6, 6)}
check = al.check_export("vaspinp", file_path="run-al", **settings)
print(check.ok, check.writer_modes, [w.code for w in check.warnings])
preview = al.format_transform(check, return_report=True)
print(sorted(preview.value))
print(preview.value["INCAR"], end="")
```

??? example "Example output"

    ```text
    True ('mesh',) ['missing_potcar']
    ['INCAR', 'KPOINTS', 'POSCAR']
    SYSTEM = Al
    NSW = 0
    ```

A true `check.ok` means that the inputs and paths passed preflight. `check.output_paths`
lists the planned files. Here `missing_potcar` reminds you to provide a local
POTCAR before running VASP.

The default result is a `FileBundle` keyed by filename. Text files contain `str` and POTCAR
contains `bytes`. The first `format_transform(check)` generates the files in memory. With `return_report=True`,
`preview.value` holds the files and `preview.warnings` holds any warnings.

### Keep the structure and settings in one frame

When adjusting a calculation, store `al` and `settings` from the example above in a
`VASPInputFileFrameMemory` and append it to a `VASPInputFileMemory`. Reusing the plan
after editing `ENCUT` triggers another check for the affected frame.

```python
from molop.io.logic.vasp.input.frame_models.VASPInputFileFrame import VASPInputFileFrameMemory
from molop.io.logic.vasp.input.models.VASPInputFile import VASPInputFileMemory

job = VASPInputFileMemory()
job.append(VASPInputFileFrameMemory(periodic_structure=al, **settings))
plan = job.check_export("vaspinp")
job[0].incar["ENCUT"] = 400
result = job.format_transform(plan, return_report=True)
print(result.value["INCAR"], end="")
```

??? example "Example output"

    ```text
    SYSTEM = Al
    NSW = 0
    ENCUT = 400
    ```

For controls or sampling alone, use an [INCAR frame](incar.md) or a [KPOINTS frame](kpoints.md).
Neither requires coordinates or a cell. You can also call `format_transform` on a frame from
any source and supply missing settings as arguments.

## 2. Supply potentials in POSCAR order

Preflight checks the local paths, read access and file metadata. The first execution reads
the datasets and verifies elements, order and record boundaries. Run a new check if a file
changes before that step. Writing after a successful preview reuses the same bytes.

Replace `"my-potentials"` with your local library. This example reads `my-potentials/Al/POTCAR`.
Run a fresh check with the new potential settings. With `require_potcar=True`, missing
potentials stop the export before any output is written.

```python
with_potentials = al.check_export(
    "vaspinp",
    file_path="run-al",
    potential_dir="my-potentials",
    require_potcar=True,
    **settings,
)
files = al.format_transform(with_potentials, write_to_disk=True)
print(sorted(files))
```

??? example "Example output"

    ```text
    ['INCAR', 'KPOINTS', 'POSCAR', 'POTCAR']
    ```

Choose one local source.

| Argument | How MolOP reads the data |
| --- | --- |
| `potcar="prepared/POTCAR"` | Checks that the combined file matches the species groups in POSCAR. |
| `potcar={"Al": "library/Al/POTCAR"}` | Maps each element to a file containing its dataset. |
| `potential_dir="my-potentials"` | Looks for `element/POTCAR`. Select a variant directory with `potentials={"Fe": "Fe_pv"}`. |

MolOP preserves atom order and groups consecutive atoms of the same element.
For example, `Fe Fe O Fe` gives the species sequence `Fe O Fe`.
[POTCAR](https://vasp.at/wiki/POTCAR) needs three datasets in that order.
MolOP checks element labels and dataset boundaries and preserves the original bytes.
Check the accuracy and physical suitability of the potentials for your calculation.

## 3. Check sampling and destinations

- Supply a nonempty [INCAR](incar.md) and either [KPOINTS](kpoints.md) or a positive
  `KSPACING` in INCAR. Explicit `incar=` and `kpoints=` arguments replace the corresponding
  values on the frame. MolOP never infers a new INCAR from partial OUTCAR or vasprun.xml settings.
- With `KSPACING`, MolOP ignores `frame.kpoints`, omits the KPOINTS file and rejects
  `kpoints=` and `kpoints_title=`. VASP gives an existing [KPOINTS](https://vasp.at/wiki/KPOINTS)
  file precedence.
- [POSCAR](poscar.md) keeps site order and selective dynamics flags.
  Set `coordinate_mode="cartesian"` for Cartesian positions. Check the vacuum spacing for low-dimensional structures.
  MolOP does not infer electron counts or magnetic moments from charge and spin multiplicity.
- Existing files are protected by default. `overwrite=True` allows replacement only of files in the new set.
  Use a clean directory if an old KPOINTS or POTCAR would affect the new calculation.
- For a frame or file, `file_path` is the calculation directory. With `frame="all", embed_in_one_file=False`,
  the original frame indices name the subdirectories, such as `000/` and `001/`. Batch exports use
  `output_dir` and create a `<source-stem>.vaspinp/` directory per input file.
  Each `check_export` outcome lists the individual paths in `output_paths`.

## Data sources and output conventions

<!-- parsing-basis:start -->

See the [MolOP data model](../data_model.md) and the VASP documentation for
[INCAR](https://vasp.at/wiki/INCAR), [KSPACING](https://vasp.at/wiki/KSPACING)
and [POTCAR](https://vasp.at/wiki/POTCAR).

| Content | Source | Output convention |
| --- | --- | --- |
| <!-- feature-area:VASP input directory --><!-- parsing-basis:VASP input directory -->Input directory | Elements, positions, cell, INCAR, sampling settings and optional local potentials | Each structure produces POSCAR and INCAR. Setting `KSPACING` omits KPOINTS. Local potentials follow the species order in POSCAR. |

<!-- parsing-basis:end -->
