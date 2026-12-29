# CP2K input

<!-- format-support:cp2kinp -->

Use `AutoFileParser("water.inp")` to read a CP2K input deck or a text restart file with explicit atomic positions. The format `cp2kinp` recognizes `.inp`, `.in`, `.cp2k`, `.cp2kinp` and `.restart`. Each top-level `&FORCE_EVAL` becomes one frame and shares the settings in `&GLOBAL`.

For computed energies and forces, see [CP2K Quickstep output](cp2kout.md).

## Convert fractional coordinates

<!-- feature-area:Cell and coordinates -->

In this input excerpt, the helium atom lies a quarter of the way along **a** and halfway along **b**. The first two directions are periodic.

```python
from molop import AutoTextParser

source = """&GLOBAL
  PROJECT slab
  RUN_TYPE ENERGY
&END GLOBAL
&FORCE_EVAL
  &SUBSYS
    &CELL
      ABC 4 6 8
      PERIODIC XY
    &END CELL
    &COORD
      SCALED
      He 1/4 1/2 0
    &END COORD
  &END SUBSYS
&END FORCE_EVAL
"""
frame = AutoTextParser(source)[0]
print(frame.project_name, frame.task_requests[0].task_type)
print(frame.coords.m_as("angstrom")[0].tolist())
print(frame.pbc)
```

??? example "Example output"

    ```text
    slab sp
    [1.0, 3.0, 0.0]
    (True, True, False)
    ```

`cell` stores the three lattice vectors as rows in Å. `SCALED` requires a complete cell. For Cartesian positions, the default `UNIT` is angstrom. With no `&CELL`, both `cell` and `pbc` are `None`. The reader uses the original unit cell to convert scaled positions before applying `&CELL / MULTIPLE_UNIT_CELL` to the box.

Separate a keyword from its value with whitespace or an equals sign. `ABC=7,8,9`
and `ABC 7 8 9` specify the same cell. `PERIODIC=XY` enables periodicity along
the first two lattice vectors. Quote strings that contain commas or equals signs,
as in `PROJECT "water=1"`. In `&COORD`, separate the atom label and coordinates
with spaces, as in `O 0 0 0.1`.

Supply an expanded input with positions in `&SUBSYS / &COORD`. The reader rejects preprocessor directives, unresolved variables, coordinates or cells that require external files, `&EXT_RESTART`, atom replication in `&TOPOLOGY`, ghost atoms and floating basis centers. It reads positions as specified, before any simulation-time transformations.

Some text restarts retain a reference to the original XYZ file in `&TOPOLOGY`. If `COORD_FILE_FORMAT` is `XYZ` and `NUMBER_OF_ATOMS` matches the number of atoms in `&COORD`, MolOP reads the inline positions and removes the old XYZ reference on export. The reader never opens the external coordinate file.

## Inspect calculation settings

<!-- feature-area:Calculation settings -->

`frame.run_type` records the CP2K request. For example, `ENERGY_FORCE` maps to a gradient task and `GEO_OPT` to an optimization. `frame.kind_labels` retains the original label of each atom. Use `frame.model_chemistry.basis_sets` for basis sets and pseudopotentials assigned by kind. Each assignment lists zero-based atom indices. The reader records library names without opening the files.

## Rewrite an input or start a new calculation

<!-- feature-area:Periodic structure export -->

Use `frame.check_export("cp2kinp")` to check what you can reuse. If the frame has
elements, positions and saved `cp2k_sections` with a `&FORCE_EVAL` section,
`frame.format_transform("cp2kinp")` can reuse the calculation settings without a
new functional, basis set or potential. The writer updates the geometry and retains
controls such as `&SCF`, `&MGRID` and `&KIND`. It reformats the text and omits comments.
An input without a cell can be rewritten without adding one.

Reading with `only_extract_structure=True` skips the calculation settings.
Use `job.format_transform("cp2kinp", frame="all")` to combine all `&FORCE_EVAL` sections
that share global settings. Use `embed_in_one_file=False` for independent jobs.

Without saved sections, a new Quickstep input needs elements, positions, a cell and
periodic axes. Pass `method`, `basis_set` and `potential` to the writer. This example assigns pseudopotentials
by element and reads the input back to check the settings.

```python
from molop import AutoTextParser, PeriodicCell, PeriodicStructure

water = PeriodicStructure(
    cell=PeriodicCell.from_parameters(lengths=[10, 10, 10]),
    atoms=["O", "H", "H"],
    coords=[[5, 5, 5], [5, 5.75, 4.43], [5, 4.25, 4.43]],
)
text = water.format_transform(
    "cp2kinp",
    project_name="water",
    method="PBE",
    basis_set="DZVP-MOLOPT-SR-GTH",
    potential={"O": "GTH-PBE-q6", "H": "GTH-PBE-q1"},
)
copy = AutoTextParser(text)[0]
print(copy.project_name, copy.run_type, copy.model_chemistry.functional)
print(copy.kind_labels, copy.pbc)
```

??? example "Example output"

    ```text
    water ENERGY_FORCE PBE
    ['O', 'H', 'H'] (True, True, True)
    ```

`method` accepts an [`&XC_FUNCTIONAL`](https://manual.cp2k.org/trunk/CP2K_INPUT/FORCE_EVAL/DFT/XC/XC_FUNCTIONAL.html)
shortcut. For hybrid functionals, review the system-specific parameters in `&HF`.
For `basis_set` and `potential`, provide a
single name or a mapping. A `KIND` label takes precedence over an element symbol.
New jobs default to `ENERGY_FORCE`, `BASIS_MOLOPT` and `GTH_POTENTIALS`. Override these
with `run_type`, `basis_set_file` and `potential_file`. Check the libraries available
in your CP2K installation.

A standalone structure defaults to charge zero and multiplicity 2 for an odd electron count
or 1 for an even count. If a frame explicitly sets `charge` or `multiplicity` to `None`,
supply the missing value at export.

For a cell with unknown periodicity, supply `pbc`, for example `pbc=(True, False, False)`.
If the frame has neither a cell nor periodic axes, passing just a 3×3 matrix as `cell=`
makes all three axes periodic. A `PeriodicCell` carries its own `pbc`. The writer uses explicit `A`, `B` and `C` vectors in Å
for the main cell. A `cell` override keeps the Cartesian positions fixed.
If the new lattice makes `SCALED` positions lose precision, the writer switches to
Cartesian positions in Å.

Use `water.format_transform("cp2kinp", structure_only=True)`
for a geometry template. Only elements and positions are required. Omit `method`,
`basis_set`, `potential`, `basis_set_file` and `potential_file` in this mode.
Complete the electronic settings before running the calculation.
For a cell with unknown periodicity, the template keeps the vectors, omits
`PERIODIC` and includes a comment. The [CP2K default](https://manual.cp2k.org/trunk/CP2K_INPUT/FORCE_EVAL/SUBSYS/CELL.html)
is `XYZ`, so reading the template makes all three axes periodic. The export report
flags `default_periodicity`. The source frame retains `pbc=None`.
Save image shifts and bond orders separately in [periodic structure JSON](../periodic.md).

## Start a nonperiodic molecular calculation

Quickstep can use GPW for an isolated molecule. The box defines the integration grid
and all three axes can be nonperiodic. Supply `cell` at export when starting from
plain XYZ. Keep the molecule away from the box boundaries and check convergence
with respect to box size. See [CP2K's isolated water example](https://manual.cp2k.org/trunk/getting-started/first-calculation.html).

```python
from molop import AutoMemoryParser, PeriodicCell

job = AutoMemoryParser("3\nwater\nO 6 6 6\nH 6 6.76 6.59\nH 6 5.24 6.59\n")
box = PeriodicCell.from_parameters(lengths=[12, 12, 12], pbc=(False, False, False))
text = job.format_transform(
    "cp2kinp",
    cell=box,
    method="PBE",
    basis_set="DZVP-MOLOPT-SR-GTH",
    potential={"O": "GTH-PBE-q6", "H": "GTH-PBE-q1"},
    run_type="ENERGY",
)
print(AutoMemoryParser(text)[0].pbc)
print([line.strip() for line in text.splitlines() if "PERIODIC" in line])
```

??? example "Boundary settings"

    ```text
    (False, False, False)
    ['PERIODIC NONE', 'PERIODIC NONE']
    ```

`&CELL` controls boundary conditions for neighbor lists and `&POISSON` controls
electrostatics separately. Both use `PERIODIC NONE` here. MolOP selects the
`ANALYTIC` solver for this new job. `pbc=None` means unknown. An isolated system
still needs a box size. See [CP2K periodicity settings](https://www.cp2k.org/periodicity/).

## Parsing basis

<!-- parsing-basis:start -->

See the [common data model](../data_model.md) for units and field definitions.

| Data | CP2K manual | Interpretation |
| --- | --- | --- |
| <!-- parsing-basis:Cell and coordinates -->Cell and coordinates | [CELL](https://manual.cp2k.org/trunk/CP2K_INPUT/FORCE_EVAL/SUBSYS/CELL.html), [COORD](https://manual.cp2k.org/trunk/CP2K_INPUT/FORCE_EVAL/SUBSYS/COORD.html), [input syntax](https://manual.cp2k.org/trunk/getting-started/first-calculation.html) | Use vectors A, B and C or lengths ABC with optional ALPHA_BETA_GAMMA angles. Multiply each fractional row by the cell matrix to obtain Cartesian coordinates. `PERIODIC` sets the three flags in `pbc`. |
| <!-- parsing-basis:Calculation settings -->Calculation settings | [GLOBAL](https://manual.cp2k.org/trunk/CP2K_INPUT/GLOBAL.html), [DFT](https://manual.cp2k.org/trunk/CP2K_INPUT/FORCE_EVAL/DFT.html), [KIND](https://manual.cp2k.org/trunk/CP2K_INPUT/FORCE_EVAL/SUBSYS/KIND.html) | Extract the project, task, charge, spin, method, XC functional and assignments by kind. Charge defaults to zero. For an omitted or zero multiplicity, use 1 for an even electron count and 2 for an odd count. |
| <!-- parsing-basis:Periodic structure export -->Periodic structure export | [KIND](https://manual.cp2k.org/trunk/CP2K_INPUT/FORCE_EVAL/SUBSYS/KIND.html), [POISSON](https://manual.cp2k.org/trunk/CP2K_INPUT/FORCE_EVAL/DFT/POISSON.html) | Write positions and kind labels in site order. For new partially periodic calculations, match the periodic axes in `&CELL` and `&POISSON`. |

<!-- parsing-basis:end -->
