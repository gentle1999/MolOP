# VASP POSCAR and CONTCAR

<!-- format-support:poscar -->

`AutoFileParser("POSCAR")[0]` reads one periodic structure. The format ID
`poscar` also covers `CONTCAR`, tagged names such as `POSCAR.relax`, `POSCAR-ss`,
`CONTCAR.1` or `CONTCAR-final`, and the extensions `.poscar`, `.contcar` and `.vasp`.
For trajectories, see [XDATCAR](xdatcar.md).

The example shows how a fractional position depends on the lattice. The second
lattice vector contributes to both Cartesian x and y.

```python
from molop import AutoTextParser

source = """Al
2
1 0 0
0.5 1 0
0 0 1
Al
1
Selective dynamics
Direct
0.5 0.5 0 T F T
"""
frame = AutoTextParser(source, parser_detection="poscar")[0]
print(frame.cell.m_as("angstrom")[1].tolist())
print(frame.coords.m_as("angstrom")[0].tolist())
print(frame.selective_dynamics[0])
```

??? example "Example output"

    ```text
    [1.0, 2.0, 0.0]
    [1.5, 1.0, 0.0]
    (True, False, True)
    ```

`coordinate_mode` records the original convention, `direct` or `cartesian`.
The three rows of `cell` are the lattice vectors in Å. The reader keeps positions
outside the primary cell and sets `pbc` to `(True, True, True)`.

When a VASP 4 file omits the species line, MolOP accepts a title containing only
the element list or a formula consistent with the counts. Otherwise, each position
needs an element label. If the species are unknown, add an element line in
`POTCAR` order before the counts. MolOP does not search for a neighboring `POTCAR`.

The geometry excludes velocities and predictor-corrector data. Charge and
multiplicity default to 0 and 1. Use `total_charge` and `total_multiplicity`
to override them.

## Write one configuration

To include INCAR, KPOINTS and local POTCAR data, see [Create a VASP input directory](vaspinp.md).

<!-- feature-area:Periodic structure export -->

Use `frame.format_transform("poscar", coordinate_mode="cartesian")` to get the text.
A standalone [PeriodicStructure](../periodic.md) supports the same call.
The writer needs elements, Cartesian positions and a cell. Supply or replace the
cell with `cell=` using a `PeriodicCell` or a 3×3 matrix whose rows are the lattice
vectors in Å. The Cartesian positions stay fixed. Use `title=` to set the first line.

If you omit `coordinate_mode`, the writer keeps the source convention when available
and defaults to `direct` otherwise. The output uses a scale factor of `1.0` and preserves
the full lattice, positions outside the primary cell and selective dynamics flags.

The writer groups consecutive elements. For atoms in `C O C` order, the species line
remains `C O C` and the counts are `1 1 1`. Check the corresponding `POTCAR` order
before running VASP. POSCAR cannot carry partial periodicity or bonds between images.
Use `frame.check_export("poscar")` to see which fields would be lost.

Write a file with `frame.format_transform("poscar", file_path="POSCAR", write_to_disk=True)`.
You can also use `CONTCAR` as the file name. To export several frames separately, set
`frame="all"` and `embed_in_one_file=False`. Split files use names such as `POSCAR.000`.

## Parsing basis

<!-- parsing-basis:start -->

See the [VASP POSCAR specification](https://vasp.at/wiki/POSCAR) for the file layout
and the [common data model](../data_model.md) for field definitions.

| Data | Source records | Interpretation |
| --- | --- | --- |
| <!-- feature-area:Cell and coordinates --><!-- parsing-basis:Cell and coordinates -->Cell and coordinates | Scale, three lattice vectors, species and counts, coordinate mode and ion positions | One positive factor scales the lattice and Cartesian positions. A negative value specifies the target volume in Å³. Three positive factors scale x, y and z separately. For direct positions, multiply each fractional row by the scaled cell to get `coords` in Å. |
| <!-- feature-area:Selective dynamics --><!-- parsing-basis:Selective dynamics -->Selective dynamics | Optional `Selective dynamics` line and three `T` or `F` flags per ion | `selective_dynamics` is a list of boolean triples. `True` permits movement along that lattice vector, even for Cartesian input. The field is `None` when the option is absent. |
| <!-- parsing-basis:Periodic structure export -->Periodic structure export | Lattice vectors, species and counts, positions and constraints | Apply scaling to the lattice and Cartesian positions. Changing to fractional coordinates keeps the constraints along the same lattice directions. |

<!-- parsing-basis:end -->
