# VASP KPOINTS

<!-- format-support:kpoints -->

`KPOINTS` specifies how VASP samples reciprocal space. With a mesh or a weighted
point list, the `kpoints` writer can create the file without a structure frame.
MolOP supports writing `KPOINTS` and `.kpoints` files. There is no standalone
reader. To include the structure and calculation settings, see
[Create a VASP input directory](vaspinp.md).

## Write a regular mesh

Use `kpoints=(4, 4, 2)` for a Γ-centered mesh with no shift. For a
Monkhorst–Pack mesh or a custom shift, pass a mapping.

```python
from molop.io.logic.vasp.input.frame_models.KPOINTSFileFrame import KPOINTSFileFrameMemory

sampling = {"mesh": (4, 4, 2), "scheme": "Monkhorst-Pack", "shift": (0, 0, 0)}
frame = KPOINTSFileFrameMemory(kpoints=sampling)
text = frame.format_transform("kpoints", title="Si mesh")
print(text, end="")
```

??? example "Output"

    ```text
    Si mesh
    0
    Monkhorst-Pack
    4 4 2
    0 0 0
    ```

The second line asks VASP to generate the mesh. The three positive integers
count subdivisions along the reciprocal lattice vectors. Each `shift` component
is a fraction of the corresponding mesh spacing. Check the mesh density and
symmetry for your lattice. If you want VASP to use
[KSPACING](https://vasp.at/wiki/KSPACING) from [INCAR](incar.md), leave
`KPOINTS` out of the working directory.

## Write explicit points

Supply one relative weight per point. You can also put the weight in the
fourth column of each point and omit `weights`. The writer requires nonnegative
weights with at least one positive value.

```python
from molop.io.logic.vasp.input.frame_models.KPOINTSFileFrame import KPOINTSFileFrameMemory

points = {"points": [(0, 0, 0), (0.5, 0, 0)], "weights": [1, 3]}
frame = KPOINTSFileFrameMemory(kpoints=points)
text = frame.format_transform("kpoints", title="Two points")
print(text, end="")
```

??? example "Output"

    ```text
    Two points
    2
    Reciprocal
    0 0 0 1
    0.5 0 0 3
    ```

By default the three coordinates are coefficients of the reciprocal lattice
vectors. With `"coordinate_mode": "Cartesian"`, supply coordinates in VASP units
of 2π/a, where a is the scale factor on the second line of [POSCAR](poscar.md).
MolOP writes the numbers as supplied without converting them.

## Reuse text or frame settings

Pass complete text to `kpoints=` for a line-mode path or a point list with a
tetrahedron block. MolOP checks the layout and row counts and preserves the
text. An optional `title=` replaces the first line.

Use `frame.format_transform("kpoints", kpoints=sampling, file_path="KPOINTS", write_to_disk=True)`
to save one file. Omitting `kpoints=` requires a `frame.kpoints` value.
Selecting several frames requires `embed_in_one_file=False` to keep their
sampling specifications separate.
Use `frame.check_export("kpoints", kpoints=sampling).warnings` to see which
frame fields, such as coordinates and cell vectors, the file will omit.

## Data sources and writing conventions

<!-- parsing-basis:start -->

See the [VASP KPOINTS specification](https://vasp.at/wiki/KPOINTS) for mesh
and coordinate conventions and the [shared data model](../data_model.md)
for frame fields.

| Setting | Source | Writing convention |
| ------- | ------ | ------------------ |
| <!-- feature-area:VASP KPOINTS creation --><!-- parsing-basis:VASP KPOINTS creation -->Sampling | `kpoints=` or `frame.kpoints`, optional `title=` | Write a regular mesh, explicit weighted points or validated KPOINTS text. The writer does not infer a mesh from the cell. |

<!-- parsing-basis:end -->
