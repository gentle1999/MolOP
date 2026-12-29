# XYZ

<!-- format-support:xyz -->

| Item | Value |
| ---- | ----- |
| Format ID | `xyz` |
| Extensions | `.xyz` |
| Read | Yes |
| Write | Yes |
| Registry role | Reader, file writer, frame writer |
| Data level | Coordinates |

Writing XYZ needs elements and one Cartesian position per atom. The comment
line can also carry charge, multiplicity and boundary conditions.

`frame.format_transform("xyz", blank_comment=True)` and `frame.to_XYZ()` leave the second line blank and use ten decimal places. This option excludes `comment=` and omits cell, periodicity and electronic state metadata.

When both the atom and coordinate lists are empty, `to_XYZ()` still returns the zero-atom block `"0\n\n"`.
`check_export("xyz")` reports missing `atoms` and `coords`. Supply the geometry before writing a file with `format_transform`.

Save the [polyacetylene XYZ file](../../../assets/examples/polyacetylene.xyz) in
the current directory to inspect its atom count and periodic axis.

```python
from molop import AutoFileParser

frame = AutoFileParser("polyacetylene.xyz")[0]
print(len(frame.atoms), frame.coords.shape, frame.charge, frame.multiplicity)
print(frame.pbc)
```

??? example "Example output"

    ```text
    4 (4, 3) 0 1
    (True, False, False)
    ```

Atom labels accept case-insensitive element symbols or atomic numbers.
The `*` symbol represents a wildcard attachment atom (atomic number 0). Replace
these atoms with real elements before generating a Gaussian or ORCA input.
Extra coordinate rows beyond the declared atom count raise a format error.

Start the comment with `charge -1 multiplicity +2` to specify an electronic state.
The charge must be an integer and the multiplicity must be a positive integer.
An invalid declaration raises a format error. Free-form comments are also accepted.

On export, a nonempty, single-line `comment` replaces the entire comment,
including any electronic state. Reading back `comment="sample"` gives the
default neutral singlet. If that changes the charge or multiplicity,
`check_export("xyz", comment="sample")` lists the affected fields in an
`information_loss` warning. To preserve the state, omit `comment` or include
the appropriate prefix, as in `comment="charge -1 multiplicity 2 sample"`.

When the comment contains an extended XYZ `Properties` declaration, MolOP reads
`pos:R:3` and either `species:S:1` or `Z:I:1` in the declared order. For example,
`Properties=species:S:1:forces:R:3:pos:R:3` puts coordinates in columns 5–7.
Each row must have the declared width. If both atom identifiers appear, they
must agree. Missing or conflicting geometry declarations raise a format error.

Extended XYZ can supply `Lattice` as nine numbers or three row vectors in Å,
in the order a, b, c. For example, `Lattice="4 0 0 -0.5 5 0 0.75 0.15 6" pbc="T F T"`
specifies periodicity along a and c. Each frame has independent settings.
With a lattice and no `pbc` declaration, all three axes are periodic.
For plain XYZ, provide `cell` to export POSCAR or XDATCAR. If a nonperiodic
axis has a zero vector, MolOP warns and keeps the comment, flags and coordinates.
Operations requiring a cell still need three independent vectors.

The reader keeps the original comment as text. It skips other per-atom columns
and does not extract energies or a molecular graph. On export, existing boundary
declarations reflect edits to `frame.cell` and `frame.pbc`. Without these declarations,
the writer does not add a lattice automatically. An explicit `comment` replaces the stored declarations. Check the report for loss of `cell` or `pbc`.
When writing XYZ,
MolOP updates any `Properties` declaration to `Properties=species:S:1:pos:R:3`
to match the four columns it writes.

## Property sources and reading conventions

<!-- parsing-basis:start -->

The table maps file contents to MolOP data. See [data containers and cross-QM
semantics](../data_model.md) for shared units, indices and missing values.

See the [XYZ conventions](https://openbabel.org/docs/FileFormats/XYZ_cartesian_coordinates_format.html)
and the [extended XYZ specification](https://github.com/libAtoms/extxyz).

| Property | File marker or data source | Reading or writing convention |
| -------- | -------------------------- | ----------------------------- |
| <!-- feature-area:Reader --><!-- parsing-basis:Reader -->Reading | Atom count, comment and coordinate rows | The reader keeps positions in Å. Charge and multiplicity default to 0 and 1. File-level values follow the first frame. |
| <!-- feature-area:Writer and conversion --><!-- parsing-basis:Writer and conversion -->Writing | Atoms, coordinates and optional comment | An explicit comment replaces the stored one. Bond orders and other graph properties are omitted. |
| <!-- feature-area:Format mismatch handling --><!-- parsing-basis:Format mismatch handling -->Frame boundaries | Positive atom count `N` and `N` coordinate rows | Incomplete frames and extra coordinate rows raise a format error. |

<!-- parsing-basis:end -->
