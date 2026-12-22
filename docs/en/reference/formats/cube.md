# Cube real-space grids

<!-- format-support:cube -->

Use `AutoFileParser` for `.cube` and `.cub` files or `AutoMemoryParser` for text and bytes.
This example uses small sample values to show orbitals 12 and 7 at the same point.

```python
from molop import AutoMemoryParser

text = """Molecular orbital values
OUTER LOOP: X, MIDDLE LOOP: Y, INNER LOOP: Z
 -1 0 0 0
  2 1 0 0
  1 0 1 0
  2 0 0 1
  1 1 0 0 0
  2 12 7
  1 -1 2 -2
  3 -3 4 -4
"""
frame = AutoMemoryParser(text)[0]
grid = frame.grid
print(grid.shape, grid.channel_ids)
print(grid.values[1, 0, 1, :].tolist())
cube = frame.format_transform("cube")
```

??? example "Output"

    ```text
    (2, 1, 2) (12, 7)
    [4.0, -4.0]
    ```

## Values and units

`grid.shape` gives the three spatial dimensions. Index a single channel with
`grid.values[i, j, k]` and multiple channels with `grid.values[i, j, k, c]`.
Channel positions start at zero. `grid.channel_ids[c]` retains the original identifier.
When the file gives only a count, `channel_ids` is `None`.
The first sample lies at `grid.origin`. Each row of `grid.axes` gives one step along
an index direction. Both are quantities. Use `.m_as("angstrom")` for values in Å.

| `grid.kind` | `grid.unit` | Field |
| --- | --- | --- |
| `orbital` | `bohr**-1.5` | Orbital amplitude |
| `electron_density` | `bohr**-3` | Electron number density |
| `spin_density` | `bohr**-3` | Spin density |
| `electrostatic_potential` | `hartree / elementary_charge` | Electrostatic potential |
| `unknown` | `None` | Unidentified field |

When creating a `ScalarGrid`, give bare lengths in Bohr and bare values in the
units above. You can also pass Pint quantities. Set `kind` for values with units
so MolOP can convert them to atomic units.

## Write sampled values

`frame.format_transform("cube")` uses the frame's grid. To write values sampled
elsewhere, pass `grid` directly. The source frame stays unchanged. This example
uses integers to illustrate the array layout.

```python
import numpy as np
from molop import AutoMemoryParser, ScalarGrid

frame = AutoMemoryParser("1\nhelium\nHe 0 0 0\n")[0]
grid = ScalarGrid(
    origin=[-1, -1, -1],
    axes=np.eye(3),
    values=np.arange(27).reshape(3, 3, 3),
)
text = frame.format_transform("cube", grid=grid)
print(AutoMemoryParser(text)[0].grid.values[1, 1, 1])
```

??? example "Output"

    ```text
    13.0
    ```

Each Cube holds one grid with one or more channels. For several frames, pass
`frame="all", embed_in_one_file=False`. When only a wavefunction is available,
`frame.check_export("cube").missing` returns `("grid",)`. The writer requires sampled values.

The writer takes effective nuclear charges from the grid, then the wavefunction,
and otherwise uses atomic numbers. A Cube does not specify total molecular charge
or spin multiplicity. Supply `charge` and `multiplicity` when generating a new
calculation input if the defaults do not apply. If a log lacks coordinates,
sampled values alone cannot supply the atom table. A Cube that explicitly
records zero atoms keeps its empty atom table on export.

Use `AutoFileParser("job.out", sidecars="density.cube")` to attach one grid to the
last frame of a Gaussian, ORCA, xTB or g-xTB log. Conflicting atom order or coordinates
raise an error. A Cube matching Gaussian's standard orientation uses `standard_coords`
on export. Trace its source with `file.calculation.sources_for("grid.values")`.
`only_extract_structure=True` skips grid values.

## Parsing basis

<!-- parsing-basis:start -->

See the [data model](../data_model.md), [Cube record layout](https://h5cube-spec.readthedocs.io/en/latest/cubeformat.html),
[negative axis count convention](https://paulbourke.org/dataformats/cube/) and [PySCF examples](https://pyscf.org/_modules/pyscf/tools/cubegen.html).

| Data | Source | Interpretation |
| --- | --- | --- |
| <!-- feature-area:Geometry and lattice --><!-- parsing-basis:Geometry and lattice -->Geometry and lattice | Origin, step vectors and atom rows | Preserve effective nuclear charges. Read lengths in Å when all three counts are negative and reject mixed signs. Write lengths in Bohr. |
| <!-- feature-area:Scalar fields and channels --><!-- parsing-basis:Scalar fields and channels -->Fields and channels | Two comments, `NVAL`, `DSET_IDS` | Use comments to identify the quantity. Read identifiers for negative atom counts and interleaved samples at each point. |
| <!-- feature-area:Companions and export --><!-- parsing-basis:Companions and export -->Companions and export | Atomic numbers, coordinates and values | Check atom order and coordinate orientation. Write in x, y, z, channel order with channels varying fastest. |

<!-- parsing-basis:end -->
