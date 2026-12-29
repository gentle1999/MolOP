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
`frame="all", embed_in_one_file=False`. Without `field`, the writer uses an existing grid.
With a wavefunction alone, `frame.check_export("cube").missing` returns `("grid",)`.
Specify `field` to request sampling.

The writer takes effective nuclear charges from the grid, then the wavefunction,
and otherwise uses atomic numbers. A Cube does not specify total molecular charge
or spin multiplicity. Supply `charge` and `multiplicity` when generating a new
calculation input if the defaults do not apply. If a log lacks coordinates,
sampled values alone cannot supply the atom table. A Cube that explicitly
records zero atoms keeps its empty atom table on export.

Use `AutoFileParser("job.out", sidecars="density.cube")` to attach one grid to the
last frame of a Gaussian, Q-Chem, Psi4, PySCF, ORCA, xTB or g-xTB log.
With `sidecars=True`, the reader looks for `.cube` or `.cub` with the same stem as
the log. An xTB `--namespace` replaces the stem. See the
[companion selection rules](../../guides/parsing.md). Conflicting atom order or coordinates
raise an error. A Cube matching Gaussian's standard orientation uses `standard_coords`
on export. Trace its source with `file.calculation.sources_for("grid.values")`.
`only_extract_structure=True` skips grid values.

## Sample a wavefunction {#sampling}

Save the [PySCF water Molden file](../../../assets/examples/pyscf/water.molden) in the current
directory. `sample_wavefunction()` defaults to electron density and returns a separate
`ScalarGrid`. The Cube writer uses an existing grid by default. To sample during export,
specify `field`, for example `field="electron_density"`. Both routes leave the frame and
any existing grid unchanged. Choose either `grid` or `field`.

```python
from molop import AutoFileParser, AutoMemoryParser, sample_wavefunction

water = AutoFileParser("water.molden")[0]
density = sample_wavefunction(water, spacing=0.5, padding=5)
print(density.kind, density.shape)
check = water.check_export(
    "cube", field="orbital", orbitals=[4, 5],
    origin=density.origin, axes=density.axes, shape=density.shape,
)
text = water.format_transform(check)
orbitals = AutoMemoryParser(text)[0].grid
print(orbitals.channel_ids, orbitals.values.shape)
```

??? example "Output"

    ```text
    electron_density (25, 21, 26)
    (5, 6) (25, 21, 26, 2)
    ```

Sampling needs atoms, `coords` or `standard_coords` in the wavefunction orientation,
`wavefunction.nuclear_charges`, a Gaussian `basis` with known normalization and real MO
`coefficients`. Orbital energies alone cannot supply spatial values.

| `field` | Additional inputs | Values on the grid |
| --- | --- | --- |
| `"orbital"` | One or more distinct zero-based coefficient rows in `orbitals` | Signed amplitudes in the requested order. Each Cube dataset ID is the row index plus one. |
| `"electron_density"` | `occupations` | Sum of squared amplitudes weighted by occupations, including fractional values. |
| `"spin_density"` | Occupations and identifiable alpha and beta channels, or a known closed shell | Alpha density minus beta density. A closed shell gives zero. |

The automatic Cartesian grid uses `spacing=0.25` and at least `padding=5` on each side.
For an explicit grid, supply `origin`, `axes` and `shape` together. The step vectors can be
skew. Both modes interpret bare lengths in bohr. `max_values` defaults to 16,777,216 samples
across all channels. Raise it if memory permits. Here `check_export` checks the wavefunction,
orbital indices, grid parameters and `max_values` without allocating the sampled array.
The first `format_transform(check)` expands the basis, samples both orbitals and renders the
Cube text. Further calls reuse that text while inputs are unchanged. Editing
`water.wavefunction.coefficients` directly triggers fresh preflight and sampling on
the next execution. For edits through a shared NumPy buffer, pass `strict=True`
to `check_export`.

For an existing grid on the frame or one supplied with `grid=ScalarGrid(...)`, the plan
references `grid.values` directly. Preflight scans all values in chunks for NaNs and infinities.
Larger grids take longer to check, but the temporary boolean mask stays bounded by the chunk size.

Default version tracking detects edits made directly to `grid.values`. For edits through the
original NumPy buffer or `np.asarray(grid.values)`, use
`check = frame.check_export("cube", grid=grid, strict=True)`. Strict mode reads the arrays
in chunks to compute a content fingerprint on every reuse. If a change introduces a NaN,
`frame.format_transform(check, return_report=True)` reports `failed` and MolOP
discards the previous Cube text before writing.
Correct the data and pass the same `check` again.

Check numerical integrals by decreasing spacing and increasing padding independently.
Supply externally computed grids for electrostatic potentials, complex orbitals and periodic
Bloch states.

To write electron density from the CLI, run this command.

```bash
molop parse water.molden format-transform --format cube --field electron_density --spacing 0.5 --output-dir grids
```

??? example "Output file"

    `grids/water.cube` contains 25 × 21 × 26 electron density samples.

## Parsing basis

<!-- parsing-basis:start -->

See the [data model](../data_model.md), [Cube record layout](https://h5cube-spec.readthedocs.io/en/latest/cubeformat.html),
[negative axis count convention](https://paulbourke.org/dataformats/cube/) and [PySCF examples](https://pyscf.org/_modules/pyscf/tools/cubegen.html).

| Data | Source | Interpretation |
| --- | --- | --- |
| <!-- feature-area:Geometry and lattice --><!-- parsing-basis:Geometry and lattice -->Geometry and lattice | Origin, step vectors and atom rows | Preserve effective nuclear charges. Read lengths in Å when all three counts are negative and reject mixed signs. Write lengths in Bohr. |
| <!-- feature-area:Scalar fields and channels --><!-- parsing-basis:Scalar fields and channels -->Fields and channels | Two comments, `NVAL`, `DSET_IDS` | Use comments to identify the quantity. Read identifiers for negative atom counts and interleaved samples at each point. |
| <!-- feature-area:Companions and export --><!-- parsing-basis:Companions and export -->Companions and export | Atomic numbers, coordinates and a grid or a wavefunction in a Gaussian basis | Check atom order and orientation. Sample in blocks when `field` is set. Write in x, y, z, channel order with channels varying fastest. |

<!-- parsing-basis:end -->
