# Choosing between MolOP, cclib and pymatgen

Choose the tool that exposes the result you need. For a conversion, check the fields in
the selected frame as well as the target writer's requirements.

| Task | Starting point | What to check |
| --- | --- | --- |
| Inspect calculations from several programs | MolOP [batch parsing](../guides/parsing.md) | Read the per-file outcomes. Check which frames contain the requested property and whether the calculation finished. |
| Prepare a new calculation or convert a structure | MolOP [conversion matrix](conversion_matrix.md) | Select a writer mode. Supply missing parameters and check the warnings for data losses. |
| Recover bonds across a unit cell | MolOP [periodic structures](periodic.md) | Keep the cell, periodic axes and image shifts. Validate the dimensionality and inferred bond orders. |
| Work with a script that expects `ccData` | [cclib parsing guide](https://cclib.github.io/how_to_parse.html) | `cclib.io.ccread` detects the format and parses the file. Check which attributes the calculation produced. |
| Work with lattices and periodic sites in a materials workflow | [pymatgen usage guide](https://pymatgen.org/usage.html) | Use `Structure` for periodic sites. Check the lattice, coordinate convention and site order when exchanging structures. |

## Check a MolOP workflow

1. Find the reader in the [format overview](format_support.md). A reader may support only part
   of a program's output. The [field index](model_fields.md) identifies the corresponding
   records on a frame.
2. `AutoFileParser` returns a file containing frames. `AutoParser` returns a batch by default.
   File and frame models use Pydantic. A `FileBatchModelDisk` is a mutable mapping of paths
   to file models. Ask for `return_report=True` to inspect unsuccessful inputs as well.
3. Run `check = frame.check_export("sdf")` before deciding whether to render. When `check.ok`
   is true, `frame.format_transform(check, return_report=True)` runs the plan in memory.
   For a batch or the command line, see [export behavior](behavior/transforms.md) and the
   [CLI reference](cli.md).

## Compare the same physical quantity

For example, cclib documents `scfenergies` in its [attribute table](https://cclib.github.io/data.html).
When working with a correlated calculation in MolOP, distinguish `frame.energies.reference_energy`
from `frame.energies.total_energy`. The latter can include a post-SCF contribution.
Match the calculation step, method and unit before comparing values. See the
[cross-program conventions](data_model.md).

For periodic structures, a POSCAR can transfer the lattice and positions. It does not encode
the bonds to neighboring cells. For a one-dimensional chain, save `PeriodicStructure` as well
to preserve the original periodic axes, bond orders and image shifts.
