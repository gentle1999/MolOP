# SMILES

<!-- format-support:smi -->

| Item | Value |
| ---- | ----- |
| Format ID | `smi` |
| Extensions | `.smi`, `.txt` |
| Read | Yes |
| Write | Yes |
| Registry role | Reader, file writer, frame writer |
| Data level | Molecular graph and coordinates |

Each SMILES record supplies a graph. MolOP keeps formal charges, hydrogen
counts, isotopes and stereo assignments, and generates 2D coordinates.
Lines beginning with `#` are comments and do not consume a frame index.
The `#` in `C#N` still denotes a triple bond.

The writer respects atoms that explicitly disallow implicit hydrogen.
If a bond type can only be written as the unspecified bond `~`, the report
includes `smi_bond_type`. For spin coupling that SMILES cannot retain, see
the `smi_spin` warning and the [SDF spin records](sdf.md).

The writer accepts a [supplied graph](cml.md#graph-inputs) without coordinates.
For graph inference, the frame needs elements, Cartesian coordinates, charge
and multiplicity.

MolOP keeps hydrogen atoms written as separate vertices when reading and writing SMILES.
For example, `[H]OC` has three atoms in its graph, while `OC` has two.
In `[NH4+]`, `H4` is a hydrogen count on nitrogen. Reading it creates one atom.

`frame.format_transform("smi")` uses `to_SMILES()` by default. For compact output, pass
`keep_hydrogens=False` or use `--no-keep-hydrogens` on the CLI. This selects
`to_canonical_SMILES()`, which folds ordinary hydrogen atoms into the hydrogen counts
of their neighbors. Mapped hydrogens, deuterium and tritium remain separate atoms.

For [one unit cell of polyacetylene](../periodic.md#polyacetylene), `to_SMILES()` may describe just the fragment inside the cell and omit the bonds to adjacent cells.
When stored bonds cross cell boundaries and the cell lacks a complete finite molecular graph,
`check_export("smi")` reports a missing `graph`. With only positions and a cell,
`format_transform(check, return_report=True)` searches for periodic contacts and reports graph failures.
Both output styles use the same check.

Use `AutoFileParser("molecules.smi")[0]` to read the first record of a file,
or parse a line of text directly.

```python
from molop import AutoTextParser

frame = AutoTextParser("[H]OC methanol\n", parser_detection="smi")[0]
print(frame.atoms, frame.coords.shape)
print(frame.format_transform("smi"))
print(frame.format_transform("smi", keep_hydrogens=False))
```

??? example "Example output"

    ```text
    [1, 8, 6] (3, 3)
    [H]OC
    CO
    ```

MolOP ignores the trailing name. SMILES output omits the input coordinates.

For an isolated atom with zero or one electron, MolOP uses the electron count as the
number of unpaired electrons. For example, `[Li+2]` has one unpaired electron and
multiplicity 2. MolOP rejects assignments with more unpaired electrons than the atom
has after accounting for its formal charge.

## Property sources and reading conventions

<!-- parsing-basis:start -->

See the [shared data model](../data_model.md) for units and indexing and the
[RDKit file API](https://www.rdkit.org/docs/source/rdkit.Chem.rdmolfiles.html)
for the molecular file interfaces.

| Property | File marker or data source | Reading or writing convention |
| -------- | -------------------------- | ----------------------------- |
| <!-- feature-area:Reader --><!-- parsing-basis:Reader -->Reading | First token of each record, `MolFromSmiles` and `Compute2DCoords` | RDKit supplies the graph, formal charges and radical counts. MolOP generates a 2D drawing. |
| <!-- feature-area:Writer graph policy --><!-- parsing-basis:Writer graph policy -->Writing | `to_canonical_SMILES()` or `to_SMILES()` | Canonicalization may change atom order in the string. Explicit hydrogen atoms are kept by default. Pass `keep_hydrogens=False` for compact output. |
| <!-- feature-area:Registry conversion --><!-- parsing-basis:Registry conversion -->Conversion | Supplied graph or frame geometry and electronic state | `check_export` selects `graph` or `infer`. If the graph needs reconstruction, inspect the result of `format_transform(check, return_report=True)`. |

<!-- parsing-basis:end -->
