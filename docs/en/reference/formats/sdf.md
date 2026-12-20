# SDF/MOL

<!-- format-support:sdf -->

| Item | Value |
| ---- | ----- |
| Format ID | `sdf` |
| Extensions | `.sdf`, `.sd`, `.mol` |
| Read | Yes |
| Write | Yes |
| Registry role | Reader, file writer, frame writer |
| Data level | Coordinates on read; graph required on write |

SDF/MOL structure IO backed by RDKit graph extraction and strict graph writer semantics.

MolOP stores explicit hydrogen counts such as those in `[nH]` and `[13CH3]` in
`MolOP_EXPLICIT_H_COUNT` data groups. Atom indices stay unchanged. The reader checks
the element, isotope, formal charge and neighbor indices before restoring the count
and the implicit hydrogen setting. Other readers may ignore this annotation.

```python
from molop import AutoParser

frame = AutoParser("molecule.sdf")[0][0]
print(frame.rdmol.GetNumAtoms(), frame.rdmol.GetNumBonds())
```

??? example "Output"

    Output is atom and bond counts, for example `3 2` for water.

Direct conversions retain the input RDKit graph, including isotopes and stereochemistry.
The RDKit writer carries over the molecule title and ordinary SD data fields. Check these
fields again after editing the structure and rebuilding the graph or changing backends.
Each SDF record ends with one `$$$$` delimiter.
The reader also accepts a single MOL block without the delimiter. Joining multiple
MOL blocks without a separator raises a format error to prevent loss of later structures.

When embedding populations, bond orders or NMR shielding data,
`frame.to_population_embedded_SDF_block()` raises `ValueError` if MolOP cannot verify
the original atom order. The `bond.dprop.*` fields follow the order of existing bonds in
the graph. They use `0` for a measured zero and `n/a` for a missing value. After reading
the file, use RDKit's `bond.HasProp(name)` to check whether the bond has an observation.

MolOP checks the length and values of each `atom.dprop.*` and `bond.dprop.*` list.
If the length differs from the atom or bond count, or if any numeric entry is invalid,
`NaN` or infinite, only the raw SD field on the molecule is retained. Valid missing values
use `n/a` or a marker declared in square brackets at the start of the list.
In `atom.prop.*` and `bond.prop.*` string lists, a bracketed marker must be an extra
entry. For three atoms, `[H] n/a [Cl-]` retains both labels and leaves only the middle
value missing.

With `engine="openbabel"`, MolOP transfers isotopes and hydrogen counts for each atom.
Structures containing dative bonds use V3000 so that the bond code does not increase
the donor's valence. The field `atom.iprop.MOLGR_METAL_UNPAIRED_ELECTRONS` stores
metal spin counts. Readers that discard it can lose unpaired electrons on high-spin
metals. Direct RDKit and Open Babel conversions preserve coordinate precision.
The file format determines the precision after writing.

Some Open Babel builds return an SDF record with invalid bond indices or missing
charges. MolOP reads the record back and checks the atom identities, formal charges,
connectivity and spin counts. If the record fails these checks, MolOP issues a
`UserWarning` and writes that molecule with RDKit. Errors raised by the Open Babel
writer still propagate to the caller.

When RDKit writes a MolGR reconstruction, MolOP keeps its bond orders.
On subsequent SDF or V3000 topology exports, MolOP refreshes coordination stereo and
unpaired electron counts from the current graph.
`atom.prop.MolOP_ATOM_STEREO` records the stereochemical assignment and ligand order for
reconstructed centers, supplied coordination centers and explicitly tagged tetrahedral
centers in 3D graphs. MolOP restores the assignment only if the ligand order matches.
For 3D graphs, `MolOP_DOUBLE_BOND_STEREO` records explicit alkene assignments and
their reference atoms. For relative cis/trans labels, SDF and V3000 topology exports
retain the chosen pair of reference atoms even without 3D coordinates.
The reader checks both ends of each bond and the local ligand
lists before applying the record. If a 3D conformation conflicts with an explicit
assignment, MolOP preserves the assignment and the coordinates. Other readers may
ignore the SD fields and infer stereochemistry from the coordinates alone.

MolGR atom properties supply the metal contribution to `formal_num_radicals`.
MolOP uses `atom.iprop.MOLGR_UNPAIRED_ELECTRON_COUNT` for isolated radicals and counts
above two that the connection table can lose. If the local counts sum to `N`, the default
multiplicity is `N + 1`. For a lower declared multiplicity `M`, MolOP stores `M N` in
`MolOP_COUPLED_SPIN` and leaves the local counts intact. For example, `1 2` denotes two
unpaired electrons coupled to a singlet. The reader checks that the count still matches
and that `M` is positive and has the same parity as `N + 1`. Standalone V3000 topology
blocks use a data SGroup of the same name. Removing these properties can change
stereochemistry or multiplicity on the next read.

| Feature | Support | Scope | Limits |
| ------- | ------- | ----- | ------ |
| <!-- feature-area:Reader -->Reading | Supported | SDF/MOL blocks parsed into atom, coordinate, bond, formal charge, radical, total charge, and multiplicity fields. | Arbitrary SD properties are not guaranteed to survive a round trip. |
| <!-- feature-area:Writer graph policy -->Molecular graph and writing | Supported | SDF file/frame writer requires graph-capable input, defaults to strict graph semantics, and supports RDKit/OpenBabel rendering engines. | Coords-only override is rejected when no coords-only SDF writer exists. |
| <!-- feature-area:Registry conversion -->Format conversion | Supported | Parsed structures can be converted to SDF through the codec registry. | Conversion quality depends on recovered or transformed graph data. |

## Property sources and reading conventions

<!-- parsing-basis:start -->

The table maps file contents to MolOP data. See [data containers and cross-QM
semantics](../data_model.md) for shared units, indices and missing values.

References: [RDKit file API](https://www.rdkit.org/docs/source/rdkit.Chem.rdmolfiles.html).

| Property | File marker or data source | Reading or writing convention |
| -------- | -------------------------- | ----------------------------- |
| <!-- parsing-basis:Reader -->Reading | `MOL counts/atom/bond blocks`; `M CHG/M RAD`; `$$$$`; `RDKit SDMolSupplier` | `atoms`, Å `coords`, bonds, formal charges/radicals and title. Charge is summed; multiplicity = radical count + 1 is a MolOP projection, not a measured spin state. Arbitrary SD properties are not mapped. |
| <!-- parsing-basis:Writer graph policy -->Molecular graph and writing | `RDKit SDWriter.GetText / Open Babel sdf writer`; `recovered graph` | Serialize a graph-capable molecule; RDKit/Open Babel backends determine atom/bond encoding. A coordinates-only graph reconstruction is a separate MolOP operation. |
| <!-- parsing-basis:Registry conversion -->Format conversion | `Registry graph-level requirements and selected-frame writer` | Conversion reads existing graph/coordinate fields and writer parameters; it does not constitute new source evidence for QM properties. |

<!-- parsing-basis:end -->
