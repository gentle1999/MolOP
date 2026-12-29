# SDF/MOL

<!-- format-support:sdf -->

| Item | Value |
| ---- | ----- |
| Format ID | `sdf` |
| Extensions | `.sdf`, `.sd`, `.mol` |
| Read | Yes |
| Write | Yes |
| Registry role | Reader, file writer, frame writer |
| Data level | Molecular graph and coordinates |

MolOP reads the atom and bond tables directly. `M  CHG`, `M  RAD` and the
corresponding V3000 fields supply formal charges and local spins. A singlet
(`RAD=1`) and a triplet (`RAD=3`) retain different multiplicities.
An explicit zero valence prevents addition of implicit hydrogens.

Additional records preserve assigned tetrahedral and alkene configurations
when atoms are collinear or coincident. Atom maps that exceed the V2000
column width raise an error. Use V3000 for longer indices.

`MolOP_AROMATIC_BONDS` records aromatic endpoints as one-based atom pairs.
The connection table can use alternating single and double bonds so other
readers can locate the hydrogen on a pyrrolic nitrogen. MolOP restores
aromatic flags only where the current ring still supports them.
A plain connection table retains its explicit single and double bonds.

`MolOP_EXPLICIT_H_COUNT` stores bracket hydrogen counts such as those in `[nH]`
and `[13CH3]` without changing atom indices. RDKit writes CTAB data groups.
Open Babel uses the same name for an SD field with one-based atom indices.
MolOP checks the element, isotope, formal charge, neighbors and current valence
before restoring the count and the implicit hydrogen setting. Other readers may
ignore this annotation.

Use `AutoFileParser("molecule.sdf")[0]` for the first record of a file. This
example creates an SDF record in memory and checks the graph after reading it.

```python
from molop import AutoTextParser

ethanol = AutoTextParser("CCO ethanol\n", parser_detection="smi")[0]
frame = AutoTextParser(ethanol.format_transform("sdf"))[0]
print(frame.rdmol.GetNumAtoms(), frame.rdmol.GetNumBonds())
```

??? example "Example output"

    ```text
    3 2
    ```

Direct conversions retain the input RDKit graph, including isotopes and stereochemistry.
The RDKit writer carries over the molecule title and ordinary SD data fields. Check these
fields again after editing the structure and rebuilding the graph or changing backends.
Each SDF record ends with one `$$$$` delimiter.
The reader also accepts a single MOL block without the delimiter. Joining multiple
MOL blocks without a separator raises a format error to prevent loss of later structures.

V2000 and V3000 bond types and atom indices must be complete integers. A bond
type of `+2` denotes a double bond. A value such as `2x` raises a format error.
RDKit writes hydrogen bonds in V3000. If SDF cannot preserve a bond type, such
as the quadruple bond in `[Mo]$[Mo]`, `check_export("sdf")` reports the bond
number and type, and the writer rejects the export.

## Write the graph and selected properties

The [graph input requirements](cml.md#graph-inputs) allow a supplied graph without
coordinates. For inference, the frame needs elements, Cartesian coordinates, charge
and multiplicity.

`frame.format_transform("sdf")` writes the molecular graph and its existing SD properties.
With RDKit, pass `embed_populations=True`, `embed_bond_orders=True` or `embed_nmr=True`
to include populations, bond orders or NMR shielding data. Missing datasets are skipped.
`to_population_embedded_SDF_block()` and `to_population_embedded_SDF_file()` still enable
all three by default.

When stored bonds cross cell boundaries and the cell lacks a complete finite molecular graph,
`check_export("sdf")` reports a missing `graph`. With only positions and a cell,
`format_transform(check, return_report=True)` searches for periodic contacts and reports graph failures.
In this case `to_population_embedded_SDF_block()` returns an empty string and `to_population_embedded_SDF_file()` raises `ValueError`, leaving any existing file intact.

Embedding raises `ValueError` if `source_to_topology_atom_permutation` does not confirm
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
`MolOP_DOUBLE_BOND_STEREO` records alkene configurations and their reference
atoms. A crossed bond prevents a drawing from suggesting a configuration for an
unassigned stereogenic double bond. The SD field distinguishes an unspecified
bond (`NONE`) from one explicitly marked unknown (`ANY`). For example, only
the second double bond of `CC=C/C=C/C` has a specified configuration.
For relative cis/trans labels, SDF and V3000 topology exports
retain the chosen pair of reference atoms even without 3D coordinates.
The reader checks both endpoints and their ligands even if a writer
has reordered the bond table. If a 3D conformation conflicts with an explicit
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

## Property sources and reading conventions

<!-- parsing-basis:start -->

See the [shared data model](../data_model.md) for units and indexing and the
[RDKit file API](https://www.rdkit.org/docs/source/rdkit.Chem.rdmolfiles.html)
for the molecular file interfaces.

| Property | File marker or data source | Reading or writing convention |
| -------- | -------------------------- | ----------------------------- |
| <!-- feature-area:Reader --><!-- parsing-basis:Reader -->Reading | Atom and bond tables, `M  CHG`, `M  RAD`, SD fields | The reader sums formal charges and uses spin records where available. Ordinary SD fields are accessible with `frame.rdmol.GetProp(name)`. |
| <!-- feature-area:Writer graph policy --><!-- parsing-basis:Writer graph policy -->Writing | RDKit or Open Babel | Each molecule has a connection table and one `$$$$` delimiter. Use RDKit to embed populations, bond orders or NMR data. |
| <!-- feature-area:Registry conversion --><!-- parsing-basis:Registry conversion -->Conversion | Supplied graph or frame geometry and electronic state | `check_export` selects `graph` or `infer`. If the graph needs reconstruction, inspect the result of `format_transform(check, return_report=True)`. |

<!-- parsing-basis:end -->
