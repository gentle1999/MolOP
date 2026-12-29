# Periodic structures and bonds across cell boundaries

The same pair of atoms can be neighbors in several cell images. Counting atom indices alone
merges these neighbors and underestimates coordination. MolOP records the destination image on each
periodic bond. The examples below use a two-atom cell to count neighbors, distinguish a finite
molecule from an infinite chain and write a structure back to a frame.
Compare the figures of a [polyacetylene chain](#polyacetylene), a [triazine layer](#ctf-fum)
and a [three-dimensional network](#biphenyl-network) to see where bonds cross the cell.

## Get a structure from a frame

[CP2K input](formats/cp2kinp.md), [CP2K output](formats/cp2kout.md) and VASP
[POSCAR / CONTCAR](formats/poscar.md), [XDATCAR](formats/xdatcar.md),
[OUTCAR](formats/vaspout.md) and [vasprun.xml](formats/vasprun.md) share these interfaces.
[Extended XYZ](formats/xyz.md) frames declaring `Lattice` or `pbc` also provide them.
Plain XYZ keeps the molecular frame model. Use `getattr(frame, "periodic_cell", None)`
on trajectories that mix both types of frame.
Read the cell on each trajectory frame because it can change between steps.

| Access | Return value | Availability |
| --- | --- | --- |
| `frame.periodic_cell` | `PeriodicCell` with lattice vectors and periodic axes | Returns `None` when lattice vectors are missing. |
| `frame.periodic_structure` | `PeriodicStructure` with atoms in source order, Cartesian positions, cell, site properties and periodic bonds | Returns `None` when the cell or atomic positions are missing. |
| `frame.fractional_coords` | Unwrapped fractional coordinates | Returns `None` when the cell or coordinates are missing. |
| `frame.periodic_bonds` | Tuple of `PeriodicBond` objects | Defaults to an empty tuple when reading a file. |
| `frame.periodic_topology` | `PeriodicTopology` with distinct neighbor images | Requires a complete structure. Atoms remain isolated until you specify or infer bonds. |

`frame.cell`, `frame.pbc`, `frame.atoms` and `frame.coords` remain writable.
Each access to `frame.periodic_cell` or `frame.periodic_structure` takes an independent snapshot.
`PeriodicCell` validates assignments. `PeriodicStructure` has frozen fields, but its arrays and
nested site properties can still be edited in place. Use `model_copy(update=...)` to validate
a replacement. Neither operation writes back to the frame. Energies, forces, stress and
source records stay on the frame. A CP2K evaluation with only a cell and energy can still give a volume.
Use the matching trajectory step for atomic positions.

## Build a cell and structure

The rows of `H = cell.vectors` are a, b and c. Fractional coordinates `S` and Cartesian coordinates
`R` are rows related by `R = S @ H`. Pass Cartesian `coords` to `PeriodicStructure(...)` or use
`from_fractional(...)`. Both constructors store a single set of Cartesian positions. Bare lengths
are in Å. Length quantities are converted to Å.
If you only have cell parameters, use `PeriodicCell.from_parameters(lengths=[3, 3, 12], angles=[90, 90, 120])`.
Bare angles are in degrees and default to right angles. The constructor places a along positive x
and b in the xy plane to give a right-handed cell. Supply the original vectors to preserve the
orientation in the file.

These two carbon sites are 1 Å apart along a. Atom 0 has one image of atom 1 on each side,
giving a coordination number of 2.

```python
from molop import PeriodicCell, PeriodicStructure

cell = PeriodicCell(
    vectors=[[2, 0, 0], [0, 8, 0], [0, 0, 8]],
    pbc=(True, False, False),
)
s = PeriodicStructure.from_fractional(
    atoms=["C", "C"],
    cell=cell,
    fractional_coords=[[0.05, 0, 0], [0.55, 0, 0]],
    site_properties={"label": ["A", "B"]},
)
chain = s.with_inferred_bonds(cutoff=1.05)
graph = chain.topology
print([(b.j, b.image_shift) for b in graph.neighbors(0)])
print(graph.coordination(0), graph.components[0].kind, graph.dimensionality)
```

??? example "Output"

    ```text
    [(1, (-1, 0, 0)), (1, (0, 0, 0))]
    2 chain 1
    ```

The flags in `cell.pbc` correspond to a, b and c. A standalone `PeriodicCell` defaults to three
periodic axes. `(False, False, False)` describes a box without repetitions. `None` means the
periodicity is unknown. Coordinate conversions and cell metrics remain available. Set the periodic
axes before wrapping, taking minimum images or inferring bonds.

| Operation | Convention |
| --- | --- |
| `cell.lengths`, `cell.angles`, `cell.volume` | Lengths in Å, angles α(b,c), β(c,a), γ(a,b) in degrees and unsigned volume in Å³. |
| `cell.reciprocal_vectors` | Reciprocal lattice rows satisfying `H @ B.T = 2π I`. |
| `cell.to_fractional(coords)`, `cell.to_cartesian(frac)` | Preserve positions outside the cell. Fractional coordinates are dimensionless. |
| `s.distance(i, j)`, `s.displacement(i, j)` | Find the shortest Cartesian displacement over periodic images, including in skew cells. Pass `mic=False` to use the original positions. |
| `s.bond_vectors`, `s.bond_lengths` | Return vectors and lengths to the specified images in `s.periodic_bonds` order. A pair of atoms can have several images. |
| `cell.minimum_image_with_shift(delta)` | Return the shortest displacement and its integer translation, satisfying `image = delta + shift @ H`. |

## Specify image bonds and determine dimensionality

A `PeriodicBond` uses zero-based atom indices. Its vector is
`R[j] + image_shift @ H - R[i]`. Reversing the direction swaps the endpoints and negates the
translation. Each undirected edge is stored once. `graph.neighbors(i)` returns all directed
bonds leaving i. A bond to another image of the same atom contributes 2 to its coordination number.
Shifts along nonperiodic axes must be zero. Unknown periodicity permits only zero shifts.

Keep only the bond across the boundary in `s` from the previous example. Atom 0 and the image of
atom 1 on its left form a finite dimer.

```python
from molop import PeriodicBond

edge = PeriodicBond(i=0, j=1, image_shift=(-1, 0, 0), bond_order=1)
pair = s.with_bonds([edge])
print(edge.displacement(pair.coords, pair.cell).m_as("angstrom").tolist())
print(pair.topology.coordination(0), pair.topology.components[0].kind)
```

??? example "Output"

    ```text
    [-1.0, 0.0, 0.0]
    1 molecule
    ```

If a walk returns to the same atom index with a nonzero net translation, it reaches an image of that
atom in another cell. `graph.components` computes the rank of these translations for each
`PeriodicComponent`. A `dimensionality` of 0, 1, 2 or 3 gives `molecule`, `chain`, `layer`
or `network`, respectively. The graph reports the largest component dimension.
`component.atom_indices` lists the atoms in that component.

A cell of an infinite polymer contains only a segment of the chain. The two edges above give
the path A₀ → B₀ → A₁, which advances one cell along **a**. A supercell lengthens the segment
and still connects across its boundaries. A finite molecule can also cross a boundary. In that
case you can follow its bonds and translate its atoms into a contiguous set of positions.
Once you know the charge and multiplicity, you can use MolGR to reconstruct that finite molecule.
Passing only one cell of an infinite chain to MolGR omits the neighbors in adjacent cells.

`s.infer_bonds()` returns a tuple. `s.with_inferred_bonds()` returns a new structure.
The default pair cutoff is the sum of the two RDKit covalent radii times `scale`, which defaults
to 1.2. Set `cutoff` to use one distance for every pair. The search keeps distinct images within
the cutoff and skips coincident sites. All inferred bonds have order 1. Check the chemical
environment in metals, ionic systems and coordination compounds. Use `s.with_bonds(...)` for
known bond orders. Reading the topology never triggers inference.

## Reconstruct periodic bonds and bond orders with MolGR

In all three figures, dashed green lines mark the cell boundary. Dark atoms belong to the
central cell and pale atoms to its neighbors. Thick orange bonds cross the cell boundary.
Each such bond appears on opposite faces in the drawing and only once in `periodic_bonds`.
Select a figure to open the full SVG.

### One-dimensional polyacetylene chain {#polyacetylene}

Supply the periodic axes and include all hydrogens explicitly. This polyacetylene cell contains
two carbons and two hydrogens. The carbons lie 1.34 Å apart inside the cell and 1.46 Å apart
across the boundary. `reconstruct_periodic_bonds()` expands the structure, caps the exposed ends
with temporary hydrogens and maps the central bonds back to the input sites.

[![Polyacetylene. Carbon 0 forms a double bond to carbon 1 in the same cell and a single bond to its image on the left.](../../assets/examples/polyacetylene.svg)](../../assets/examples/polyacetylene.svg)

From C₀ in the central cell, the C₁ to the upper right is in the same cell. The C₁ to the
upper left is in the `−a` image. Both bonds have indices `(0, 1)` and differ in image shift
and bond order. [Download the polyacetylene coordinates](../../assets/examples/polyacetylene.xyz).

```python
from molop import PeriodicCell, PeriodicStructure

polymer = PeriodicStructure(
    cell=PeriodicCell(
        vectors=[[2.425613, 0, 0], [0, 12, 0], [0, 0, 12]],
        pbc=(True, False, False),
    ),
    atoms=["C", "C", "H", "H"],
    coords=[
        [0.25, 6, 6],
        [1.393546, 6.698500, 6],
        [0.276839, 4.915332, 6],
        [1.366707, 7.783169, 6],
    ],
)
result = polymer.reconstruct_periodic_bonds(backend="molgr")
print(result.ok, result.converged)
print([(a.repeats[0], a.offset[0], a.cap_count) for a in result.attempts])
recovered = result.require_success()
print([(b.image_shift, b.bond_order) for b in recovered.topology.neighbors(0) if b.j == 1])
```

??? example "Output"

    ```text
    True True
    [(3, 0.0, 2), (3, 0.5, 4), (5, 0.0, 2), (5, 0.5, 4)]
    [((-1, 0, 0), 1.0), ((0, 0, 0), 2.0)]
    ```

Each tuple on the second line gives the number of cells along **a**, the fractional cut offset
and the total number of cap hydrogens. Cutting a long bond adds two hydrogens to the cluster.
Cutting a short bond adds four. Both cuts give the same intercell single bond and intracell double
bond at three and five cells. The caps stay in the finite calculation. For each real bond, MolOP
subtracts the two endpoints' integer translations relative to the original coordinates to recover
`image_shift`. This preserves the original site order and properties even for unwrapped coordinates.

### Two-dimensional triazine framework CTF-FUM {#ctf-fum}

[![CTF-FUM viewed along c. Two vinylene double bonds connect the triazine rings to neighboring images at +a and −b.](../../assets/examples/ctf-fum.svg)](../../assets/examples/ctf-fum.svg)

Looking down **c** at the first layer, blue nitrogen and dark carbon atoms alternate around
each triazine ring. White dots represent hydrogens. Of the three `–CH=CH–` bridges, the
double bond `14–17` lies within the cell, `13–16` reaches `+a` and `12–15` reaches `−b`.
Following bonds takes you to cells along **a** and **b**. The cell repeats along **c**
as well, but no covalent bond joins the layers. The 48 atoms form two independent
`layer` components, each of dimension 2.

[Download both layers](../../assets/examples/ctf-fum.xyz). The coordinates are the initial CP2K
geometry of `16370N2` in the [Materials Cloud dataset](https://doi.org/10.24435/materialscloud:5q-jt)
by Ongari et al., converted to extended XYZ under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
MolGR supplied the bond orders in the drawing.

### Three-dimensional network with biphenyl bridges {#biphenyl-network}

[![Biphenyl bridges link tetrahedral carbons 0 and 1 within the primitive cell and through three single bonds to images at −a, −b and −c.](../../assets/examples/biphenyl-network.svg)](../../assets/examples/biphenyl-network.svg)

In this idealized model, biphenyl bridges connect tetrahedral carbons. Each primitive cell
contains two tetrahedral carbons, eight benzene rings and 32 hydrogens. White dots mark hydrogen atoms
in the cell and in neighboring images. From carbon 0, one bridge reaches carbon 1 in the
same cell. The other three reach
its `−a`, `−b` and `−c` images. Each crossing is a single bond between two rings.
The three independent translations give one `network` component.

[Download the network coordinates](../../assets/examples/biphenyl-network.xyz). This model uses
idealized bond lengths without geometry optimization. All three extended XYZ files include the
cell, periodic axes and all hydrogens. Save them in the current directory to reproduce the
dimensions and counts of crossing bonds.

```python
from molop import AutoFileParser

for name in ("polyacetylene", "ctf-fum", "biphenyl-network"):
    frame = AutoFileParser(f"{name}.xyz")[0]
    structure = frame.reconstruct_periodic_bonds().require_success()
    kinds = [c.kind for c in structure.topology.components]
    crossing = sum(any(b.image_shift) for b in structure.periodic_bonds)
    print(name, kinds, structure.topology.dimensionality, crossing)
```

??? example "Output"

    ```text
    polyacetylene ['chain'] 1 1
    ctf-fum ['layer', 'layer'] 2 4
    biphenyl-network ['network'] 3 3
    ```

### Options and frame updates

`molop.reconstruct_periodic_bonds(polymer, ...)` and the structure method both return a
`PeriodicReconstructionResult`. On a frame, `frame.reconstruct_periodic_bonds(...)` updates
`frame.periodic_bonds` only when `result.ok` is true. Set `inplace=False` to preview the result.
Both calls preserve the finite molecular graph, energies and forces.

| Optional keyword | Default | Behavior |
| --- | --- | --- |
| `backend`, `molgr_backend` | `"molgr"`, `None` | Keep `backend="molgr"`. Use `molgr_backend` to select `"cpp"` or `"python"`. By default the frame setting takes precedence over the global configuration. |
| `repeats` | `"auto"` | Start with the smallest odd dimensions covering the central neighbors, or supply three positive odd integers such as `(5, 1, 1)`. Use 1 on nonperiodic axes. |
| `termination` | `"auto"` | Estimate hydrogen counts from known orders, distances and remaining valence. `"hydrogen"` adds one H per cut end. `"none"` leaves the ends open. |
| `check_convergence` | `True` | Compare sizes and available cuts for extended structures. `False` runs just the initial cluster and still checks local periodic equivalence and chemistry. |
| `max_sizes`, `max_atoms` | `3`, `2048` | Positive integer limits on the number of sizes and the atom count per cluster, including caps. |
| `total_charge`, `spin_multiplicity` | `0`, `1` for a structure, frame values otherwise | Integer charge Q and positive integer multiplicity M per input cell. For n copies the charge is nQ and the multiplicity is 1 + n(M − 1), assuming parallel spins and neutral caps. |
| `cutoff`, `scale` | `None`, `None` | Reuse stored connectivity and constrain orders other than 1. If the graph is empty or either keyword is set, search by distance with the same length cutoff and positive dimensionless scale as `infer_bonds()`. |

### Atom limits for large cells

MolOP budgets `max_atoms=2048` atoms per MolGR call, including source atoms, their images
and temporary hydrogens. For example, a 22-atom polymer chain crossing all three lattice
directions would require 2750 atoms in a full 5 × 5 × 5 expansion before capping.

For a neutral singlet with `repeats="auto"`, MolOP switches to bonded neighborhoods if a
full expansion for the first calculation or first convergence comparison would exceed
the budget. It keeps every central site, adds neighbors one shell at a time, completes
small rings within each unfolded cell and includes terminal atoms before capping the cuts.
Each entry in `result.attempts` then reports the number of shells as `shell_depth`.
The `repeats` field gives a bounding box. Use `atom_count` for the actual number of
atoms sent to MolGR, including `cap_count` temporary hydrogens.

Explicit `repeats`, a net charge or a multiplicity above one always require whole cells,
with `shell_depth=None`. To retain larger full expansions, raise `max_atoms` according
to available memory. If the source cell or required neighborhood exceeds the budget,
the result reports failure and preserves the input.

### Interpreting the result

A fully unfolded finite molecule needs one calculation. For an extended structure, each new size
adds one cell on each side of the active axes or one more bonded shell. MolOP also moves the cut for each periodic
component when a distinct cut exists. All tested cuts at two consecutive sizes must agree on
connectivity, bond orders, formal charges and unpaired electron counts. `result.converged`
is `True` on agreement and `False` if the comparison failed. It is `None` when the comparison
is unnecessary, disabled or blocked before expansion. Use `result.ok` to check acceptance.

MolOP rejects sites or periodic images within 0.00001 Å of each other before calling MolGR
because their positions cannot reliably distinguish the sites during projection.
Each projection checks elements, atom order, positions, reverse edges, internal images,
cap attachments, valences, charge and unpaired electrons. Local aromatic rings retain order 1.5.
In a two- or three-dimensional framework, a pore perimeter may itself appear aromatic.
On a perimeter of at least 12 atoms, MolOP checks vinylene bridges (`–CH=CH–`) between
distinct five- or six-membered aromatic rings in the Kekulé form. It preserves aromaticity
in small rings and requires the bridge orders to agree across cuts.
Distances help flag suspect assignments. For example, MolOP rejects an assignment if a higher-order
bond is more than 0.05 Å longer than a lower-order bond between images of the same sites.
Forcing one H per cut end in this example can reverse the single and double bonds.
The result then preserves the input even when individual calculations produced candidates.

```python
trial = polymer.reconstruct_periodic_bonds(termination="hydrogen")
print(trial.ok, trial.converged, trial.structure == polymer)
print(any(a.bonds for a in trial.attempts), bool(trial.issues))
```

??? example "Output"

    ```text
    False False True
    True True
    ```

Inspect `result.issues` for the reasons. Each entry of `result.attempts` includes `bonds`,
`formal_charges`, `radicals`, `issues` and any MolGR `diagnostics`. On success,
`result.structure` contains the new periodic graph. `result.formal_charges` and `result.radicals`
follow input order. `require_success()` raises `ValueError` on failure.

Automatic hydrogen termination targets common main-group covalent bonds. It estimates unknown
multiple bonds only for C–C, C–N and N–N contacts, comparing lengths to other neighbors of the
same element at both ends. Assignments near empirical cutoffs, delocalized
systems and ambiguous cuts may remain unresolved. The model cannot establish metal coordination
or antiparallel spin coupling. On failure, check the hydrogens, periodic axes, connectivity and
electronic state. Supply known orders with `with_bonds(...)`.

## Wrap, replicate and write back to a frame

The second site in this POSCAR lies outside the primary cell. `frame.infer_periodic_bonds(...)`
replaces the frame's periodic bonds. `wrap()` folds only the periodic directions and adjusts each
bond translation to preserve the Cartesian bond vector.

```python
from molop import AutoTextParser

frame = AutoTextParser("""Carbon chain
1
2 0 0
0 8 0
0 0 8
C
2
Direct
0.05 0 0
1.55 0 0
""", parser_detection="poscar")[0]
frame.infer_periodic_bonds(cutoff=1.05)
folded = frame.periodic_structure.wrap()
frame.periodic_structure = folded
print(frame.fractional_coords[:, 0].round(2).tolist())
print([b.image_shift for b in frame.periodic_bonds])
larger = folded.supercell((3, 1, 1))
print(len(larger.atoms), len(larger.periodic_bonds), larger.topology.dimensionality)
```

??? example "Output"

    ```text
    [0.05, 0.55]
    [(-1, 0, 0), (0, 0, 0)]
    6 6 1
    ```

`frame.periodic_structure = folded` requires an unchanged element sequence. Keep atoms of the same
element in their original order as well. This assignment leaves the recorded energies and forces
unchanged. Use `frame.periodic_cell = cell` to replace vectors and periodic axes together.
Direct edits to a frame's elements, physical positions, lattice or periodic axes invalidate its
old periodic bonds. Unit conversions preserve the bonds.

`supercell((na, nb, nc))` returns an independent structure. Sites are grouped by image, with c
varying fastest, then by original atom index. Replication copies site data and remaps bond
endpoints and image shifts. Copies along a nonperiodic axis remain disconnected. Run inference
again on the larger structure to find new contacts.

## Storage and conversion

`structure.kind_labels` retains CP2K atom kinds. `structure.selective_dynamics` holds VASP site
constraints. Each flag indicates whether motion is allowed along the corresponding lattice vector.
For custom columns in `structure.site_properties`, provide one JSON-compatible value per atom in
source order. You can also supply NumPy arrays with one row per atom. The structure copies its
inputs and rejects unordered sets and arrays with masked values.

The following example saves the cell, coordinates, site properties and periodic bonds of `larger`
from the previous section as JSON. All lengths use Å.

```python
from molop import PeriodicStructure

payload = larger.model_dump_json(round_trip=True)
restored = PeriodicStructure.model_validate_json(payload)
print(restored.topology.coordination(0), restored.topology.components[0].kind)
```

??? example "Output"

    ```text
    2 chain
    ```

To retain calculation results, continue to use `frame.model_dump(round_trip=True)` and
`type(frame).model_validate(...)`. Frames keep the flat field layout and include
`periodic_bonds` and `site_properties` only when nonempty. `frame.bonds` and `frame.rdmol` still
describe a finite molecular graph, independent of the periodic bonds. Before converting to a
molecular format such as XYZ, use `frame.check_export("xyz")` to see which fields would be lost.

## Write a periodic structure and read it back

Files, frames and standalone structures support `format_transform` and `check_export`.
Use [POSCAR](formats/poscar.md) for one configuration and [XDATCAR](formats/xdatcar.md) for
a trajectory. Use a [CP2K input](formats/cp2kinp.md) to retain periodicity along just one axis.
With `structure_only=True` the result is a geometry template. Complete the electronic settings
before running it.

Using `s` and `edge` from above, assign a double bond within the cell and a single bond across
the boundary. All three formats preserve the positions. Infer bonds explicitly after reading
each file to check the connectivity of the chain.

```python
from molop import AutoTextParser, PeriodicBond

alternating = s.with_bonds([edge, PeriodicBond(i=0, j=1, bond_order=2)])
for target in ("cp2kinp", "poscar", "xdatcar"):
    options = {"structure_only": True} if target == "cp2kinp" else {}
    text = alternating.format_transform(target, **options)
    copy = AutoTextParser(text)[0]
    assert copy.periodic_bonds == ()
    bonds = copy.infer_periodic_bonds(cutoff=1.05)
    print(target, copy.pbc, copy.periodic_topology.dimensionality, [b.bond_order for b in bonds])
print([b.bond_order for b in alternating.periodic_bonds])
```

??? example "Output"

    ```text
    cp2kinp (True, False, False) 1 [1.0, 1.0]
    poscar (True, True, True) 1 [1.0, 1.0]
    xdatcar (True, True, True) 1 [1.0, 1.0]
    [1.0, 2.0]
    ```

POSCAR and XDATCAR come back with all three axes periodic. The adjacent cells along **b** and
**c** are far enough away that the chain still has dimension 1. To use the original boundary
conditions, restore `copy.pbc = s.pbc` before inferring bonds. Geometry alone cannot recover
the specified double bond. Save the JSON shown above to retain image shifts, bond orders
and custom site properties.
