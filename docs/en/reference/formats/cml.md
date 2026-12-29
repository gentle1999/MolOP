# CML structures

<!-- format-support:cml -->

| Item | Value |
| ---- | ----- |
| Format ID | `cml` |
| Extensions | `.cml`, `.xml` |
| Read | Yes |
| Write | Yes |
| Registry role | Reader, file writer, frame writer |
| Data level | Molecular graph or geometry on input, molecular graph required on output |

A Chemical Markup Language (CML) document can supply the molecular graph directly.
When a bond table is present, MolOP matches atom IDs and reads the declared bonds
and orders. The frame reports `topology_reconstruction_status == "provided"`.
Graph writers reuse that graph.

## Read a molecule

Use `AutoFileParser(path)` for a file, `AutoTextParser(text)` for a string or
`AutoBytesParser(data)` for bytes. All three default to `parser_detection="auto"`.
MolOP recognizes `cml` and `molecule` as XML root elements. Automatic detection
reserves the filename `vasprun.xml` for [VASP](vasprun.md). Set
`parser_detection="cml"` to select the CML reader explicitly.

A read returns one frame, available at `[0]`. It selects the first outer
`molecule` by default or the last with `only_last_frame=True`. Separate
components within the same outer molecule belong to the same frame.
Conflicting integer overrides for `total_charge` or `total_multiplicity` raise
a parse error when the frame has a supplied graph.

| Source | Information in the frame |
| ------ | ------------------------ |
| `atomArray`, `atom` | Atoms follow document order. `atomRefs2` uses IDs and `frame.bonds` uses zero-based indices. |
| `x3`, `xyz3`, `x2`, `xy2` | MolOP prefers 3-D Cartesian coordinates and sets the third column to zero for 2-D drawings. |
| `xFract`, `yFract`, `zFract` | Fractional coordinates require six `scalar` elements in the molecule's `crystal`. Label them with `title` or list them in this order — `a`, `b`, `c` in Å and `alpha`, `beta`, `gamma` in degrees. The frame stores Cartesian coordinates. CML export omits the cell. |
| `bondArray`, `bond` | Single, double, triple, aromatic and dative bonds retain their orders. Explicit alternating orders remain distinct. Duplicate bonds, self-bonds and unresolved references raise errors. |
| `formalCharge`, `spinMultiplicity` | `formal_charges` follows atom order. `charge` and `multiplicity` refer to the whole molecule. |
| `hydrogenCount` | Standard CML includes bonded hydrogen atoms in this count. MolOP subtracts them to avoid double counting. Marvin XML counts only hydrogens without atom entries. |
| `atomParity`, `bondStereo` | Tetrahedral and alkene configurations follow the ordered references. Explicit assignments take precedence over coordinates. `frame.rdmol` also retains isotopes and hydrogen counts. |
| `x2`, `y2` or `x3`, `y3`, `z3` | Coordinates are in ångströms. A 2D drawing has a zero third component. Without coordinates, `coords.shape` is `(0, 3)`. |

For an element and coordinate table alone, a graph writer can request inference
when needed. An explicit empty `<bondArray/>` declares disconnected atoms.
Implicit hydrogens have no separate indices or positions. Check the original
3D coordinates before using the frame for a calculation.

For a [wedge or hatch](https://www.xml-cml.org/convention/molecular), the
first atom in `bondStereo` is the sharp end even if the parent `bond` lists
the atoms in reverse order. Without coordinates or `atomParity`, MolOP
retains the direction and leaves the absolute configuration unassigned.

## Check a double bond and its hydrogen counts

This ethene record has no coordinates. `check_export` selects the `graph`
path. The reread graph contains two carbons connected by a double bond, each
with two implicit hydrogens.

```python
from molop import AutoTextParser

xml = """<molecule>
  <atomArray>
    <atom id="b" elementType="C" hydrogenCount="2"/>
    <atom id="a" elementType="C" hydrogenCount="2"/>
  </atomArray>
  <bondArray><bond atomRefs2="b a" order="D"/></bondArray>
</molecule>"""

frame = AutoTextParser(xml)[0]
plan = frame.check_export("cml")
again = AutoTextParser(frame.format_transform(plan))[0]
print(frame.topology_reconstruction_status, plan.writer_modes)
print(again.to_SMILES(), again.bonds)
assert again.formal_charges == [0, 0]
assert [a.GetNumImplicitHs() for a in again.rdmol.GetAtoms()] == [2, 2]
```

??? example "Output"

    ```text
    provided ('graph',)
    C=C [(0, 1, 2, 0)]
    ```

## What a graph writer needs {#graph-inputs}

CML, [SDF](sdf.md) and [SMILES](smi.md) can use either of two sets of frame data.
Check `plan.writer_modes` to see which one applies.

- `graph` uses a supplied `rdmol`, `omol` or a complete set of `atoms` (or
  `atom_symbols`), `bonds`, `formal_charges` and `formal_num_radicals`.
  This path does not require coordinates.
- `infer` needs elements, Cartesian `coords`, `charge` and `multiplicity` on the frame.
  Set the electronic state on the frame before calling `check_export`. These writers
  do not accept `charge=` or `multiplicity=`. Preflight checks the inputs.
  Reconstruction, if needed, runs during `format_transform` and may fail.

For a periodic system, check that the graph represents a complete finite molecule.
Without such a graph, known cross-cell bonds cause preflight to report a missing
`graph`. If the frame has only geometry and periodic axes, the search for periodic
contacts runs at execution. Use [periodic structure JSON](../periodic.md) to keep
the image shifts.

## Read back an export

Download the [ORCA water example](../../../assets/examples/water_mp2.out) and
run this code in the same directory.

```python
from molop import AutoParser, AutoTextParser

frame = AutoParser("water_mp2.out", n_jobs=1)[0][-1]
cml_text = frame.format_transform("cml")
print(frame.atom_symbols)

restored = AutoTextParser(cml_text, parser_detection="cml")[0]
print(restored.topology_reconstruction_status, len(restored.bonds), restored.charge, restored.multiplicity)
```

??? example "Output without the progress bar"

    ```text
    ['O', 'H', 'H']
    provided 2 0 1
    ```

## Write one or more frames

File export defaults to the last frame (`frame=-1`). Use `frame="all"` or a
list of indices to select multiple frames. By default, one XML document contains
the molecules in selection order. Atom and bond identifiers stay distinct even
if you select a frame twice. To read each molecule back separately, use
`embed_in_one_file=False` and parse each returned document.

The default `engine="rdkit"` writes Marvin XML. On Windows, RDKit is the only
CML output engine. Calling `check_export("cml", engine="openbabel")` on Windows
returns a failed report. Direct conversion also fails before rendering.

On Linux and macOS, use `engine="openbabel"` to write standard CML. If Open Babel
lacks the CML writer, MolOP issues a `RuntimeWarning` and uses RDKit's
`MolToCMLBlock` when available. Errors from an installed writer still propagate.

RDKit may draw a 2D structure for a graph with no coordinates when writing
Marvin XML. MolOP marks the drawing with `MolOP_GENERATED_2D`. Reading the
unchanged drawing restores a frame with no coordinates. MolOP keeps edited
coordinates as new geometry.

When a drawing or 3D coordinates could imply an unintended alkene assignment,
a crossed bond suppresses the inference. `MolOP_STEREO_NONE` distinguishes
this drawing hint from an explicitly unknown configuration in the source.

For zero, quadruple or unspecified orders, MolOP warns and uses RDKit's
standard CML writer. Additional `scalar` elements record coordination
stereo (`MolOP_COORDINATION_STEREO`) and bracket hydrogens
(`MolOP_EXPLICIT_H_COUNT`). Other applications may ignore those annotations
or change dative bonds and spin coupling.

When all selected graphs are available, `check_export("cml")` can report
`cml_coordination` and `cml_spin` during preflight. If graph inference is
needed, inspect `warnings` on `format_transform(plan, return_report=True)`.
[SDF](sdf.md) is another option for exchanging coordination structures.

| Feature | Support | Scope | Limits |
| ------- | ------- | ----- | ------ |
| <!-- feature-area:Reader -->Reading | Partial | Reads elements, coordinates, bonds, formal charges, hydrogen counts and stereo from files, text and bytes. | Returns one outer molecule. Arbitrary custom XML metadata is outside the supported fields. |
| <!-- feature-area:File and frame writer -->File and frame writing | Supported | Single frames, negative indices and combined or separate documents. | Writing requires a supplied or recoverable molecular graph. |
| <!-- feature-area:Rendering engines and validation -->Rendering and validation | Supported | MolOP checks the engine and frame selection. Windows supports RDKit only. Linux and macOS also support Open Babel. | The two engines use different XML structures. |

## Data sources and conventions

<!-- parsing-basis:start -->

The [CML molecular convention](https://www.xml-cml.org/convention/molecular)
describes atom and bond references. The CML schema defines
[hydrogen counts](https://intenz.sourceforge.net/intenz-xml/xsdocs/schemas/cmlreact_xsd/attributeGroups/hydrogenCount.html)
and [tetrahedral parity](https://intenz.sourceforge.net/intenz-xml/xsdocs/schemas/cmlreact_xsd/elements/atomParity.html).
See the [Open Babel CML format](https://openbabel.org/docs/FileFormats/Chemical_Markup_Language.html)
and the [RDKit file API](https://www.rdkit.org/docs/source/rdkit.Chem.rdmolfiles.html).
The [data model](../data_model.md) describes units, indices and missing values.

| Property | File marker or data source | Reading or writing convention |
| -------- | -------------------------- | ----------------------------- |
| <!-- parsing-basis:Reader -->Reading | `molecule`, `atomArray`, `bondArray`, `atomParity`, `bondStereo` | MolOP reads elements and coordinates from the XML atom table. Atom IDs and bonds define the RDKit graph with its charges, hydrogen counts and stereo. Reading requires no Open Babel CML plugin. |
| <!-- parsing-basis:File and frame writer -->File and frame writing | Selected frames and their molecular graphs | MolOP uses supplied or reconstructed graphs and writes one molecule per selection. |
| <!-- parsing-basis:Rendering engines and validation -->Rendering and validation | `MolToMrvBlock`, `omol.write("cml")`, `MolToCMLBlock` | RDKit produces Marvin XML by default. Open Babel and the RDKit fallback produce standard CML. |

<!-- parsing-basis:end -->
