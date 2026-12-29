# Open Babel fallback reader

<!-- format-support:openbabel-fallback -->

| Item | Value |
| ---- | ----- |
| Format ID | `openbabel-fallback` in the support matrix, `openbabel` at runtime |
| Extensions | Unrecognized extensions, subject to installed Open Babel plugins |
| Read | Yes |
| Write | No |
| Registry role | Special fallback reader |
| Data level | Geometry or a molecular graph, depending on the record |

When no named reader matches a disk file, MolOP tries locally installed Open Babel
input plugins. Save a copy of the [polyacetylene XYZ file](../../../assets/examples/polyacetylene.xyz)
as `molecule.unknown` to see how MolOP detects the file contents.

```python
from molop import AutoFileParser

parsed = AutoFileParser("molecule.unknown")
print(parsed.detected_format_id, len(parsed[-1].atoms))
```

??? example "Example output"

    ```text
    xyz 4
    ```

The reader returns one molecule, the first by default or the last with
`only_last_frame=True`. Disk inputs return `OpenBabelFileDisk` and
`OpenBabelFileFrameDisk`, subclasses of `XYZFileDisk` and `XYZFileFrameDisk`.
Text and bytes with recognizable MOL2 or PDB headers can select this reader
automatically. Set `parser_detection="openbabel"` in `AutoTextParser` or
`AutoBytesParser` to request it explicitly.

## Information retained by record type

| Source | Graph and atom data |
| ------ | ------------------- |
| SDF/MOL, SMILES and CML | The corresponding readers preserve supplied bonds, formal charges and stereochemistry. |
| MOL2 | Atom IDs and `BOND` records specify connectivity. `UNITY_ATOM_ATTR` can provide formal charges. Partial charges in atom rows are not used as formal charges. Parsing fails if missing hydrogens or charges prevent preservation of aromatic rings. |
| PDB | `CONECT` records use atom serial numbers. The reader combines model-local and shared tables. An absent table leaves geometry and available formal charges. A partial table contributes only its listed bonds. |
| Disk files with the `.inchi` extension | Open Babel supplies the graph when its InChI plugin is installed. Otherwise RDKit reads the selected InChI and keeps explicit hydrogen atoms. |
| XYZ and other geometry records | Elements, coordinates and available electronic state are retained. Plugin guesses based on distances do not count as supplied bonds. |

Explicit alternating single and double bonds in PDB and MOL2 keep their
original orders. MOL2 `ar` ring bonds stay aromatic. MOL2 hydrogens stay
implicit when normal valence accounts for the count supplied by the plugin.
CML and SDF exports retain these distinctions.

The optional integers `total_charge` and `total_multiplicity` can override a
geometry's state. Overrides that conflict with a supplied graph raise an error.
For loaded XYZ, SDF, SMILES, CML, MOL2 and PDB documents, the reader can locate
the selected record in the original text. If a plugin exposes only the entire
document, the source span covers the document.

| Feature | Support | Scope | Limits |
| ------- | ------- | ----- | ------ |
| <!-- feature-area:Unknown-extension fallback -->Reading unknown extensions | Partial | Keeps the detected format, selected geometry, state and verifiable graph. | Reads one molecule. Available formats depend on the installed plugins. |

## Property sources and reading conventions

<!-- parsing-basis:start -->

The table maps file contents to MolOP data. See [data containers and cross-QM
semantics](../data_model.md) for shared units, indices and missing values.

See [Open Babel Pybel](https://openbabel.org/docs/UseTheLibrary/Python_Pybel.html),
[MOL2](https://openbabel.org/docs/FileFormats/Sybyl_Mol2_format.html) and
[PDB connectivity records](https://www.wwpdb.org/documentation/file-format-content/format33/sect10.html).

| Property | File marker or data source | Reading or writing convention |
| -------- | -------------------------- | ----------------------------- |
| <!-- parsing-basis:Unknown-extension fallback -->Reading unknown extensions | Detected format, atom table, `BOND` and `CONECT` | Reads explicit connectivity from the source record. A geometry alone can still request graph inference on demand. |

<!-- parsing-basis:end -->
