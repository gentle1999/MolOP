# CML Writer

<!-- format-support:cml -->

| Item | Value |
| ---- | ----- |
| Format ID | `cml` |
| Extensions | `.cml` |
| Read | No |
| Write | Yes |
| Registry role | File writer, frame writer |
| Data level | Graph |

Chemical Markup Language writer backed by RDKit or OpenBabel molecule rendering.

Download the [shared ORCA example](../../../assets/examples/water_mp2.out), then run:

```python
from molop import AutoParser

frame = AutoParser("water_mp2.out", n_jobs=1)[0][-1]
cml_text = frame.format_transform("cml")
print(cml_text.splitlines()[0])
```

??? example "Output"

    ```text
    <?xml version="1.0" encoding="utf-8"?>
    ```

For multiple frames, the default output is one XML document with one molecule per
selection. Each molecule has distinct atom and bond identifiers, including when
the same frame is selected twice. Use `embed_in_one_file=False` for a standalone
document per frame. No CML reader is currently registered.

The default `engine="rdkit"` writes Marvin XML. For standard CML, use
`engine="openbabel"`. If the installed Open Babel build lacks its CML writer,
MolOP emits a `RuntimeWarning` and uses RDKit's `MolToCMLBlock` on the same
graph. Errors from an available Open Babel writer still propagate.

| Feature | Support | Scope | Limits |
| ------- | ------- | ----- | ------ |
| <!-- feature-area:File and frame writer -->File and frame writing | Supported | Selected-frame file rendering, negative frame index selection, separate selected-frame blocks, and single-frame rendering through the registry. | No CML reader is registered. |
| <!-- feature-area:Rendering engines and validation -->Rendering backends and format differences | Supported | RDKit-backed default rendering, OpenBabel-backed rendering, frame-less file rejection, and unsupported-engine diagnostics. | Requires a recoverable RDKit or OpenBabel molecule; arbitrary XML/CML source preservation is not covered. |

## Data sources and writing conventions

<!-- parsing-basis:start -->

The table maps file contents to MolOP data. See [data containers and cross-QM
semantics](../data_model.md) for shared units, indices and missing values.

References: [RDKit file API](https://www.rdkit.org/docs/source/rdkit.Chem.rdmolfiles.html); [Open Babel formats](https://openbabel.org/docs/FileFormats/Overview.html).

| Property | File marker or data source | Reading or writing convention |
| -------- | -------------------------- | ----------------------------- |
| <!-- parsing-basis:File and frame writer -->File and frame writing | `Selected graph-capable frame`; `atom/bond/charge/coordinate fields`; `engine XML serializer` | Writer only: graph/coordinates are existing or reconstructed model fields, not read observations. The writer groups selected molecules under one root or emits one document per frame. |
| <!-- parsing-basis:Rendering engines and validation -->Rendering backends and format differences | `RDKit MolToMrvBlock`, `Open Babel omol.write("cml")`, `RDKit MolToCMLBlock` | Validate the engine and graph. Marvin XML and standard CML have different document structures. |

<!-- parsing-basis:end -->
