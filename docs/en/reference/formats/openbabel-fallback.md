# OpenBabel Fallback

<!-- format-support:openbabel-fallback -->

| Item | Value |
| ---- | ----- |
| Format ID | `openbabel-fallback` in the support matrix; runtime reader reports `openbabel` |
| Extensions | Unknown extension path, then OpenBabel-supported candidate formats |
| Read | Yes |
| Write | No |
| Registry role | Special fallback reader |
| Data level | Coordinates |

Fallback reader for unknown extensions when OpenBabel can parse the source file.

```python
from molop import AutoParser

parsed = AutoParser("molecule.unknown")[0]
print(parsed.detected_format_id, len(parsed[-1].atoms))
```

??? example "Output contract"

    The first value is the detected format ID, such as `xyz`. The second is the atom count.

The `openbabel` reader returns one molecule, the first by default or the last with
`only_last_frame=True`. Explicit `total_charge` and `total_multiplicity` override the detected values.
Available formats depend on the local OpenBabel installation.

| Feature | Support | Scope | Limits |
| ------- | ------- | ----- | ------ |
| <!-- feature-area:Unknown-extension fallback -->Reading unknown extensions | Partial | Unknown extensions can be read through OpenBabel-compatible formats and converted to an XYZFile/XYZFileFrame model with detected format ID persistence and coordinates for the selected molecule. | Only one molecule is converted to the coordinate level. Available formats depend on OpenBabel. |

## Property sources and reading conventions

<!-- parsing-basis:start -->

The table maps file contents to MolOP data. See [data containers and cross-QM
semantics](../data_model.md) for shared units, indices and missing values.

References: [Open Babel Pybel API](https://openbabel.org/docs/UseTheLibrary/Python_Pybel.html).

| Property | File marker or data source | Reading or writing convention |
| -------- | -------------------------- | ----------------------------- |
| <!-- parsing-basis:Unknown-extension fallback -->Reading unknown extensions | Open Babel format detection and the selected molecule from `pybel.readfile` | Retain detected format ID and the selected molecule’s XYZ geometry/charge/spin projection. Only the coordinate-level model fields are transferred; graph and arbitrary properties are not claimed preserved; behavior depends on the installed Open Babel plugin. |

<!-- parsing-basis:end -->
