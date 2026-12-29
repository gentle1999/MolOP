# engrad energy and gradient

<!-- format-support:engrad -->

Both [ORCA](orcaout.md) and [xTB](xtbout.md) can write `.engrad` files.
MolOP recognizes both `job.engrad` and the bare filename `engrad`.
When you read the file alone, its format ID is `engrad` and `qm_software`
is empty. For the method or program version, use
`AutoFileParser("job.out", sidecars="job.engrad")` to read the log and its gradient file together.

Unpack the [example archive](../../../assets/examples/format-examples.zip) and run the code in `xtb/`.

```python
from molop import AutoFileParser

frame = AutoFileParser("radical.engrad")[0]
print(frame.energies.total_energy.m_as("hartree"))
print(frame.forces.shape)
```

??? example "Example output"

    Each atom has three force components.

    ```text
    -75.961409123462
    (3, 3)
    ```

`only_extract_structure=True` reads just the atoms and coordinates. This format is read-only.

## Parsing basis

<!-- parsing-basis:start -->

The [ORCA manual](https://www.faccts.de/docs/orca/6.1/manual/contents/moleculardynamics/moldyn.html) describes `Dump EnGrad`. See the [common data model](../data_model.md) for fields and units.

| Data | Source records | Interpretation |
| --- | --- | --- |
| <!-- feature-area:Energy and gradient --><!-- parsing-basis:Energy and gradient -->Energy and gradient | `Number of atoms`, `The current total energy in Eh`, `The current gradient in Eh/bohr` and the final atomic numbers and coordinates | Negate the `3N` gradient components in atom order to obtain `forces` in `hartree / bohr`. Convert coordinates from bohr to Å. |

<!-- parsing-basis:end -->
