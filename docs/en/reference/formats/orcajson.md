# ORCA wavefunction JSON

<!-- format-support:orcajson -->

`orcajson` reads the `Molecule` object exported by `orca_2json`. If you have
the [ORCA output](orcaout.md), `AutoFileParser("ion.out", sidecars=True)`
also reads the adjacent `ion.json`. You can read the export on its own.
Binary `.gbw` files and JSON property summaries alone are unsupported.

Unpack the [example archive](../../../assets/examples/format-examples.zip) and run the code in `orca/`.

```python
from molop import AutoFileParser

frame = AutoFileParser("ion.json")[0]
wf = frame.wavefunction
if wf is not None:
    print(frame.charge, frame.multiplicity)
    print(wf.coefficients.shape, wf.electron_count)
    print(sorted(wf.density_matrices))
```

??? example "Example output"

    This UHF/STO-3G calculation on a water cation includes total and spin densities.
    Each spin channel has seven orbitals on the same seven basis functions.

    ```text
    1 2
    (14, 7) 9.0
    ['scfp', 'scfr']
    ```

Each row of `wavefunction.coefficients` represents one molecular orbital.
Columns follow the exported AO order. `wavefunction.source_indices` starts at
zero within each spin channel. The export options determine whether `basis`,
`overlap_matrix` and `density_matrices` are available. [Molden](molden.md) and
[WFN](wfn.md) share the same [wavefunction model](../data_model.md).

## Parsing basis

<!-- parsing-basis:start -->

The [ORCA 6.1 orca_2json manual](https://www.faccts.de/docs/orca/6.1/manual/contents/utilitiesvisualization/orca_2json.html) describes export options. See the [common data model](../data_model.md) for fields and units.

| Data | Source records | Interpretation |
| --- | --- | --- |
| <!-- feature-area:Molecule and populations --><!-- parsing-basis:Molecule and populations -->Molecule and populations | `Atoms`, `CoordinateUnits`, `Charge`, `Multiplicity`, `HFTyp` | Read elements, coordinates, Mulliken and Löwdin charges and spin populations by atom index. Convert the declared coordinate units to Å. |
| <!-- feature-area:Wavefunction and AO matrices --><!-- parsing-basis:Wavefunction and AO matrices -->Wavefunction and AO matrices | `Basis`, `BasisFunctions`, `MolecularOrbitals`, `S-Matrix`, `Densities` | Read real coefficients, energies, occupations, symmetry labels and AO matrices. Unrestricted orbitals use equally sized alpha and beta blocks. Auxiliary bases and higher-order density tensors are excluded. |

<!-- parsing-basis:end -->
