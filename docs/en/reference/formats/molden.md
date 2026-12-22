# Molden wavefunctions and vibrations

<!-- format-support:molden -->

The `molden` reader recognizes `[Molden Format]` text in `.molden`, `.moldenin`,
`.moldeninput`, `.mld`, `.molf`, `.molden.inp` and `.molden.input` files.
The exact names `molden`, `molden.inp` and `molden.input` also work. Reading only.

```python
from molop import AutoFileParser

frame = AutoFileParser("water.molden")[0]
wf = frame.wavefunction
if wf is not None and wf.n_orbitals:
    print(wf.coefficients.shape, wf.spins[0])
    ao = wf.basis.functions[0]
    print(ao.center_index, wf.basis.exponents[ao.primitive_slice])
```

??? example "Example output"

    For a PySCF STO-3G water calculation, the first column uses three primitives.

    ```text
    (7, 7) alpha
    0 [130.70932 23.808861 6.4436083] / bohr ** 2
    ```

## Orbitals and basis functions

`wf.coefficients[i, j]` is the coefficient of basis function `j` in orbital `i`.
Both indices start at zero. An `sp` shell uses the same exponents for separate
s and p contractions. The three p directions share a radial slice. Flags such as
`[5D]`, `[7F]`, `[5D10F]` and `[9G]` control the angular functions.
Sparse entries use explicit column indices. Repeated or out-of-range indices raise an error.

A doubly occupied spatial orbital may have the label `Spin=Alpha`. Check
`wf.spin_resolved` before separating spin channels. `frame.atoms` identifies elements
and `wf.nuclear_charges` retains effective charges when present.
Some exports omit core electrons. Supply `total_charge` and `total_multiplicity`
when the electronic state is ambiguous.

## Vibrations and trajectories

A frequency file can use `[FR-COORD]` as its only geometry. `frame.vibrations` keeps the
reported modes, including imaginary frequencies. A standalone `[GEOMETRIES] XYZ`
sequence produces one frame per geometry. Slater `[STO]` functions and Z-matrix
trajectories are unsupported.

## Parsing basis

<!-- parsing-basis:start -->

See the [common data model](../data_model.md) for fields and units. The [Molden format](https://www.theochem.ru.nl/molden/molden_format.html) specifies coordinate, angular and vibrational conventions. [Molden2AIM](https://github.com/zorkzou/Molden2AIM) describes core-electron extensions.

| Data | Source records | Interpretation |
| --- | --- | --- |
| <!-- feature-area:Coordinates and vibrations --><!-- parsing-basis:Coordinates and vibrations -->Coordinates and vibrations | `[Atoms]`, `[FR-COORD]`, `[FREQ]`, `[FR-NORM-COORD]`, `[INT]` | Convert coordinates to Å. Read frequency coordinates and displacements in bohr. Match IR intensities and optional Raman activities by frequency row. |
| <!-- feature-area:Basis and orbitals --><!-- parsing-basis:Basis and orbitals -->Basis and orbitals | `[GTO]`, angular flags, `[MO]`, `[Core]` and `[Pseudo]` | Use bohr⁻² for exponents and Hartree for energies. A basis without MOs has zero coefficient rows. The normalization tag is `source` if the convention is unclear. |

<!-- parsing-basis:end -->
