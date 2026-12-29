# Molden wavefunctions and vibrations

<!-- format-support:molden -->

The `molden` reader recognizes `[Molden Format]` text in `.molden`, `.moldenin`,
`.moldeninput`, `.mld`, `.molf`, `.molden.inp` and `.molden.input` files.
The exact names `molden`, `molden.inp` and `molden.input` also work. The writer uses the `.molden` extension.

Unpack the [example archive](../../../assets/examples/format-examples.zip) and run the code in `wavefunction/`.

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

## Write a Molden wavefunction

Orbital export needs elements and Cartesian positions in the wavefunction orientation.
Use `standard_coords` when `wavefunction.orientation` is `"standard"` and `coords`
otherwise. The `wavefunction` must provide a Gaussian `basis`, real MO `coefficients`,
`occupations` and one effective nuclear charge per center in `nuclear_charges`.
If the log lists only energies, try `sidecars=True` with a matching Gaussian FCHK
or ORCA molecular JSON file.

```python
from molop import AutoFileParser, AutoMemoryParser

source = AutoFileParser("ion.fchk")
text = source.format_transform("molden", file_path="ion.molden", write_to_disk=True)
print(AutoMemoryParser(text)[0].wavefunction.coefficients.shape)
```

??? example "Example output"

    The STO-3G water cation has seven rows for each of the two spin channels.

    ```text
    (14, 7)
    ```

The default includes all available orbitals. Set `occupied_only=True` to keep only
positive occupations. `[GTO]` supports shells from s through g. If pure and Cartesian
shells share a degree, MolOP writes all shells of that degree in Cartesian form.
When converting [WFN](wfn.md), MolOP uses uncontracted
Cartesian shells because the original contractions are unavailable.

The writer converts ORCA phase conventions and accounts for normalization factors
already present in contraction coefficients. For `basis.normalization="source"`,
it assumes weights on normalized primitives. The writer preserves the source MO norms.
Strict readers may reject data with nonunit norms. For natural orbitals without
energies, `Ene` contains zero and the title marker `no-mo-energy` lets MolOP
restore missing energies on read.

## Vibrations and trajectories

A frequency file can use `[FR-COORD]` as its only geometry. `frame.vibrations` keeps the
reported modes, including imaginary frequencies. A standalone `[GEOMETRIES] XYZ`
sequence produces one frame per geometry. Slater `[STO]` functions and Z-matrix
trajectories are unsupported.

If the frame has a `wavefunction` or `molecular_orbitals.coefficients`, or you set
`occupied_only=True`, the orbital writer reports any missing wavefunction data.
Otherwise, the default writer can use elements, coordinates, frequencies and
Cartesian displacements to export vibrations. MolOP writes `[FREQ]`, `[FR-COORD]` and `[FR-NORM-COORD]` and reports
`vibrations_only`. When infrared intensities are available, `[INT]` can include Raman
activities in a second column. Missing displacements, mass-weighted modes or missing
coordinates in the required orientation prevent a complete vibrational export.

Set `structure_only=True` for geometry alone. Single frames and split files use
`[Atoms] Angs`. Combined trajectories use `[GEOMETRIES] XYZ`. These forms omit
orbitals and vibrations. The boolean options `structure_only` and `occupied_only`
both default to `False` and are mutually exclusive.

## Parsing basis

<!-- parsing-basis:start -->

See the [common data model](../data_model.md) for fields and units. The [Molden format](https://www.theochem.ru.nl/molden/molden_format.html) specifies coordinate, angular and vibrational conventions. [Molden2AIM](https://github.com/zorkzou/Molden2AIM) describes core-electron extensions.

| Data | Source records | Interpretation |
| --- | --- | --- |
| <!-- feature-area:Coordinates and vibrations --><!-- parsing-basis:Coordinates and vibrations -->Coordinates and vibrations | `[Atoms]`, `[FR-COORD]`, `[FREQ]`, `[FR-NORM-COORD]`, `[INT]` | Convert coordinates to Å. Read frequency coordinates and displacements in bohr. Match IR intensities and optional Raman activities by frequency row. |
| <!-- feature-area:Basis and orbitals --><!-- parsing-basis:Basis and orbitals -->Basis and orbitals | `[GTO]`, angular flags, `[MO]`, `[Core]` and `[Pseudo]` | Use bohr⁻² for exponents and Hartree for energies. A basis without MOs has zero coefficient rows. The normalization tag is `source` if the convention is unclear. |
| <!-- feature-area:Wavefunction export --><!-- parsing-basis:Wavefunction export -->Wavefunction export | `[Atoms]`, `[GTO]`, angular flags and `[MO]` | Write coordinates in bohr and columns in Molden order. Spatial orbitals use the Alpha label with their full occupations. |

<!-- parsing-basis:end -->
