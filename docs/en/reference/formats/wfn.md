# WFN wavefunctions

<!-- format-support:wfn -->

The `wfn` reader accepts Gaussian-type `.wfn` text. `AutoMemoryParser` also
accepts strings and bytes. The writer produces fixed-width Gaussian WFN files.
The XML-based WFX format is unsupported.

Unpack the [example archive](../../../assets/examples/format-examples.zip) and run the code in `wavefunction/`.

```python
from molop import AutoFileParser

frame = AutoFileParser("ion.wfn")[0]
wf = frame.wavefunction
print(wf.n_orbitals, wf.n_functions, wf.spin_assignment)
p = wf.basis.functions[0]
print(p.center_index, p.cartesian_powers, wf.coefficients[0, 0])
```

??? example "Example output"

    For the occupied orbitals of a water cation in STO-3G, the file has 9 rows and 21 columns.

    ```text
    9 21 orbital_indices
    0 (0, 0, 0) 4.2267767
    ```

## Shared representation with Molden

Each row of `wf.coefficients` describes one orbital, as in [Molden](molden.md).
Each WFN column corresponds to a Cartesian Gaussian primitive with `primitive_count`
and contraction weight both equal to one. The MO coefficient already includes
primitive normalization and contraction factors. `source_type_code` preserves the
original type number. Two files describing the same orbitals can differ in column
count, basis functions and normalization.

## Occupations and spin

WFN may contain only occupied orbitals. `source_indices` retains the printed numbers.
LUMO information requires virtual orbitals. `spin_assignment` is `reported` for
explicit spin labels. For occupations at most one, a single gap in the indices
that coincides with a drop in energy can identify two spin blocks. This inference
is tagged `orbital_indices`. Other ambiguous assignments stay `unknown`.
`CANMO` coefficients remain available without orbital energies.

## Write a WFN wavefunction

The default includes all available orbitals, including virtuals. The example uses
`occupied_only=True` to keep positive occupations, including fractional ones.
Supply elements and Cartesian positions in the wavefunction orientation
(`standard_coords` for `"standard"`, otherwise `coords`). The `wavefunction` must
provide a Gaussian `basis`, real MO `coefficients`, `occupations` and one effective
nuclear charge per center in `nuclear_charges`. Prefer a Gaussian FCHK when
available because logs print fewer digits.

```python
from molop import AutoFileParser, AutoMemoryParser

frame = AutoFileParser("ion.fchk")[-1]
text = frame.format_transform(
    "wfn", occupied_only=True, file_path="occupied.wfn", write_to_disk=True
)
print(AutoMemoryParser(text)[0].wavefunction.coefficients.shape)
```

??? example "Example output"

    The STO-3G water cation has five occupied alpha and four occupied beta orbitals.
    Each row has 21 primitive coefficients after expansion.

    ```text
    (9, 21)
    ```

The writer expands Cartesian or spherical shells from s through h into Cartesian
primitives. MO coefficients include the contraction and normalization factors.
Each `scale_factor` must be one. Fixed-width fields allow up to 999 atoms.
Values that exceed the field widths raise an error.

The title records charge and multiplicity. Missing orbital energies, total energy
and virial ratio use zero placeholders with `no-mo-energy`, `no-total` and
`no-virial` in the title, respectively. MolOP restores missing values on read.
Other programs may interpret these as actual zeros. The writer appends a
`$MOSPIN` record when spin information is available.

## Parsing basis

<!-- parsing-basis:start -->

See the [common data model](../data_model.md) for fields and units.
The [IOData reader](https://iodata.qcdevs.org/_modules/iodata/formats/wfn.html)
shows the record order. The [PySCF writer](https://pyscf.org/_modules/pyscf/tools/wfn_format.html)
illustrates the orbital records and final energy placeholders.

| Data | Source records | Interpretation |
| --- | --- | --- |
| <!-- feature-area:Centers and Gaussian primitives --><!-- parsing-basis:Centers and Gaussian primitives -->Centers and primitives | `NUCLEI`, `CENTRE ASSIGNMENTS`, `TYPE ASSIGNMENTS`, `EXPONENTS` | Convert center indices to zero-based indices and bohr to Å. Map the printed type number to the Cartesian powers of each primitive. |
| <!-- feature-area:Orbital coefficients and spin --><!-- parsing-basis:Orbital coefficients and spin -->Orbitals and spin | `MO`, `CANMO`, `END DATA`, `$MOSPIN` | Preserve orbital order, occupations and energies in Hartree. Read total energy and virial ratio, skipping the PySCF zero placeholders. |
| <!-- feature-area:Wavefunction export --><!-- parsing-basis:Wavefunction export -->Wavefunction export | `GAUSSIAN`, `MO`, `END DATA` and `$MOSPIN` | Write fixed-width records in bohr and Hartree. Spin codes 1, 2 and 3 denote alpha, beta and shared spatial orbitals. |

<!-- parsing-basis:end -->
