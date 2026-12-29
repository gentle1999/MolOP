# ORCA Hessian and vibrations

<!-- format-support:orcahess -->

`orcahess` reads ORCA text files (`.hess`) beginning with `$orca_hessian_file`.
Read the file directly or use `AutoFileParser("water.out", sidecars=True)` to
attach the adjacent `water.hess` to the last frame of the [ORCA output](orcaout.md).

Unpack the [example archive](../../../assets/examples/format-examples.zip) and run the code in `orca/`.

```python
from molop import AutoFileParser

frame = AutoFileParser("water.hess")[0]
print(frame.hessian.shape)
if frame.vibrations is not None:
    print(frame.vibrations.source_mode_indices)
    print(frame.vibrations.frequencies.m_as("cm^-1"))
```

??? example "Example output"

    Water has nine Cartesian coordinates. The first six modes in this file are
    projected translations and rotations with zero frequencies.

    ```text
    (9, 9)
    [6, 7, 8]
    [1567.610851 3467.698182 3651.462209]
    ```

Both axes of `hessian` use the source atom order with x, y and z for each
atom. The reader preserves small asymmetries from numerical differentiation.
`only_extract_structure=True` keeps coordinates and atomic masses and skips
the matrices and spectra. If the file lacks vibrational tables, the reader
leaves these properties empty without diagonalizing the Hessian.

`frame.thermal_informations.frequency_scale_factor` records the scale factor
when present. The stored frequencies already include this factor. An isolated
atom with all three translations projected out has no `frame.vibrations`.
When the file contains a Raman spectrum, `vibrations.raman_activities` and
`vibrations.raman_depolarization_ratios` follow the same mode order.

## Parsing basis

<!-- parsing-basis:start -->

The [ORCA vibrational analysis manual](https://www.faccts.de/docs/orca/6.1/manual/contents/spectroscopyproperties/vibrations.html) describes frequencies and normal modes. See the [common data model](../data_model.md) for fields and units.

| Data | Source records | Interpretation |
| --- | --- | --- |
| <!-- feature-area:Geometry and Hessian --><!-- parsing-basis:Geometry and Hessian -->Geometry and Hessian | `$atoms`, `$hessian`, `$charge`, `$multiplicity`, `$act_energy` | Convert coordinates from bohr to Å. Assemble the full `3N × 3N` matrix by column index in `hartree / bohr**2`. Omit a zero placeholder energy. |
| <!-- feature-area:Vibrations, IR and Raman --><!-- parsing-basis:Vibrations, IR and Raman -->Vibrations, IR and Raman | `$vibrational_frequencies`, `$frequency_scale_factor`, `$normal_modes`, `$ir_spectrum`, `$raman_spectrum` | Align frequencies, displacements and spectra by mode index and retain imaginary modes. Read `Int` in `km/mol` from five- and six-column IR spectra. Raman activities use `Å⁴/amu` and depolarization ratios are dimensionless. |

<!-- parsing-basis:end -->
