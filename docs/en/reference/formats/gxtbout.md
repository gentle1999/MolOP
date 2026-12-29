# Standalone g-xTB output

<!-- format-support:gxtbout -->

`gxtbout` reads `.out`, `.log`, `.gxtbout` and `.gxtb` logs from the standalone
`gxtb` program. Logs from `xtb --gxtb` use [xtbout](xtbout.md).
`AutoFileParser` distinguishes the banners automatically. Both can report
`frame.method == "g-xTB"`.

Unpack the [example archive](../../../assets/examples/format-examples.zip) and run the code in `gxtb/`.

```python
from molop import AutoFileParser

job = AutoFileParser("stdout.out", sidecars=True)
frame = job[-1]
print(job.source_format, frame.method, frame.charge, frame.multiplicity)
if frame.energies is not None:
    print(frame.energies.total_energy.m_as("hartree"))
```

??? example "Example output"

    A standalone gxtb run on neutral water gives this result.

    ```text
    gxtbout g-xTB 0 1
    -76.43747205
    ```

## Reading the result

Standalone builds usually identify themselves by a build date, preserved as
`qm_software_version`. Each run produces one frame. Single-point, gradient and
numerical frequency results can refer to an external geometry. By default a
filename alone leaves the coordinates empty. The example opts into
[companion files](xtbaux.md). For a concatenated log, add `only_last_frame=True`
to `AutoFileParser` and use companions from the last run.

Even without coordinates, a complete atom table can provide `frame.source_atom_count`
and `frame.source_atomic_numbers`. MolOP uses them to check the count and atom order
in a companion geometry. The table alone leaves `frame.atoms` and `frame.coords` empty.
Vibrational export also requires displacements for that geometry.

`charge_spin_populations.populations["eeq_bc_charges"]` comes from the EEQ-BC
`q` column. `polarizability.dipole` uses the final electronic calculation.
`vibspec` can supply more precise frequencies and `g98.out` can supply normal
mode displacements. Binary restart files and log writing are unsupported.

## Parsing basis

<!-- parsing-basis:start -->

See the [common data model](../data_model.md) for fields and units. The [gxtb 1.1 instructions](https://github.com/grimme-lab/g-xtb/blob/v1.1.0/README.md) and [g-xTB project](https://github.com/grimme-lab/g-xtb) document the two interfaces.

| Data | Source records | Interpretation |
| --- | --- | --- |
| <!-- feature-area:Standalone runs --><!-- parsing-basis:Standalone runs -->Standalone runs | `g-xTB(EEQ BC) version`, `charge`, `nopen`, `total`, `wall time for total` | Retain the build identifier, state and timing. Read total energy in Hartree and multiplicity as `nopen + 1`. |
| <!-- feature-area:Electronic properties --><!-- parsing-basis:Electronic properties -->Electronic properties | `eigenvalues`, `occ.`, `eps`, `q`, Wiberg table, `dipole moment` | Convert orbital eigenvalues from eV to Hartree. Separate alpha and beta indices stay independent. Unprinted bond orders remain unknown. |
| <!-- feature-area:Frequencies and companions --><!-- parsing-basis:Frequencies and companions -->Frequencies and companions | `vibrational frequencies`, `IR intensities`, `vibspec`, `g98.out` | Remove projected leading translations and rotations from the frequency and intensity arrays together. Unnumbered modes have no source indices. |

<!-- parsing-basis:end -->
