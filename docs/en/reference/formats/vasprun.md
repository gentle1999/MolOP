# VASP vasprun.xml

<!-- format-support:vasprun -->

Read `vasprun.xml` with `AutoFileParser`. MolOP recognizes tagged names such as
`vasprun.xml-relax` and files ending in `.xml` or `.vasprun`.
To select this read-only format explicitly, pass
`parser_detection="vasprun"`. For VASP text output, see [OUTCAR](vaspout.md).

This example reads the last ionic step of a two-carbon cell under external
pressure. Forces, if present, have one row per atom.

Unpack the [example archive](../../../assets/examples/format-examples.zip) and run the code in `vasp/`.

```python
from molop import AutoFileParser

frame = AutoFileParser("vasprun.xml", only_last_frame=True)[0]
print(frame.atoms)
print(round(frame.energies.total_energy.m_as("eV"), 6))
print(frame.forces.shape)
```

??? example "Example output"

    ```text
    [6, 6]
    -20.247201
    (2, 3)
    ```

Each `calculation` contributes one ionic frame. The reader requires a complete
XML document. It skips bands, density-of-states arrays and response tensors.
A closing XML tag gives no evidence of convergence. Use [OUTCAR](vaspout.md)
to inspect convergence and termination messages.

`energies.total_energy` prefers `energy_sigma_zero`, then `energy_without_entropy`,
then `free_energy`. For calculations with external pressure, the reader subtracts
the pressure-volume term from the ionic totals. Pass `capture_source_evidence=True`
to inspect the original XML values in `frame.energies.observations`.

## Parsing basis

<!-- parsing-basis:start -->

See the [VASP XML specification](https://vasp.at/wiki/Vasprun.xml) and the
[common data model](../data_model.md) for record types and units.

| Data | Source records | Interpretation |
| --- | --- | --- |
| <!-- feature-area:Ionic steps --><!-- parsing-basis:Ionic steps -->Ionic steps | `atominfo`, `incar`, `parameters`, `calculation/structure` | Read species in atom order and masses by type when available. Multiply fractional position rows by that step's `cell` matrix to get Cartesian `coords` in Å. All three `pbc` flags are true. |
| <!-- feature-area:Energies and forces --><!-- parsing-basis:Energies and forces -->Energies and forces | `calculation/energy`, `scstep/energy`, `forces`, `stress` and `dos/i` named `efermi` | The ionic free energy includes a [pressure term](https://vasp.at/wiki/PSTRESS). To handle [older XML energy labels](https://vasp.at/forum/viewtopic.php?p=19242), use energy differences from the last SCF cycle before the ionic total when available. Keep force signs in eV/Å, stress in kbar and Fermi energy in eV. Omit full stress for `ISIF=0` or `1`. |

<!-- parsing-basis:end -->
