# Q-Chem formatted checkpoint

<!-- format-support:qchemfchk -->

Use `AutoFileParser("job.fchk")[0].wavefunction` to read a standalone checkpoint.
To combine the [output log](https://github.com/cclib/cclib/blob/188089947029a71e51f9c423d84b91bf2d3b41bc/data/QChem/basicQChem6.0/water_hf_solvent_pcm_cpcm.out) and [checkpoint](https://github.com/cclib/cclib/blob/188089947029a71e51f9c423d84b91bf2d3b41bc/data/QChem/basicQChem6.0/water_hf_solvent_pcm_cpcm.fchk)
for the same calculation, save both files together and pass `sidecars=True`.

Unpack the [example archive](../../../assets/examples/format-examples.zip) and run the code in `qchem/`.

```python
from molop import AutoFileParser

calc = AutoFileParser("water_hf_solvent_pcm_cpcm.out", sidecars=True).calculation
frame = calc.results
print(frame.qm_software, frame.energies.total_energy.m_as("hartree"))
print(frame.wavefunction.coefficients.shape)
print([s.kind for s in calc.sources_for("wavefunction.coefficients")])
```

??? example "Example output"

    ```text
    Q-Chem -74.9676848576
    (7, 7)
    ['qchemfchk']
    ```

The matrix has one row per orbital and one column per basis function.
When the basis and coefficients are complete, use `frame.format_transform("molden")`
or `frame.format_transform("wfn")` to export the wavefunction.

Q-Chem and Gaussian share the extensions `.fchk`, `.fch` and `.fck`.
Use automatic detection to identify the producer. A checkpoint previously
identified as [Gaussian](g16fchk.md) can now have `source_format="qchemfchk"`.
If the source lacks program-specific records, `qm_software` stays empty.
A checkpoint can omit energy and termination data. Read the [Q-Chem log](qchemout.md)
for those fields.

For Gaussian-style `NBond` and `IBond` blocks, `frame.gaussian_connectivity`
retains neighbor pairs and available orders. The same [connectivity rules](g16fchk.md#connectivity)
apply to standalone checkpoints and sidecars.

## Parsing basis

<!-- parsing-basis:start -->

The [Q-Chem manual](https://manual.q-chem.com/6.1/qchem_manual.pdf#page=62) describes how to request the checkpoint with `GUI = 2`. See the [common data model](../data_model.md) for fields and units.

| Data | Source records | Interpretation |
| --- | --- | --- |
| <!-- feature-area:Producer and geometry --><!-- parsing-basis:Producer and geometry -->Producer and geometry | `Pure Switching` with `Dipole_Data` or `Core Hamiltonian Matrix`, `Atomic numbers`, `Current cartesian coordinates` | Recognize the Q-Chem record set, preserve the atom order and convert bohr to Å. Read the three `Dipole_Data` components in debye. A header containing only `R`, `U` or `RO` in the method slot identifies the spin treatment. |
| <!-- feature-area:Basis and wavefunction --><!-- parsing-basis:Basis and wavefunction -->Basis and wavefunction | `Shell types`, `Primitive exponents`, `Alpha MO coefficients`, `Overlap Matrix`, `Total SCF Density` | Reconstruct the contracted basis, read each spin channel in MO order and expand packed symmetric matrices. Occupations use the reported electron counts. |
| <!-- feature-area:Companion files --><!-- parsing-basis:Companion files -->Companion files | `Charge`, `Multiplicity`, coordinates, basis and orbital energies | Check shared data against the log, allowing for printed precision. Conflicts raise an error. Only the final geometry receives matching data. |

<!-- parsing-basis:end -->
