# Q-Chem output

<!-- format-support:qchemout -->

Use `AutoFileParser` for a Q-Chem single point, optimization or harmonic frequency job.
The reader recognizes Q-Chem headers in `.out`, `.log`, `.qcout` and `.qchemout` files.
The [water example](https://github.com/cclib/cclib/blob/188089947029a71e51f9c423d84b91bf2d3b41bc/data/QChem/basicQChem5.4/water_mp2.out) reports an SCF energy before the MP2 result.

```python
from molop import AutoFileParser

job = AutoFileParser("water_mp2.out")
frame = job.calculation.results
print(frame.qm_software, frame.method, frame.basis_set)
print(frame.energies.reference_energy.m_as("hartree"))
print(frame.energies.total_energy.m_as("hartree"))
```

??? example "Example output"

    ```text
    Q-Chem MP2 STO-3G
    -74.9643287618
    -75.00228214
    ```

For an optimization, iterate over `job` to get the geometry, energy and forces at each step.
Use `only_last_frame=True` to keep just the last geometry. In a batch job,
`job.calculation.stages` keeps the stages separate. If the last stage ends before
printing a geometry, `job.calculation.results` is `None`.

Check both `frame.status.scf_converged` and `frame.status.normal_terminated`.
A converged SCF can precede an error or a truncated log. A missing termination
marker leaves the second field at `None`.

For orbital coefficients, pass `sidecars=True` to read a matching
[Q-Chem formatted checkpoint](qchemfchk.md). See the [companion file guide](../../guides/parsing.md)
for explicit paths and source tracking.

## Parsing basis

<!-- parsing-basis:start -->

The [Q-Chem output guide](https://manual.q-chem.com/6.3/Ch3.S6.SS1.html) describes the log sections. The [job specification](https://manual.q-chem.com/6.0/Ch3.S4.SS1.html) explains `$rem`. See the [common data model](../data_model.md) for fields and units.

| Data | Source records | Interpretation |
| --- | --- | --- |
| <!-- feature-area:Jobs and settings --><!-- parsing-basis:Jobs and settings -->Jobs and settings | `Welcome to Q-Chem`, `Running Job`, `$molecule`, `$rem`, `Total job time` | Read version, charge, multiplicity, task, method, basis, solvent and timing. An explicit `$molecule read` carries the previous charge and multiplicity forward. |
| <!-- feature-area:Energies and status --><!-- parsing-basis:Energies and status -->Energies and status | `SCF energy in the final basis set`, `Total energy =`, `MP2 total energy`, `Convergence criterion met`, job footer | Keep the SCF reference separate from correlated totals in hartree. Check SCF, optimization and job termination independently. |
| <!-- feature-area:Optimization and derivatives --><!-- parsing-basis:Optimization and derivatives -->Optimization and derivatives | `Standard Nuclear Orientation`, `Gradient of SCF Energy`, `Hessian of the SCF Energy`, `Optimization Cycle` | Each evaluated geometry starts one frame. Negate the gradient to obtain forces in hartree/bohr. Use the total gradient if it includes a PCM correction. Read complete Cartesian Hessians in hartree/bohr². Skip repeated LIBOPT3 setup and summary tables. |
| <!-- feature-area:Orbitals and populations --><!-- parsing-basis:Orbitals and populations -->Orbitals and populations | `Alpha MOs`, `Beta MOs`, `Final Alpha MO Coefficients`, Mulliken, `Dipole Moment` | Preserve spin channels and occupied/virtual labels. Only complete final SCF matrices supply coefficients. Keep charges and spin densities in atom order. |
| <!-- feature-area:Vibrations and thermochemistry --><!-- parsing-basis:Vibrations and thermochemistry -->Vibrations and thermochemistry | `Mode`, `Frequency`, `IR Intens`, `Raman Intens`, `Total Enthalpy` | Keep the printed mode order and negative frequencies in cm⁻¹. Exclude auxiliary finite-difference energies. Store the enthalpy correction as `thermal_informations.TCH` in kcal/mol. |
| <!-- feature-area:Companion files --><!-- parsing-basis:Companion files -->Companion files | Same-stem FCHK, Molden, WFN or Cube | Select one wavefunction in that order and an optional grid. Verify atom order, coordinates and common results before enriching the final frame. |

<!-- parsing-basis:end -->
