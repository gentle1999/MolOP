# Q-Chem output

<!-- format-support:qchemout -->

Use `AutoFileParser` for Q-Chem single points, optimizations, frequencies, IRC, potential energy scans and excited states.
The reader recognizes Q-Chem headers in `.out`, `.log`, `.qcout`, `.qout` and `.qchemout` files.
The [water example](https://github.com/cclib/cclib/blob/188089947029a71e51f9c423d84b91bf2d3b41bc/data/QChem/basicQChem5.4/water_mp2.out) reports an SCF energy before the MP2 result.

Unpack the [example archive](../../../assets/examples/format-examples.zip) and run the code in `qchem/`.
Use the bundled excerpts to reproduce the results below. The upstream logs include additional
steps. The archive's `qchem/README.md` lists which records each excerpt retains.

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

## Follow an IRC or a potential energy scan

Iterating over `job` returns every evaluated geometry, including trial steps.
Use `job.path_frames` for the reported path points. Each is a regular frame with
coordinates, energy, forces when printed, and a `path_point` record. An unfinished
trial may be the last frame, so read the entire job to obtain a path.

In `ts_30_irc.out`, excerpted from the [full IRC log](https://github.com/cclib/cclib-data/blob/fe0f0f7fa4a36e3693a6ec36c5ce6250627bd7cf/QChem/QChem5.3/ts_30_irc.out), each branch starts at the transition state.
The [RPATH settings](https://manual.q-chem.com/6.3/Ch9.S7.SS1.html) choose the initial sign. The sign alone cannot
tell you which branch leads to the product.

```python
from molop import AutoFileParser

job = AutoFileParser("ts_30_irc.out")
for frame in job.path_frames[:2]:
    point = frame.path_point
    print(point.direction, point.step, point.path_length, point.energy.m_as("hartree"))
```

??? example "Example output"

    ```text
    1 1 0.0 -230.065574
    1 2 0.1499 -230.067389
    ```

`displacement` and `path_length` are the distance from the starting geometry and
the cumulative distance, respectively. They and `gradient_norm` use atomic units
in the reported `coordinate_system`. The step number restarts at 1 on the other branch.
For the higher precision energy, use `frame.energies.total_energy`.

In the [bond scan](https://github.com/materialsproject/pymatgen-core/blob/99792fe92bf328decad5d0dbe0cfa8c6bb9a1bd7/test-files/io/qchem/new_qchem_files/pes_scan_single_variable.qout), the first axis joins atoms 3 and 6.
MolOP numbers atoms from zero. The [scan definition](https://manual.q-chem.com/6.3/ex_Rest-1.html) determines
axis order and units, including for a two-dimensional grid.

```python
from molop import AutoFileParser

job = AutoFileParser("pes_scan_single_variable.qout")
axis = job.task_requests[0].scan_coordinates[0]
print(axis.kind, axis.atom_indices)
for frame in job.path_frames[:2]:
    point = frame.path_point
    print(point.values[0].m_as("angstrom"), point.energy.m_as("hartree"))
```

??? example "Example output"

    ```text
    distance (2, 5)
    1.5 -350.1003497984
    1.51 -350.100394039
    ```

`point.values` holds the reported scan coordinates. Distances use ångströms and
angles use degrees. Without an identifiable `$scan` definition, values remain
unitless numbers. `point.actual_values` holds measured constraint values when
all axes can be matched. For a frozen scan, `converged` can be `None` because
there is no optimization.

## Inspect excited states

The [full TDDFT log](https://github.com/cclib/cclib-data/blob/fe0f0f7fa4a36e3693a6ec36c5ce6250627bd7cf/QChem/QChem5.2/qchem_tddft_rpa.out) reports five roots in each spin sector.
The `qchem_tddft_rpa.out` excerpt includes all ten.
`frame.excited_state_requests[0].nroots` records the request. The [CIS controls](https://manual.q-chem.com/6.3/sec_CIS-jobcontrol.html)
and [TDDFT controls](https://manual.q-chem.com/6.3/subsec_TDDFT-Control.html) determine the solver and spin sectors.
Use `len(states)` for the number of states that the final solver printed.

```python
from molop import AutoFileParser

frame = AutoFileParser("qchem_tddft_rpa.out")[0]
states = frame.electronic_states
print(len(states.preliminary_states), len(states))
state = states[5]
print(state.root, state.multiplicity, state.excitation_energy.m_as("eV"))
print(state.oscillator_strength, len(states.to_spectrum().transitions))
```

??? example "Example output"

    ```text
    10 10
    6 1 5.6306
    0.0126525401 10
    ```

With `RPA = TRUE`, the initial CIS or TDA states stay in `states.preliminary_states`.
The state table and spectrum contain only the final results. If the full solve fails
before printing any roots, the preliminary results remain accessible and the spectrum
is empty. Use `RPA = 2` to request a direct full solve. Open-shell states can report
`state.properties["spin_square"]` without a definite multiplicity.

When Q-Chem prints [excited-state analysis](https://manual.q-chem.com/6.3/ex_StateAnal_MolDen.html),
`state.dipole` holds the permanent dipole from the unrelaxed density.
`state.transition_dipole` describes the optical transition from the ground state.
Both use debye. Under `state.charge_spin_populations`, look for `mulliken_charges`,
`mulliken_delta_charges` and `mulliken_transition_charges` for the state, the change
from the reference and the transition, respectively. Missing or ambiguous roots
leave those properties unset.

## Inspect orbitals and frequency results

- [Orbital output settings](https://manual.q-chem.com/6.3/Ch4.S3.SS2.html) control which coefficients appear.
  `frame.molecular_orbitals` keeps all printed levels. `frame.wavefunction` can hold
  just the occupied orbitals and a few virtual ones. A complete [general basis](https://manual.q-chem.com/6.3/sec_Basis_Customization.html)
  with verified s, p or sp shells also enables Molden and WFN export. For missing
  contractions or higher angular momentum, use `sidecars=True` with a matching
  [formatted checkpoint](qchemfchk.md). See the [companion file guide](../../guides/parsing.md).
  A matched checkpoint can also supply [connectivity](g16fchk.md#connectivity) in `frame.gaussian_connectivity`.
- Read ground-state [atomic populations](https://manual.q-chem.com/6.3/subsec_pop_anal.html) from
  `frame.charge_spin_populations` and the ground-state dipole from `frame.polarizability.dipole`.
  For [SM12](https://manual.q-chem.com/6.3/ex_SMx-User-Solvent.html), MolOP uses the last
  CM5PAC or ChElPG iteration only if the SCF converged. Explicit final analysis tables take priority.
- [Vibrational analysis](https://manual.q-chem.com/6.3/Ch10.S7.SS1.html) can print a Cartesian `frame.hessian`.
  `frame.thermal_informations` holds the first RRHO table. The reported total enthalpy
  is a correction (`TCH`). Additional temperatures and [qRRHO corrections](https://manual.q-chem.com/6.3/sect_qrrho.html)
  appear in `frame.thermal_variants`, each with its own `entropy_model` and conditions.

## Parsing basis

<!-- parsing-basis:start -->

The [Q-Chem output guide](https://manual.q-chem.com/6.3/Ch3.S6.SS1.html) describes the log sections. The [job specification](https://manual.q-chem.com/6.0/Ch3.S4.SS1.html) explains `$rem`. See the [common data model](../data_model.md) for fields and units.

| Data | Source records | Interpretation |
| --- | --- | --- |
| <!-- feature-area:Jobs and settings --><!-- parsing-basis:Jobs and settings -->Jobs and settings | `Welcome to Q-Chem`, `Running Job`, `$molecule`, `$rem`, `Total job time` | Read version, charge, multiplicity, task, method, basis, solvent and timing. An explicit `$molecule read` carries the previous charge and multiplicity forward. |
| <!-- feature-area:Energies and status --><!-- parsing-basis:Energies and status -->Energies and status | `SCF energy in the final basis set`, `Total energy =`, `MP2 total energy`, `Convergence criterion met`, job footer | Keep the SCF reference separate from correlated totals in hartree. Check SCF, optimization and job termination independently. |
| <!-- feature-area:Optimization and derivatives --><!-- parsing-basis:Optimization and derivatives -->Optimization and derivatives | `Standard Nuclear Orientation`, `Gradient of SCF Energy`, `Hessian of the SCF Energy`, `Final Hessian.`, `Optimization Cycle` | Each evaluated geometry starts one frame. Negate the gradient to obtain forces in hartree/bohr. Use the total gradient if it includes a PCM correction. Read complete Cartesian Hessians in hartree/bohr². Skip repeated LIBOPT3 setup and summary tables. |
| <!-- feature-area:Intrinsic reaction coordinates --><!-- parsing-basis:Intrinsic reaction coordinates -->Intrinsic reaction coordinates | `RPATH`, `Reaction path following`, `Step`, `S_lin`, `S_tot` | Preserve the branch sign and one-based step number. A restored starting geometry without a new evaluation adds no frame. |
| <!-- feature-area:Potential energy scans --><!-- parsing-basis:Potential energy scans -->Potential energy scans | `PES_SCAN`, `$scan`, `PES scan, value`, `Summary of potential scan` | Read grid energies and the corresponding final geometries. Summary rows require matching energies in source order. |
| <!-- feature-area:Electronic transitions --><!-- parsing-basis:Electronic transitions -->Electronic transitions | `CIS_N_ROOTS`, `TDDFT/TDA Excitation Energies`, `TDDFT Excitation Energies`, `Trans. Mom.`, `Strength`, `Excited State Analysis` | Keep excitation energies in eV, state totals in hartree and signed X/Y coefficients. Match state populations by root and spin. Exclude state-to-state transitions from the absorption spectrum. |
| <!-- feature-area:Orbitals and populations --><!-- parsing-basis:Orbitals and populations -->Orbitals and populations | `Alpha MOs`, `Beta MOs`, `Final Alpha MO Coefficients`, `PRINT_ORBITALS`, Mulliken, CM5PAC, ChElPG, `Dipole Moment` | Preserve spin channels and printed MO columns. Keep charges and spin densities in atom order. |
| <!-- feature-area:Vibrations and thermochemistry --><!-- parsing-basis:Vibrations and thermochemistry -->Vibrations and thermochemistry | `Mode`, `Frequency`, `IR Intens`, `Raman Intens`, `Total Enthalpy`, `QRRHO-Total Entropy` | Keep the printed mode order and negative frequencies in cm⁻¹. Exclude auxiliary finite-difference energies. Store the enthalpy correction as `thermal_informations.TCH` in kcal/mol. |
| <!-- feature-area:Companion files --><!-- parsing-basis:Companion files -->Companion files | Same-stem FCHK, Molden, WFN or Cube | Select one wavefunction in that order and an optional grid. Verify atom order, coordinates and common results before enriching the final frame. |

<!-- parsing-basis:end -->
