# Psi4 output

<!-- format-support:psi4out -->

Use `AutoFileParser` with `.out`, `.log`, `.dat` or `.psi4out` files. MolOP identifies `psi4out` from Psithon output or a PsiAPI log with an SCF reference and a geometry table. Reading existing results requires no Psi4 installation.

## Read an optimization followed by frequencies

Save [water_optfreq.out](../../../assets/examples/psi4/water_optfreq.out) in the working directory. The optimization has five evaluated geometries. The harmonic analysis at the final structure adds one frame.

```python
from molop import AutoFileParser

job = AutoFileParser("water_optfreq.out", capture_source_evidence=True)
print([stage.frame_count for stage in job.calculation.stages])
frame = job.calculation.results
print(frame.vibrations.frequencies.m_as("1/cm"))
print(round(frame.thermal_informations.G_T.m_as("hartree/particle"), 8))
```

??? example "Example output"

    ```text
    [5, 1]
    [2170.0369 4139.9617 4391.0368]
    -74.95926012
    ```

Use `only_last_frame=True` to read the last structure and its results. Use `only_extract_structure=True` to skip property tables. A finite-difference calculation retains the reference geometry and excludes displaced subtasks. An unprinted Cartesian Hessian stays empty. Normal modes keep the numbering in `source_mode_indices`.

For an IRC, `job.path_frames` selects accepted points. Iterating over `job` also includes the initial structure and trial evaluations. An explicit backward direction gives `frame.path_point.direction == -1`. Missing distances stay empty. Arbitrary Python loops in an echoed script do not establish scan axes.

## Choose the energy

- `frame.energies.electronic_energy` is the reported result at the identified level. A failed CCSD(T) step may leave it empty even when CCSD converged.
- `reference_energy` retains the HF or Kohn–Sham reference. The shared `total_energy` property can fall back to a lower-level energy. Inspect `electronic_energy` and `frame.status` before comparing methods.
- With `capture_source_evidence=True`, `energies.observations` retains source labels for totals and corrections. See [MP2](https://psicode.org/psi4manual/master/dfmp2.html), [CI](https://psicode.org/psi4manual/master/detci.html) and [higher-order correlation methods](https://psicode.org/psi4manual/master/fnocc.html).

## Read additional properties

`frame.molecular_orbitals` can contain levels without coefficients. Use `sidecars=True` to load a matching [Psi4 FCHK](psi4fchk.md), [Molden](molden.md) or [WFN](wfn.md) file. Printed coefficients retain Psi4's shell normalization. Export to Molden or WFN converts Cartesian factors when the basis is complete.

A matching FCHK can supply [connectivity](g16fchk.md#connectivity). MolOP stores the table in `frame.gaussian_connectivity` after checking the atoms, coordinates, charge and multiplicity.

`frame.electronic_states` also reads the final [EOM-CCSD](https://psicode.org/psi4manual/master/cc.html) summaries and their printed single and double excitations. The ground-state CCSD total stays in `energies`. To find the state returned by the driver, match `state.root` to `frame.task_requests[0].target_state` when the latter is present. MolOP checks `CURRENT ENERGY` against the preceding state total. The target stays empty if the output does not confirm it. The [CCEOM options](https://psicode.org/psi4manual/master/autodir_options_c/module__cceom.html) `prop_root` and `prop_sym` remain in `frame.excited_state_requests[0].options`. The root within a symmetry sector can differ from the number printed in the final summary.

For [PCMSolver](https://psicode.org/psi4manual/master/pcmsolver.html), `frame.solvent` exposes the reported solvent name and permittivities.

## How to check the results

<!-- parsing-basis:start -->

See the [data model](../data_model.md) for units and array axes. The manual links below describe the corresponding Psi4 output.

| Property | Printed source | Interpretation |
| --- | --- | --- |
| Jobs and geometry <!-- feature-area:Runs and geometry --> <!-- parsing-basis:Runs and geometry --> | [Psithon and molecules](https://psicode.org/psi4manual/master/psithoninput.html) | Read elements, coordinates, charge and multiplicity from the `Geometry` table. Keep primary and auxiliary basis names separate and convert coordinates to Å. |
| Method energies <!-- feature-area:Method energies --> <!-- parsing-basis:Method energies --> | [Energy methods and drivers](https://psicode.org/psi4manual/master/methods.html) | Separate SCF reference energies, correlation corrections and method totals. Use unambiguous calls to distinguish MP2 from scaled alternatives. |
| Orbitals and wavefunctions <!-- feature-area:Orbitals and wavefunctions --> <!-- parsing-basis:Orbitals and wavefunctions --> | [SCF orbitals and occupations](https://psicode.org/psi4manual/master/scf.html) | Keep levels, symmetries and occupations by spin. Check the column indices, energies, symmetries and occupations of `PRINT_MOS` against the levels. |
| Spin and electric properties <!-- feature-area:Spin and electric properties --> <!-- parsing-basis:Spin and electric properties --> | [One-electron properties](https://psicode.org/psi4manual/master/oeprop.html) | Read spin expectations, Mulliken and Löwdin populations, and Mayer and Wiberg bond indices. Use the total multipole column in the reported orientation. |
| Optimization and gradients <!-- feature-area:Optimization and gradients --> <!-- parsing-basis:Optimization and gradients --> | [OptKing convergence tables](https://psicode.org/psi4manual/master/optking.html) | Keep evaluations and convergence criteria in order. Cartesian forces are the negative gradient in Hartree/Bohr. |
| IRC paths <!-- feature-area:IRC paths --> <!-- parsing-basis:IRC paths --> | [Optimization driver](https://psicode.org/psi4manual/master/opt.html) | Use explicit optimized `@IRC` points or the last evaluation before the path step advances and `Sphere Step` resets. The final point requires explicit confirmation. |
| Hessians and frequencies <!-- feature-area:Hessians and frequencies --> <!-- parsing-basis:Hessians and frequencies --> | [Harmonic analysis](https://psicode.org/psi4manual/master/freq.html) | A complete total Hessian uses atom and Cartesian axes. Frequencies are in cm⁻¹ with negative values for imaginary modes. Keep displacements, masses, force constants and IR intensities only on matching axes. |
| Thermochemistry <!-- feature-area:Thermochemistry --> <!-- parsing-basis:Thermochemistry --> | [RRHO analysis](https://psicode.org/psi4manual/master/thermo.html) | Read zero-point energy, thermal corrections, totals, entropy and heat capacity at constant volume. `thermal_variants` holds subsequent conditions in source order. |
| Excited states <!-- feature-area:Excited states --> <!-- parsing-basis:Excited states --> | [TDSCF roots and transitions](https://psicode.org/psi4manual/master/tdscf.html) | Use the final summary for energies and oscillator strengths. Retain roots, irreducible representations, X/Y amplitudes and resolvable zero-based MO indices. |
| Completion and provenance <!-- feature-area:Completion and provenance --> <!-- parsing-basis:Completion and provenance --> | [Energy evaluation and return values](https://psicode.org/psi4manual/master/energy.html) | Track SCF convergence, optimization and process exit separately. Missing status markers leave the corresponding value at `None`. |

<!-- parsing-basis:end -->
