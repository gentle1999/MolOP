# PySCF output

<!-- format-support:pyscfout -->

Open a molecular PySCF log with `AutoFileParser("job.out")`. MolOP recognizes `pyscfout` by content in `.out`, `.log`, `.pyscfout` and `.stdout` files. You can also pass captured stdout to `AutoMemoryParser`. Reading saved results requires no PySCF installation.

For new calculations, set [`verbose=4` on the molecule](https://pyscf.org/user/using.html) to record the geometry and solver settings. Call `mf.analyze()` to print orbital energies, occupations, populations and the dipole. With only a line such as `converged SCF energy = ...`, MolOP retains the energy and SCF status. Check `frame.atoms` before using coordinates. The exact method and basis can be absent.

## Read a single point and its orbitals

Save [water.out](../../../assets/examples/pyscf/water.out) and [water.molden](../../../assets/examples/pyscf/water.molden) together. The water calculation uses RHF/STO-3G. The energy comes from the log and the coefficient matrix from the companion file.

```python
from molop import AutoFileParser

job = AutoFileParser("water.out", sidecars=True, capture_source_evidence=True)
frame = job.calculation.results
print(round(frame.energies.total_energy.m_as("hartree"), 8))
print(frame.wavefunction.coefficients.shape)
print([s.kind for s in job.calculation.sources_for("wavefunction.coefficients")])
```

??? example "Example output"

    ```text
    -74.96331907
    (7, 7)
    ['molden']
    ```

If [water.wfn](../../../assets/examples/pyscf/water.wfn) is also present, `sidecars=True` prefers Molden. Select `sidecars="water.wfn"` to read the same seven orbitals on 21 primitive functions. A matching Cube grid can accompany either file. MolOP checks atom order, coordinates and shared electronic data before merging into the final result. The CLI accepts `molop parse water.out --sidecars`.

To inspect energies without a wavefunction file, use `frame.molecular_orbitals`. PySCF can print coefficients at `verbose=5`. Check `frame.wavefunction.ao_labels` for the `meta-Lowdin` prefix. The transformed AO coefficients differ from those obtained with `mf.analyze(with_meta_lowdin=False)`. Export to Molden or WFN requires a verified basis and coefficients from the same representation.

## Read frequencies after optimization

Save [water_opt_freq.out](../../../assets/examples/pyscf/water_opt_freq.out) in the working directory. The script performs one single point, five geomeTRIC evaluations, then a harmonic analysis on the final geometry.

```python
from molop import AutoFileParser

calc = AutoFileParser("water_opt_freq.out", capture_source_evidence=True).calculation
print([stage.frame_count for stage in calc.stages])
frame = calc.results
print(frame.vibrations.frequencies.m_as("1/cm"))
print(round(frame.thermal_informations.G_T.m_as("hartree/particle"), 5))
```

??? example "Example output"

    ```text
    [1, 5, 1]
    [2170.0022 4139.2196 4390.1661]
    -74.95926
    ```

The primary thermochemistry record is at 298.15 K. Read the 350 K record from `frame.thermal_variants[0]`. Use `only_last_frame=True` to skip earlier result tables, or `only_extract_structure=True` for coordinates alone.

## Check convergence

`frame.status.scf_converged` describes the SCF solver. For a subsequent coupled-cluster calculation, check `frame.model_chemistry.options.get("post_scf_converged")`. Check `frame.geometry_optimization_status` on an optimization frame. A Python script may continue after a successful solver call. `normal_terminated` remains `None` in the absence of a termination marker. An uncaught traceback marks a failure.

## Check against the printed output

<!-- parsing-basis:start -->

The [data model](../data_model.md) describes units and array axes. The links below point to the PySCF documentation and output routines.

| Property | PySCF reference | How to interpret the result |
| --- | --- | --- |
| Molecule and stages <!-- feature-area:Runs and geometry --> <!-- parsing-basis:Runs and geometry --> | [Mole](https://pyscf.org/user/gto.html), [Input table](https://pyscf.org/_modules/pyscf/gto/mole.html) | Read atomic numbers and Å coordinates from `[INPUT]`, cross-check the Bohr column and use `abs(spin) + 1` for multiplicity. Each `New geometry` replaces the coordinates for subsequent calls. The echoed Python code is skipped. |
| Energies <!-- feature-area:Methods and energies --> <!-- parsing-basis:Methods and energies --> | [SCF](https://pyscf.org/user/scf.html), [DFT](https://pyscf.org/user/dft.html), [MP2](https://pyscf.org/user/mp.html), [CC](https://pyscf.org/user/cc.html), [CI](https://pyscf.org/user/ci.html), [MCSCF](https://pyscf.org/user/mcscf.html), [Solvent](https://pyscf.org/user/solvent.html) | Keep the SCF reference in `reference_energy`. Use the method total for `electronic_energy`. Add the printed triples correction to the CCSD total. A scaled MP2 result remains a separate observation. |
| Orbital levels <!-- feature-area:Orbital levels --> <!-- parsing-basis:Orbital levels --> | [ROHF](https://pyscf.org/_modules/pyscf/scf/rohf.html), [UHF](https://pyscf.org/_modules/pyscf/scf/uhf.html) | Read `MO energy` in Hartree. ROHF uses the shared eigenvalue. UHF can report paired columns or separate alpha and beta rows. Repeated HOMO and LUMO estimates during SCF cannot supply the table. |
| Populations and dipole <!-- feature-area:Populations and dipoles --> <!-- parsing-basis:Populations and dipoles --> | [SCF analysis](https://pyscf.org/_modules/pyscf/scf/hf.html), [Spin analysis](https://pyscf.org/_modules/pyscf/scf/uhf.html) | In `charge_spin_populations`, `meta_lowdin_charges` and `mulliken_charges` use different AO bases. Spin densities are separate series. `polarizability.dipole` uses Debye. |
| Coefficients and grids <!-- feature-area:Wavefunctions and companion files --> <!-- parsing-basis:Wavefunctions and companion files --> | [AO tables](https://pyscf.org/_modules/pyscf/tools/dump_mat.html), [Molden](https://pyscf.org/_modules/pyscf/tools/molden.html), [WFN](https://pyscf.org/_modules/pyscf/tools/wfn_format.html), [Cube](https://pyscf.org/_modules/pyscf/tools/cubegen.html) | Each row of `wavefunction.coefficients` represents an orbital. A companion supplies a complete set of basis functions and coefficients together. `frame.grid` retains the separate real-space grid. |
| Optimization and forces <!-- feature-area:Optimization and gradients --> <!-- parsing-basis:Optimization and gradients --> | [Optimizers](https://pyscf.org/user/geomopt.html), [Gradients](https://pyscf.org/_modules/pyscf/grad/rhf.html) | Negate complete Cartesian gradients to obtain forces in Hartree/Bohr. geomeTRIC prints displacements in Å. PyBerny tests can mix distances and angles, so `source_converged` retains its decisions. |
| Harmonic analysis <!-- feature-area:Harmonic modes --> <!-- parsing-basis:Harmonic modes --> | [Normal modes](https://pyscf.org/_modules/pyscf/hessian/thermo.html) | `dump_normal_mode` uses zero-based indices and negative frequencies for imaginary modes. The force constant conversion from N/m includes a factor of 0.01, giving mdyne/Å. The tables do not supply the Cartesian Hessian. |
| Thermal records <!-- feature-area:Thermochemistry --> <!-- parsing-basis:Thermochemistry --> | [Thermochemistry](https://pyscf.org/_modules/pyscf/hessian/thermo.html) | Each `dump_thermo` table has its own temperature and pressure. Read energy totals from the Eh rows and entropy and heat capacities from the total column in J/mol/K. |
| Transitions <!-- feature-area:Excited states --> <!-- parsing-basis:Excited states --> | [TD-SCF](https://pyscf.org/user/tddft.html), [Root labels](https://pyscf.org/_modules/pyscf/tdscf/rhf.html), [EOM-CCSD](https://pyscf.org/_modules/pyscf/cc/eom_rccsd.html) | `electronic_states` retains printed roots, energies in eV and optional oscillator strengths, configurations and electric transition dipoles. TD-SCF convergence warnings use zero-based offsets. EOM entries cover neutral excitations. |
| Status and sources <!-- feature-area:Completion and provenance --> <!-- parsing-basis:Completion and provenance --> | [SCF kernel](https://pyscf.org/_modules/pyscf/scf/hf.html), [CCSD solver](https://pyscf.org/_modules/pyscf/cc/ccsd.html) | `SCF not converged.` flags an SCF failure even when a final energy follows. Use `capture_source_evidence=True` to trace stages, energy labels and attached files. |

<!-- parsing-basis:end -->
