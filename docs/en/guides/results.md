# Read calculation results

Extract the [quickstart archive](../../assets/examples/quickstart.zip) and start Python in the directory
containing `jobs/`. Parse once and read energies, vibrations, orbitals and populations from the relevant frames.

## Structure, charge and multiplicity

```python
from molop import AutoParser

batch = AutoParser("jobs/*", n_jobs=1)
for job in batch:
    frame = job[-1]
    print(job.filename, frame.frame_id, len(frame.atoms), frame.charge, frame.multiplicity)
```

??? example "Filename, final frame ID, atoms, charge and multiplicity"

    ```text
    OUTCAR 1 3 0 1
    cp2k_water.out 0 3 0 1
    cu_ts.log 12 46 0 1
    mn_complex_sp.log 0 32 1 1
    psi4_water.out 5 3 0 1
    pyscf_water.out 6 3 0 1
    water_mp2.out 0 3 0 1
    xtb_opt.out 0 13 0 2
    ```

`frame.atoms` lists atomic numbers in source order. Each row in `coords` holds one atom's Cartesian
coordinates. The final VASP frame also has three lattice vectors, one per row of `cell`.
Use Pint's `m_as` to obtain lengths in Å.

```python
crystal = batch["jobs/OUTCAR"][-1]
print(crystal.atoms)
print(crystal.coords.m_as("angstrom").round(3).tolist())
print(crystal.cell.m_as("angstrom").round(3).tolist())
```

??? example "Atomic numbers, coordinates and lattice vectors"

    ```text
    [22, 8, 8]
    [[0.01, 0.01, 0.0], [2.275, 2.495, 0.0], [0.245, 2.495, 2.0]]
    [[4.1, 0.0, 0.0], [0.5, 5.0, 0.0], [0.0, 0.0, 4.0]]
    ```

## Final energy

```python
for job in batch:
    energy = job[-1].energies
    if energy is not None and energy.total_energy is not None:
        print(job.filename, round(energy.total_energy.m_as("hartree"), 6))
```

??? example "Final total energies in hartree"

    ```text
    OUTCAR -0.707792
    cp2k_water.out -17.217682
    cu_ts.log -1614.78325
    mn_complex_sp.log -2182.472195
    psi4_water.out -74.965901
    pyscf_water.out -74.965901
    water_mp2.out -74.999375
    xtb_opt.out -25.324457
    ```

`total_energy` selects the highest-priority total energy available in the container.
Check the system and method before comparing energies, even when units agree. For frames with
`mp2_energy`, inspect the reference, MP2 and CCSD(T) fields separately.

```python
for job in batch:
    energy = job[-1].energies
    if energy and energy.mp2_energy is not None:
        print(job.filename)
        print(energy.reference_energy.m_as("hartree"))
        print(energy.mp2_energy.m_as("hartree"))
        print(energy.ccsd_t_energy)
```

??? example "Filename and three energy fields in hartree"

    ```text
    mn_complex_sp.log
    -2180.78848151
    -2182.472195
    None
    water_mp2.out
    -74.96357424008319
    -74.999374598
    None
    ```

Both files populate `mp2_energy`. The manganese calculation uses a double-hybrid functional.
Check the original job settings when identifying the method.

With Seaborn installed, call `job.draw_energy_curve(unit="kcal/mol")` on a parsed file
to plot absolute total energy by frame. The method also accepts `kJ/mol`, `hartree`
and `eV`. It skips frames without a finite total energy and keeps the original frame IDs.

## Thermochemistry

Select frames with thermochemistry to read the zero-point vibrational energy (`ZPVE`),
even when other calculation steps follow the frequency analysis.

```python
for frame in batch.filter_state("thermal", mode="frame", n_jobs=1):
    thermal = frame.thermal_informations
    if thermal.ZPVE is not None:
        print(frame.filename, frame.frame_id, round(thermal.ZPVE.m_as("kcal/mol"), 3))
```

??? example "Zero-point vibrational energy in kcal/mol"

    ```text
    cu_ts.log 12 238.386
    psi4_water.out 5 15.298
    pyscf_water.out 6 15.292
    ```

Other fields include thermal corrections `TCE/TCH/TCG`, internal energies `U_0/U_T`, enthalpy `H_T`,
Gibbs energy `G_T`, entropy `S` and heat capacity `C_V`. Check temperature, pressure and units before use.

## Frequencies, imaginary modes and displacements

```python
for job in batch:
    modes = job[-1].vibrations
    if modes is None:
        continue
    frequencies = modes.frequencies.m_as("cm^-1")
    print(job.filename, len(frequencies), modes.num_imaginary, frequencies.min().round(2))

modes = batch["jobs/cu_ts.log"][-1].vibrations
print(modes.frequencies.m_as("cm^-1")[modes.imaginary_idxs])
print(modes.vibration_modes[0].m_as("angstrom").shape)
```

??? example "Mode counts, imaginary counts, minima in cm⁻¹ and the copper displacement shape"

    ```text
    cu_ts.log 132 1 -246.27
    psi4_water.out 3 0 2170.04
    pyscf_water.out 3 0 2170.0
    [-246.2736]
    (46, 3)
    ```

The first mode of the copper complex is imaginary. Its displacement array has three components for
each of the 46 atoms. In general, use `imaginary_idxs` to locate imaginary modes. It also includes modes
marked imaginary by the source even when rounded to zero. [Inspect the displacements](../tutorials/transition-states.md)
when evaluating a candidate.

## Molecular orbitals

```python
for job in batch:
    orbitals = job[-1].molecular_orbitals
    if orbitals is None or orbitals.HOMO_LUMO_gap is None:
        continue
    print(job.filename, round(orbitals.HOMO_LUMO_gap.m_as("eV"), 3))
```

??? example "HOMO–LUMO gaps in eV"

    ```text
    cu_ts.log 3.91
    mn_complex_sp.log 8.736
    psi4_water.out 26.515
    pyscf_water.out 26.514
    water_mp2.out 26.979
    xtb_opt.out 2.086
    ```

Read orbital energies from `HOMO_energy` and `LUMO_energy` and occupations from `alpha_occupancies`.
Open-shell results may also provide `beta_energies` and `beta_occupancies`. For coefficients, inspect
`frame.wavefunction` and load [companion files](parsing.md#sidecars) when needed.

## Atomic populations

```python
for job in batch:
    populations = job[-1].charge_spin_populations
    if populations and "mulliken_charges" in populations.population_names:
        charges = populations["mulliken_charges"].values
        print(job.filename, len(charges), charges[:3])
```

??? example "Number of Mulliken charges and the first three values"

    ```text
    cp2k_water.out 3 [-0.218132, 0.109066, 0.109066]
    cu_ts.log 46 [-0.065911, 0.602356, -0.173587]
    mn_complex_sp.log 32 [-0.037113, -0.298456, 0.004809]
    water_mp2.out 3 [-0.361722, 0.180857, 0.180866]
    xtb_opt.out 13 [-0.113, 0.237, 0.242]
    ```

Population schemes depend on the source. Inspect `population_names` before reading `values` by name.
Other names include `lowdin_charges`, `hirshfeld_charges`, `mulliken_spins`, `cm5_charges`, `npa_charges`
and `esp_charges`.

## Dipole and polarizability

```python
for job in batch.filter_by_codec_id("g16log", n_jobs=1):
    response = job[-1].polarizability
    if response and response.dipole is not None:
        print(job.filename, response.dipole.m_as("debye").round(3).tolist())
        if response.polarizability_tensor is not None:
            print(response.polarizability_tensor.m_as("bohr**3").tolist())
```

??? example "Dipole components in D and polarizability components in bohr³"

    ```text
    cu_ts.log [4.29, -3.195, -4.302]
    [229.495, -0.547384, 210.91, 4.99129, -2.21616, 174.589]
    mn_complex_sp.log [-15.061, -1.664, 0.133]
    ```

Both Gaussian logs have a dipole. Only the copper log also supplies a polarizability tensor.
Other fields may include `isotropic_polarizability`, `anisotropic_polarizability` and `quadrupole`.

## NMR

None of these final frames contain NMR results. With your own files, the loop reads isotropic
shieldings and J couplings when available.

```python
with_nmr = [job for job in batch if job[-1].nmr is not None]
print(len(with_nmr))
for job in with_nmr:
    nmr = job[-1].nmr
    for tensor in nmr.shielding_tensors:
        if tensor.isotropic is not None:
            print(tensor.atom_index, tensor.isotropic.m_as("ppm"))
    if nmr.spin_spin_coupling_j is not None:
        coupling_hz = nmr.spin_spin_coupling_j.m_as("Hz")
```

??? example "Final frames with NMR results"

    ```text
    0
    ```

Some FCHK files contain only reduced coupling `spin_spin_coupling_k` without the isotopes needed to recover J.

## Optimization and termination status

```python
for job in batch:
    frame = job[-1]
    print(job.filename, job.is_error, frame.is_normal, frame.is_optimized, frame.is_TS)
```

??? example "File error flag and final frame normal, optimized and TS flags"

    ```text
    OUTCAR False True True False
    cp2k_water.out False True False False
    cu_ts.log False True False True
    mn_complex_sp.log False True False False
    psi4_water.out False True False False
    pyscf_water.out None True False False
    water_mp2.out False True False False
    xtb_opt.out False True True False
    ```

Frame and file status can differ. The PySCF final frame has a converged SCF, but file termination
is unknown. Inspect `frame.status.normal_terminated` when explicit termination is required.
Missing evidence can leave `is_normal` and `is_error` at `None`. Missing optimization or frequency
data gives `False` for `is_optimized` or `is_TS`, respectively.

For an optimization trajectory, `job.closest_optimized_frame` selects the first frame
in `job.sort_by_optimization`. Both skip frames without optimization status and rank
converged frames first. If no frame has optimization status, `closest_optimized_frame`
raises `ValueError`. Frames with neither confirmed convergence nor usable
thresholds come last. Fewer failed checks rank higher, followed by more checks with usable thresholds.
For a tie, MolOP compares absolute values divided by their effective thresholds,
starting with the largest ratio. It then compares the individual metrics in their
default units. Equal results keep file order.

## Next steps

- [Find fields by scientific property](../reference/model_fields.md)
- [Format overview](../reference/format_support.md)
- [Batch summaries](batch.md)
