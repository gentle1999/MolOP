# Find fields by scientific property

See [data containers and cross-QM semantics](data_model.md) for container roles, field relationships and cross-program comparison rules.

Start with `frame = AutoParser(path)[0][-1]`, then locate a public field by the result you need.

## Quick index

| Result | Presence check | Main fields | Common units |
| --- | --- | --- | --- |
| Structure | `len(frame.atoms) > 0` | `atoms`, `coords`, `rdmol` | angstrom |
| [Periodic structure](periodic.md) | `getattr(frame, "periodic_structure", None) is not None` | `periodic_cell`, `fractional_coords`, `periodic_bonds`, `periodic_topology` | Lattice vectors in Å, fractional coordinates dimensionless |
| Charge/multiplicity | Read directly | `charge`, `multiplicity` | dimensionless |
| Energy | `frame.energies is not None` | `total_energy`, `reference_energy`, `mp2_energy`, `ccsd_t_energy` | hartree |
| Thermochemistry | `frame.thermal_informations is not None` | `ZPVE`, `U_T`, `H_T`, `G_T`, `S`, `C_V` | field-specific |
| Frequencies | `frame.vibrations is not None` | `frequencies`, `num_imaginary`, `vibration_modes` | cm^-1, angstrom |
| Molecular orbitals | `frame.molecular_orbitals is not None` | `HOMO_energy`, `LUMO_energy`, `HOMO_LUMO_gap`, `alpha_occupancies`, `beta_occupancies` | hartree, convertible to eV |
| Atomic populations | `frame.charge_spin_populations is not None` | `population_names`, `populations[name].values` | dimensionless |
| Dipole/polarizability | `frame.polarizability is not None` | `dipole`, `polarizability_tensor`, `quadrupole` | debye, bohr^3 |
| NMR | `frame.nmr is not None` | `shielding_tensors`, `spin_spin_coupling_j`, `spin_spin_coupling_k` | ppm, Hz |
| Wavefunction | `frame.wavefunction is not None` | `basis`, `coefficients`, `occupations`, `orientation` | See [wavefunction data](data_model.md) |
| [Scalar grid](formats/cube.md) | `frame.grid is not None` | `origin`, `axes`, `values`, `kind`, `channel_ids` | Check grid geometry and the field type |
| Forces/Hessian | Check `frame.forces` and `frame.hessian` separately | `forces`, `hessian`, and axis metadata | hartree/bohr, etc. |
| Status | Read directly | `is_normal`, `is_error`, `is_optimized`, `is_TS` | `True`, `False` or `None` |

`rdmol` is a defensive RDKit graph copy: mutating the object returned by `frame.rdmol` does not
mutate the frame's cache. Edit `atoms`, `coords`, or explicit topology fields instead; those edits
invalidate derived topology and SMILES caches.

## Unit-aware values

Download the [ORCA water single-point calculation](../../assets/examples/water_mp2.out) into the working directory.

```python
from molop import AutoParser

frame = AutoParser("water_mp2.out", n_jobs=1)[0][-1]
energy = frame.energies.total_energy
print(energy.m_as("hartree"))

if frame.vibrations is None:
    print("No frequency data")
else:
    print(frame.vibrations.frequencies.m_as("cm^-1"))
coords = frame.coords.m_as("angstrom")
```

??? example "Output"

    For the bundled ORCA water single-point calculation:

    ```text
    -74.999374598107
    No frequency data
    ```

`.m_as(...)` returns a value or NumPy array in the requested unit. Keep the quantity object when
unit metadata must remain attached.

To see frequencies, download the [TS sample](../../assets/examples/ts_endpoint_additional_sampling.log) and run:

```python
ts_job = AutoParser("ts_endpoint_additional_sampling.log", n_jobs=1)[0]
ts = ts_job[-1]
print(ts.vibrations.num_imaginary, ts.vibrations.frequencies.m_as("cm^-1")[0])
```

??? example "Output"

    ```text
    1 -246.2736
    ```

## Populations are an open set

```python
populations = frame.charge_spin_populations
if populations:
    for name, series in populations.population_items():
        print(name, series.scheme, series.quantity, series.values[:3])
```

??? example "Output"

    The bundled ORCA water sample reports two charge-population schemes:

    ```text
    mulliken_charges mulliken charge [-0.361722, 0.180857, 0.180866]
    lowdin_charges lowdin charge [-0.2507, 0.125348, 0.125352]
    ```

`ChargeSpinPopulations` has one `populations` mapping rather than a fixed attribute per scheme. Read
Mulliken charges with:

```python
values = populations["mulliken_charges"].values
```

Check `population_names` first because a source may provide only Lowdin, Hirshfeld, CM5, NPA, or ESP
data.

## Frame status and file termination

The ORCA water frame reports SCF convergence. It has no separate termination flag.
In the Gaussian example the penultimate frame has no local status evidence, even
though the job terminated normally.

```python
print(frame.status.scf_converged, frame.status.normal_terminated, frame.is_normal)
print(ts_job[-2].is_normal, ts_job.status.normal_terminated, ts.is_TS)
```

??? example "Output"

    ```text
    True None True
    None True True
    ```

`is_normal` and `is_error` use the frame's SCF and termination flags. An explicit
failure takes precedence over success. Both properties return `None` when both flags
are unknown. Check `job.status.normal_terminated` for the program's exit status.
See [status and missing values](data_model.md) for the frequency and optimization checks.

## Format capability

A public field does not imply that every format fills it. Check:

- [Gaussian log](formats/g16log.md)
- [Gaussian fchk](formats/g16fchk.md)
- [ORCA output](formats/orcaout.md)
- [xTB output](formats/xtbout.md)
- [Full format overview](format_support.md)

See [Read calculation results](../guides/results.md) for runnable examples.
