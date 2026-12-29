# VASP OUTCAR

<!-- format-support:vaspout -->

Use `AutoFileParser` to read a VASP [OUTCAR](https://vasp.at/wiki/OUTCAR).
Each `POSITION / TOTAL-FORCE` table gives one ionic step. The copies of the initial
coordinates at the start of the file do not add frames. The reader recognizes
`OUTCAR`, `OUTCAR.*`, `OUTCAR-*` and files ending in `.outcar`, `.vaspout`, `.out` or `.log`.
To select the reader explicitly, pass `parser_detection="vaspout"`.

Unpack the [example archive](../../../assets/examples/format-examples.zip) and run the code in `vasp/`.

```python
from molop import AutoFileParser

job = AutoFileParser("OUTCAR")
for step, frame in enumerate(job, start=1):
    if frame.energies is not None:
        print(step, round(frame.energies.total_energy.m_as("eV"), 6))

last = job[-1]
if last.cell is not None:
    print(last.cell.m_as("angstrom")[0].tolist())
if last.forces is not None:
    print(last.forces.m_as("eV/angstrom")[0].tolist())
print(job.status.scf_converged, job.status.normal_terminated)
```

??? example "Example output for two ionic steps"

    ```text
    1 -18.76
    2 -19.26
    [4.1, 0.0, 0.0]
    [0.006, 0.008, 0.0]
    True True
    ```

Pass `only_last_frame=True` to keep the last structure. In a fixed-cell run, VASP may print
the lattice only once. The final frame uses the most recent cell from the same run.
For concatenated OUTCAR files, inspect each run in `job.calculation.stages`.
If the last run fails before printing a structure, `job.calculation.results` is `None`.
The last frame of the preceding run remains available as `job[-1]`.

## Choosing an energy

[VASP's energy summary](https://vasp.at/tutorials/latest/molecules/part1/) can report
three totals. The shared `frame.energies.total_energy` uses the first available value
in the order below. Read the named field when a specific definition matters.

| Priority | OUTCAR record | Frame field |
| --- | --- | --- |
| 1 | `energy(sigma->0)` | `energy_sigma_zero` |
| 2 | `energy without entropy` | `energy_without_entropy` |
| 3 | `free energy TOTEN` | `free_energy` |

Electronic iterations also print `TOTEN`. If the file ends after the force table but
before the ionic energy summary, the frame's `energies` is `None`. Setting
`only_extract_structure=True` skips forces, energies, stress, and calculation status.

## Parsing basis

<!-- parsing-basis:start -->

See the [common data model](../data_model.md) for fields and units. Check electronic convergence,
geometry optimization, and normal termination separately.

| Data | Source records | Interpretation |
| --- | --- | --- |
| <!-- feature-area:Ionic steps --><!-- parsing-basis:Ionic steps -->Ionic steps | [POTCAR](https://vasp.at/wiki/POTCAR) species order, `ions per type`, `direct lattice vectors`, `POSITION` | Rows of `cell` are lattice vectors. Both `cell` and Cartesian `coords` use Å. All three `pbc` flags are true. If a run has no force table, read the initial Cartesian coordinates or multiply the [fractional coordinates](https://vasp.at/wiki/POSCAR) by the cell matrix. |
| <!-- feature-area:Energies and forces --><!-- parsing-basis:Energies and forces -->Energies and forces | Ionic totals, `E-fermi`, `TOTAL-FORCE`, [stress](https://vasp.at/wiki/ISIF) row `in kB` | `fermi_energy` uses eV. Forces keep their original sign and atom order. Stress components XX, YY, ZZ, XY, YZ, ZX give a symmetric tensor in kbar with positive compression. No full tensor is reported for `ISIF=0` or `1`. |
| <!-- feature-area:Calculation status --><!-- parsing-basis:Calculation status -->Calculation status | [EDIFF](https://vasp.at/wiki/EDIFF), [EDIFFG](https://vasp.at/wiki/EDIFFG), `reached required accuracy`, timing and error messages | Electronic convergence and normal termination are `None` without an explicit signal. Negative `EDIFFG` sets the maximum force threshold and positive values set the energy change threshold. VASP's stop message confirms geometry convergence. CPU and elapsed times use seconds. |

<!-- parsing-basis:end -->

When `ZVAL`, the species counts, and [NELECT](https://vasp.at/wiki/NELECT) are available,
the reader subtracts `NELECT` from the total valence electron count. Integer cell charges go
to `frame.charge` and fractional charges to `frame.model_chemistry.options["cell_charge"]`.
The reader does not write OUTCAR files or extract bands or densities of states.
