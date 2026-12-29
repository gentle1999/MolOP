# CP2K Quickstep output

<!-- format-support:cp2kout -->

`AutoFileParser("water.out")` reads the main CP2K log. The read-only format ID
`cp2kout` accepts `.out`, `.log`, `.stdout` and `.cp2kout`. For calculation
settings and initial positions from an input file, see [CP2K input](cp2kinp.md).

This example reads a water calculation with `RUN_TYPE ENERGY_FORCE`.

Unpack the [example archive](../../../assets/examples/format-examples.zip) and run the code in `cp2k/`.

```python
from molop import AutoFileParser

frame = AutoFileParser("water.out")[-1]
print(frame.atoms)
print(round(frame.energies.total_energy.m_as("hartree"), 8))
print(frame.forces.shape)
print(frame.status.scf_converged, frame.status.normal_terminated)
```

??? example "Example output"

    ```text
    [8, 1, 1]
    -17.21768247
    (3, 3)
    True True
    ```

## Match positions to energies

Each force evaluation has its own frame. A geometry optimization can evaluate
the energy again at the minimum without printing forces. Check `frame.forces`
before using it. When a step has no positions, `frame.atoms` is empty and the
reader omits atomic forces and populations for that step.

For an optimization or molecular dynamics run, pass
`AutoFileParser("geo.out", sidecars=True)` to look for `PROJECT-pos-1.xyz`
beside the log. `PROJECT` comes from the log. Select a different trajectory
with `sidecars="geo-pos-2.xyz"`. A trajectory can omit the initial evaluation.
The remaining frames must cover consecutive steps and match the energies and
atom order. A trajectory printed only every tenth step cannot be attached.

## Parsing basis

<!-- parsing-basis:start -->

See the [CP2K calculation guide](https://manual.cp2k.org/trunk/getting-started/first-calculation.html)
and the [common data model](../data_model.md) for units and field definitions.

| Data | Source records | Interpretation |
| --- | --- | --- |
| <!-- feature-area:Quickstep results --><!-- parsing-basis:Quickstep results -->Quickstep results | `Total FORCE_EVAL`, `ATOMIC COORDINATES`, `ATOMIC FORCES`, cell vectors, Mulliken and Hirshfeld tables, SCF and program messages | Convert the printed total to hartree and positions to Å. Forces keep the printed sign. `charge_spin_populations` separates net charges and spin moments by column heading. SCF convergence and program termination are independent. A missing signal leaves its flag at `None`. |
| <!-- feature-area:Optimization and stress --><!-- parsing-basis:Optimization and stress -->Optimization and stress | [Geometry convergence](https://manual.cp2k.org/trunk/CP2K_INPUT/MOTION/GEO_OPT.html) and [stress tensor](https://manual.cp2k.org/trunk/CP2K_INPUT/FORCE_EVAL/PRINT/STRESS_TENSOR.html) | `job.geometry_optimization_status` keeps the optimizer decision through a final energy reevaluation. Displacements use bohr and gradients use hartree/bohr. `frame.stress` contains the three Cartesian rows in kbar, with their printed signs. |
| <!-- feature-area:Position trajectories --><!-- parsing-basis:Position trajectories -->Position trajectories | [Position trajectory](https://manual.cp2k.org/trunk/CP2K_INPUT/MOTION/PRINT/TRAJECTORY.html) XYZ comment with `i`, optional `time` and `E` | Compare step numbers where available and check each energy to within 10⁻⁸ hartree. Verify any matching printed coordinates. Retain trajectory provenance in `sidecar_sources`. |

<!-- parsing-basis:end -->
