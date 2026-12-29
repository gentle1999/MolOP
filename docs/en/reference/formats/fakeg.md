# Gaussian-like Renderer

<!-- format-support:fakeg -->

| Item | Value |
| ---- | ----- |
| Format ID | `fakeg` |
| Extensions | `.fakeg` |
| Read | No |
| Write | Yes |
| Registry role | File writer, frame writer |
| Data level | Geometry, electronic state and optional calculation results |

`fakeg` generates Gaussian-like text from the data in a frame. It requires
elements, Cartesian positions, charge and spin multiplicity. Energies, modes
and thermochemical results are optional. Charge and multiplicity must come
from the frame. The writer has no `charge=` or `multiplicity=` overrides. MolOP generates the header and
termination lines, so they cannot establish whether Gaussian actually ran.

`AutoFileParser(path)` uses the `g16log` reader to reopen `.fakeg` files and
recover data such as the geometries, frequencies and energies included in the
output. Use the `fakeg` format ID only for writing.

The synthetic `SCF Done` line uses `energies.reference_energy`. MolOP skips that line
when the source supplies only a total energy. The export report flags omitted energy
fields and source labels.

`job[-1].format_transform("fakeg")` and `job.format_transform("fakeg", frame=-1)`
both include a standalone header. Pass `frame="all"` to write the full trajectory.

Use the [Gaussian water example](../../../assets/examples/water_opt_freq.log) in the working directory.

```python
from molop import AutoParser

gaussian_log = AutoParser(
    "water_opt_freq.log",
    parser_detection="g16log",
    n_jobs=1,
)[0]
rendered = gaussian_log.format_transform("fakeg", frame="all")
print(type(rendered).__name__)
```

??? example "Output type"

    ```text
    str
    ```

`format_transform("fakeg", frame="all")` writes every selected frame, including archive
frames that repeat the geometry at the end of an optimization. Both `format_transform()`
and `render_fakeg()` preserve the order and repetitions of an explicit index list.
For example, `frame=[2, 0, 2]` writes three frames even when all three contain frequencies.

On a file read by `g16log`, `job.render_fakeg()` defaults to `frame="all"`. Its combined preview of an
optimization trajectory for one system summarizes optimization steps with energies
and all frequency frames. Use the format conversion above to retain every frame.

For coordinate-only files, each selected frame becomes a separate Link1 job
in selection order, with its own charge and multiplicity. Frames with different
atom sequences, charges, multiplicities or Link0 directives also become separate jobs. Each frame
requires coordinates. Within an optimization or frequency trajectory, a change
in title, route or program version starts a new Link1 job with its own header.

Thermal corrections and sums of electronic and thermal energies use Hartree per particle.
In the totals table, `E (Thermal)` uses kcal/mol and entropy and heat capacity use
cal/(mol·K). Temperature, pressure and each energy can appear independently.
Asterisks in missing cells of the totals table reparse as missing values.

When the source explicitly flags imaginary modes, `MolOP imaginary modes:` lists their
one-based indices in the rendered frequency block. MolOP uses this extension to recover
flags even when a frequency rounds to zero. Other readers may ignore the extra line.

On a frame read by `g16log`, `frame.component_tree` is a snapshot of the current
fields. Keep the original log for source text. A saved tree retains its original
values, while `render_fakeg()` and `format_transform("fakeg")` reflect later edits.

| Capability | Support | Rendered content | Boundaries |
| ---------- | ------- | ---------------- | ---------- |
| <!-- feature-area:Gaussian-like file and frame writers -->Gaussian-like text output | Partial | Both file and frame writers generate `.fakeg` files. | Output is synthetic and preserves only the included fields. |
| <!-- feature-area:Structure and SCF energy rendering -->Structure and energy output | Partial | Normalized orientation and SCF-cycle text from coordinate and energy fields. | Rendered sections are semantic Gaussian-like text, not original log text. |
| <!-- feature-area:Vibrational frequency rendering -->Vibrational data output | Partial | Frequencies, reduced masses, force constants, IR intensities, Raman activities, depolarization ratios and displacements. | VCD and ROA remain unsupported. |
| <!-- feature-area:Thermochemistry rendering -->Thermochemistry output | Partial | Temperature, correction, energy, entropy, heat-capacity, mass, inertia, and rotational/vibrational metadata. | This is a normalized thermochemistry summary, not a complete Gaussian thermochemistry pretty-printer. |
| <!-- feature-area:Reparseable frequency and thermochemistry output -->Reading generated text | Supported | Rendered frequency and thermochemistry content can be parsed back into frame fields. | The round trip proves supported semantic fields, not byte-for-byte equivalence with Gaussian output. |

## fakeG Capability Matrix

The writer rebuilds supported sections from frame fields. A field can be available
for inspection in the component tree even when the writer omits it from the output.

| fakeG capability | Data source | Structured reconstruction | Reparse | Source fidelity | Current boundary |
| ---------------- | ----------- | ------------------------- | ------- | --------------- | ---------------- |
| Registry file writer | Selected frames | Supported | Partial | Unsupported | Uses each selected frame's own geometry and results in selection order. |
| Registry frame writer | Single frame | Supported | Partial | Unsupported | `frame.format_transform("fakeg")` generates a standalone record readable by `g16log`. |
| `frame.render_fakeg()` | G16Log frame | Supported | Partial | Unsupported | Returns only the body of this frame. |
| Frame selection | `frame` selector | Supported | Not applicable | Not applicable | Accepts integers, integer sequences and `"all"`. The default for `format_transform()` is the last frame. |
| Separate output | `embed_in_one_file=False` | Supported | Partial | Unsupported | `format_transform("fakeg")` returns standalone files with individual headers for the `g16log` reader. Direct `render_fakeg()` returns body fragments for inspection. |
| File header | Version, options, keywords, title | Supported | Partial | Unsupported | Rebuilds a Gaussian-like banner, Link0, route, and title; a missing route becomes `#p fakeg`. |
| Shared-memory CPU line | `%nprocshared` | Supported | Partial | Unsupported | Reuses the Gaussian Link0 parser; nonnumeric values produce a generic description. |
| `Symbolic Z-matrix` header | First-frame atoms/coords/charge/multiplicity | Supported | Supported | Unsupported | The label follows Gaussian convention, but current output contains Cartesian atom coordinates rather than the original Z-matrix. |
| Input/standard orientation | Atoms, coords, standard_coords | Supported | Supported | Unsupported | Writes each available orientation from its own field in Å with six decimal places. |
| SCF energy | `energies.reference_energy` | Supported | Supported | Unsupported | Emits `SCF Done: E(SCF)` with one synthetic cycle; functional labels, cycle counts, and convergence history are not retained. |
| Post-HF energy | MP2-MP5, CCSD, CCSD(T) fields | Unsupported | Unsupported | Unsupported | Corresponding Gaussian post-HF energy lines are not generated. |
| Total spin | `total_spin` | Supported | Partial | Unsupported | The writer and reader preserve `S**2` and its accompanying `S`. Spin-contamination diagnostics are omitted. |
| MO and populations | `molecular_orbitals`, `charge_spin_populations` | Unsupported | Not applicable | Unsupported | Orbital and population tables are omitted. |
| Dipole / polarizability / multipoles | `polarizability` | Unsupported | Not applicable | Unsupported | Electric response tables are omitted. |
| Harmonic frequencies | `vibrations.frequencies` | Supported | Supported | Unsupported | Up to three modes render per batch with synthetic `A` symmetry labels. |
| Reduced mass / force constant / IR | Corresponding `vibrations` arrays | Supported | Supported | Unsupported | Lines render only when fields exist, using fixed format and precision. |
| Normal-mode displacement | `vibration_modes`, atoms | Supported | Supported | Unsupported | Full frequency blocks write per-atom vectors to six decimal places. If a transformation is available, the writer rotates input-oriented vectors to the standard axes. The reader reverses the rotation without translating vectors. |
| Raman | `raman_activities`, `raman_depolarization_ratios*` | Supported | Supported | Unsupported | P and U ratios keep their labels. A plain `Depolar --` row in fakeG preserves a ratio whose source omits the polarization. |
| Thermochemistry header | Temperature, pressure | Supported | Supported | Unsupported | Only available values render; missing conditions are not inferred. |
| Mass, inertia, rotational/vibrational temperatures | `thermal_informations` | Supported | Supported | Unsupported | Uses fixed Gaussian-like labels and precision rather than source table layout. |
| ZPVE / thermal corrections | ZPVE, TCE, TCH, TCG | Supported | Supported | Unsupported | Units and values come from normalized containers. |
| U0 / UT / H / G | Thermal summary fields | Supported | Supported | Unsupported | Generates summary lines that MolOP's Gaussian parser can recognize again. |
| Entropy / heat capacity | `S`, `C_V` | Supported | Supported | Unsupported | Emits normalized total values and a thermochemistry header, not component breakdowns. |
| Cartesian forces | `forces` | Unsupported | Not applicable | Unsupported | Force tables are omitted. Optimization convergence summaries can still include maximum and RMS forces. |
| Cartesian Hessian | `hessian` | Unsupported | Not applicable | Unsupported | The Cartesian second-derivative matrix is omitted. |
| Optimization convergence | `geometry_optimization_status` | Partial | Supported | Unsupported | Single-frame and multiframe files include a step number and any available maximum and RMS forces and displacements. Stars mark missing thresholds and `N/A` marks an unknown convergence decision. |
| Multiframe optimization selection | Optimization status and energy | Supported | Supported | Unsupported | The default `render_fakeg()` preview summarizes optimization steps with energies. Format conversions and explicit index lists keep every selected frame. |
| Frequency-frame selection | Frames containing vibrations | Supported | Supported | Unsupported | Each frequency calculation retains its position in the trajectory and its vibration data. |
| Runtime | `cpu_time`, `wall_time`, `running_time` | Partial | Partial | Unsupported | Single-frame output emits CPU values as `Job cpu time` and wall values as `Elapsed time`; unknown kinds are omitted. `running_time` aliases wall time. Estimated CPU values carry a `MolOP CPU time source` marker to retain `cpu_time_source` and `cpu_time_num_processes` on reimport. Multiframe file bodies remove per-frame runtime lines and markers. |
| Termination | Renderer-generated | Supported | Supported | Unsupported | `Normal termination` is appended after multiframe optimization/frequency sections and does not prove the source calculation terminated normally. |
| Whole component-tree rendering | Snapshot of frame fields | Partial | Partial | Unsupported | Nodes without a text representation contribute no output. |
| Named component node | `component_tree.render_node(name)` | Supported | Not applicable | Unsupported | Nodes such as `l716.forceconstants`, `l716.vibration.mode[0]`, and temperature can render independently. |
| fakeG reparsing | Generated Gaussian-like text | Partial | Supported | Not applicable | Structure, optimization frames, frequency, and thermochemistry are verified; all source fields are not guaranteed to round-trip. |
| Original Gaussian-log reproduction | Source log | Unsupported | Not applicable | Unsupported | Original Link order, iterations, banners, diagnostics, timestamps, and byte layout are not retained. |

fakeG is designed to produce text that is sufficiently Gaussian-like for tests and
downstream compatibility and can be reparsed by MolOP for covered fields. It must not be
treated as evidence of source calculation success, original termination status, or complete
provenance.

## Data sources and writing conventions

<!-- parsing-basis:start -->

The table maps file contents to MolOP data. See [data containers and cross-QM
semantics](../data_model.md) for shared units, indices and missing values.

References: [Common data conventions](../data_model.md); [Gaussian output reader](g16log.md).

| Property | File marker or data source | Reading or writing convention |
| -------- | -------------------------- | ----------------------------- |
| <!-- parsing-basis:Gaussian-like file and frame writers -->Gaussian-like text output | `MolOP render_fakeg`, `selected parsed frames`, `synthetic Gaussian-like labels` | The header and termination lines are synthetic. Readback covers only the data actually written. |
| <!-- parsing-basis:Structure and SCF energy rendering -->Structure and energy output | `Frame atoms/coords and energies.reference_energy/total_energy` | Render orientation in Å and SCF-style energy in Eh from available model fields; canonical decimals and labels are writer policy, not recovered raw source precision. |
| <!-- parsing-basis:Vibrational frequency rendering -->Vibrational data output | `Vibrations` frequency, mass, force constant, IR, Raman and displacement fields | Render groups of up to three modes, with a row for each available property. Small values use scientific notation when needed to preserve their sign. |
| <!-- parsing-basis:Thermochemistry rendering -->Thermochemistry output | `ThermalInformations totals/corrections/conditions and convergence fields` | Format available thermal and convergence quantities with Gaussian-like units/labels. Absent values are not new observations; generated boilerplate does not establish a source program’s entropy model. |
| <!-- parsing-basis:Reparseable frequency and thermochemistry output -->Reading generated text | Frequency and thermochemistry sections generated by `render_fakeg()` | The Gaussian log reader can read generated frequency and thermochemistry fields. Only written data can be recovered; the original log and all its properties are not reconstructed. |

<!-- parsing-basis:end -->
