# Data containers and cross-QM semantics

MolOP maps program inputs and outputs into shared data containers. Gaussian, ORCA
and xTB results expose common fields while retaining source identity, calculation
conditions and conventions needed to interpret their differences.

This page describes public containers and rules for comparing programs. Use the
[scientific field index](model_fields.md) to locate a property and [format support](format_support.md)
for fields each reader fills and their parsing references. Defining a field in a
container does not mean every program or calculation provides it.

## Data hierarchy

`AutoParser(path)` returns a batch of files; `batch[0]` is a file and `batch[0][-1]`
is its last retained frame. A file can contain multiple calculation steps
(segments), each with multiple geometry or result frames.

| Level | Container and access | Contents |
| ----- | -------------------- | -------- |
| Batch | `FileBatchModelDisk` | Files, selection, summaries and batch conversion. |
| File | `BaseChemFile`; `BaseCoordsFile`, `BaseQMInputFile` and `BaseCalcFile` for structures, inputs and results | Source format, provenance, steps, file-level setup and frames. |
| Frame | `BaseChemFileFrame`; `BaseCoordsFrame`, `BaseQMInputFrame` and `BaseCalcFrame` | Structure, requests, properties and status for one geometry or result. |
| Property | For example, `frame.energies` or `frame.vibrations` | Domain data, sometimes containing individual records. |
| Generic view | `PropertyTable`, `Spectrum`, `PropertyBundle` and related types | Tables, spectra and data for export to other systems. |

Choose the corresponding job and frame before comparing multistep files.
File-level summaries do not replace frame-specific conditions. `file_frame_index`
retains source-file order; `segment_index` / `segment_frame_index` identify the step
and its frame. `frame_id` belongs to the current frame collection and should not
serve as source identity after selection or reordering.

## Public data containers

The scientific types below are importable from `molop.io.base_models.DataClasses`;
generic representation types live in `molop.io.base_models.Bases`. The tables
describe purpose and access; see the [Python API](api/io.md) for full signatures.

### Input requests and calculation setup

[Q-Chem input](formats/qcheminp.md) and [Psi4 input](formats/psi4inp.md) share `frame.input_geometry` for fragments, variables and special centers. `frame.coords` holds Cartesian coordinates of real atoms only. Q-Chem `READ` stores a reference in `frame.input_geometry.read` and leaves the coordinate array empty.

| Container | Access or relationship | Purpose |
| --------- | ---------------------- | ------- |
| `QMModelChemistry` | `model_chemistry` | Method family, method, reference, functional, basis, dispersion, spin treatment and requested solvation. |
| `QMBasisSet` | Records in `model_chemistry.basis_sets` | Basis roles and scopes: orbital, auxiliary, ECP and element/atom-specific assignments. |
| `QMResourceRequest` | `resource_request` | CPU count, memory, program-specific options and raw directives. |
| `QMTaskRequest` | Records in `task_requests` | Single point, optimization, frequency, scan, derivative order, target state and requested properties. |
| `ScanCoordinate` | `task_requests[0].scan_coordinates` | Ordered scan axes with zero-based atom indices, start, stop, increment and optional restraint force constant. |
| `ExcitedStateRequest` | Records in `excited_state_requests` | Method, requested roots, target root, spin channels and root following. |
| `ActiveSpace` | `active_space` in requests or results | Active electrons, orbital count and active/inactive/frozen orbital lists. |
| `MultireferenceStateBlock` | Records in `MultireferenceRequest.state_blocks` | Root counts, reference space and active space grouped by multiplicity and symmetry. |
| `MultireferenceRequest` | Records in `multireference_requests` | Multireference method, state blocks, thresholds and requested corrections. |
| `ExplicitSolventRequest` | ORCA input `explicit_solvent_requests` | Solvent placement count, droplet/cluster settings and solvent-file requests. |

### Periodic structures and topology

[CP2K](formats/cp2kinp.md) and [VASP](formats/poscar.md) frames keep each lattice vector in one row of `frame.cell`. Both `frame.cell` and Cartesian `frame.coords` use Å. The flags in `frame.pbc` record periodicity along the three axes. A missing cell or unknown periodicity is `None`. Check the cell on each frame when the box changes.

[CP2K output](formats/cp2kout.md) can contain an energy without positions for that evaluation. Check `frame.atoms` before using the geometry. Use `frame.check_export("xyz")` to see which periodic fields a molecular format would discard.

You can also import the types below directly from `molop`. See [periodic structures and bonds across cell boundaries](periodic.md) for coordinate conversion, bonding and storage examples.

| Container | Access or relationship | Purpose |
| --------- | ---------------------- | ------- |
| `PeriodicCell` | `frame.periodic_cell` | Lattice vectors, periodic axes, cell parameters, reciprocal vectors and minimum images. |
| `PeriodicStructure` | `frame.periodic_structure` | Independent structure in source atom order with a cell, positions, site properties and periodic bonds. |
| `PeriodicBond` | `frame.periodic_bonds` | Atom indices, integer translation of the destination cell and bond order. |
| `PeriodicTopology` | `frame.periodic_topology` | Distinct neighbor images, coordination numbers and connected components. |
| `PeriodicComponent` | `structure.topology.components` | Atom indices of a connected component and the number of independent directions it spans. |

### Coordinates and comments

| Container or type | Access or relationship | Purpose |
| ----------------- | ---------------------- | ------- |
| `CoordinateContainer` | Generic ordered coordinate records | `items`, indexing, iteration and separation of real atoms from dummy/ghost atoms. |
| `AtomInInternalCoords` | One internal-coordinate atom | Reference indices, distance, angle, dihedral and dummy/ghost flags. |
| `InternalCoords` | Collection of `AtomInInternalCoords` | Internal/Cartesian coordinate conversion; lengths use Å and angles degrees. |
| `CoordinateParameter` | One coordinate parameter or scan variable | Name, raw expression, start, stop and step count. |
| `CoordinateParameters` | Collection of `CoordinateParameter` | Ordered parameters, scans and available numeric values. |
| `Comment`, `CommentContainer` | File or frame `comments` | Text, raw source, source line and ordered annotations; `CommentKind` identifies the annotation kind. |

Cartesian structure resides directly in frame `atoms`, `coords`, `charge` and
`multiplicity`; `coords` has shape `(N, 3)`. Distinguish observed coordinates,
internal-coordinate conversions and generated SMILES 2D coordinates by provenance.

When coordinates are present, changing the atom count would leave the rows out of alignment
and raises `ValueError` before the edit takes effect. Create a new structure with matching
atoms and coordinates to change the count. Converting units with `frame.coords.ito("bohr")`
preserves the supplied graph and the input file's internal coordinates.

### Energy, thermochemistry, solvation and status

| Container | Common access | Purpose |
| --------- | ------------- | ------- |
| `Energies` | `frame.energies` | Reference, electronic and method-resolved energies; `total_energy` selects an available total. |
| `EnergyObservation` | Records in `energies.observations` | `method`, `quantity_semantics` and `source_label` distinguish totals, correlation corrections and components. |
| `ThermalInformations` | `frame.thermal_informations`, `frame.thermal_variants` | Zero-point energy, thermal corrections, U/H/G, entropy, heat capacity and temperature/pressure/low-frequency conditions. Additional models or conditions follow in source order. |
| `ImplicitSolvation` | `solvent` | Recognized output solvent, model, atomic-radius scheme and dielectric constants. |
| `Status` | `status` | SCF convergence and normal termination as separate fields. |
| `GeometryOptimizationStatus` | `geometry_optimization_status` | Completion, energy/force/displacement criteria, thresholds and source-reported convergence. |
| `IRCPoint`, `ScanPoint` | `frame.path_point`, `job.path_frames` | IRC steps with direction and distances or scan points with axis values. Trial frames have `path_point` set to `None`. |

### Orbitals, populations, bond orders and total spin

| Container | Common access or relationship | Purpose |
| --------- | ----------------------------- | ------- |
| `MolecularOrbitals`, `MoleculeOrbital` | `frame.molecular_orbitals` and indexed orbitals | Alpha/beta energies, occupations, symmetry, total occupations, orbital basis and reported frontiers. |
| `NaturalAtomicOrbitals`, `NaturalAtomicOrbital` | Natural atomic orbital collection and records | Orbital/atom indices, angular momentum, type, occupancy and energy; collections can distinguish total/alpha/beta records. |
| `NaturalBondOrbitals`, `NaturalBondOrbital` | Natural bond orbital collection and records | Orbital type, bonding atoms, occupancy, energy and delocalization, with spin channels. |
| `ChargeSpinPopulations`, `AtomicPopulationSeries` | `frame.charge_spin_populations` and `populations[name]` | Extensible atom-aligned charge/spin series, retaining scheme, quantity, spin channel and source label. |
| `BondOrders`, `BondOrderMatrix` | `frame.bond_orders` and `bond_orders[name]` | Extensible atom-pair matrices retaining scheme, spin, print threshold and missing-entry reason. |
| `TotalSpin` | `frame.total_spin` | `spin_square` and `spin_quantum_number` for the spin-squared expectation and spin quantum number. |

Natural orbital types can represent independently supplied data. Consult each
format page to determine whether its reader populates them automatically.

### Vibrations, response and other properties

| Container | Common access or relationship | Purpose |
| --------- | ----------------------------- | ------- |
| `Vibrations`, `Vibration` | `frame.vibrations` and indexed modes | Frequencies, masses, force constants, IR, mode vectors, Raman activities, depolarization and mode/method identity. |
| `Polarizability` | `frame.polarizability` | Dipole, polarizability, quadrupole/higher multipoles and electronic spatial extent. |
| `NMR`, `ShieldingTensor` | `frame.nmr` and `nmr.shielding_tensors` | Per-atom shielding tensors, isotropic/principal/anisotropic values and K/J coupling matrices with components. |
| `SinglePointProperties` | `frame.single_point_properties` | Vertical IP/EA, global electrophilicity, atom-resolved Fukui indices and specialized properties such as FOD. |
| `Dispersions` | Independent dispersion-property records | `C6AA` and `C8AA`, distinct from a requested empirical dispersion correction. |

Forces and Hessians reside in `frame.forces` and `frame.hessian`. Their
`*_atom_order`, `*_axis_order` and `*_orientation` fields describe array conventions.

### Electronic states and multireference results

| Container | Common access or relationship | Purpose |
| --------- | ----------------------------- | ------- |
| `ElectronicConfiguration` | Records in `ElectronicState.configurations` | Configurations, coefficients, weights, occupations and orbital indices. `amplitude_type` and `spin_channel` preserve printed X/Y and spin labels. |
| `ElectronicState` | Records in `ElectronicStates.states` | Total/excitation energy, root, spin/symmetry, oscillator strength, permanent and transition dipoles, state populations and explicit ground-state identity. |
| `ElectronicStates` | `frame.electronic_states` | States and views as a state table, transitions or electronic spectrum. `preliminary_states` keeps the initial solve separate. |
| `MultireferenceResult` | `frame.multireference_result` | Output method, active space, states, corrections and diagnostics. |

### Generic representations and export

| Container | Purpose | Main fields |
| --------- | ------- | ----------- |
| `BaseDataClassWithUnit` | Shared foundation for unit-aware records, numeric and summary export. | `to_unitless_dump()`, `to_unitless_dump_with_unit_keys()` |
| `PropertyPoint`, `PropertySeries` | Individual observations and ordered series. | `value`, `uncertainty`, `points`, axis labels and metadata |
| `TensorProperty` | Generic tensor with a reference frame. | `tensor`, `frame`, `metadata` |
| `PropertyTable` | Equal-length column data retaining quantity units. | `columns`, `row_labels`, `column_names`, `row()` |
| `PropertyTransition` | Transition between two states. | Initial/final indices, energy, wavelength, oscillator strength and transition dipole |
| `SpectralBand`, `Spectrum` | Bands and collections of bands/transitions. | Center, width, intensity, assignment and `bands` / `transitions` |
| `PropertyBundle` | Properties grouped by data shape. | Scalar, vector, tensor, table, spectrum, series and transition mappings |

Containers exposing `to_property_bundle()` can produce generic views; vibrations
provide `to_ir_spectrum()` and `to_raman_spectrum()`. Export retains available
metadata without completing unreported quantities. See [source evidence and
serialization](behavior/serialization.md) for export options.

### Provenance and parsing status

| Record or type | Access or relationship | Purpose |
| -------------- | ---------------------- | ------- |
| `SourceSpan` | Frame or segment `source_span` | Byte, character and line ranges for locating source text. |
| `SourceSegmentEvidence` | File `source_segments` | Step provenance, tasks, status, original frame count and retained frames. |
| `SidecarSource` | Frame `sidecar_sources` | Companion kind, path and byte count, with SHA-256 when source evidence is enabled. |
| `ParserProvenance` | File `parser_provenance` | Parser/dependency versions and effective configuration. |
| `ParseDiagnostic` | File or frame diagnostics | Code, severity, scope, associated field and message. |
| `ParsePresence`, `ParseCompleteness` | `parse_presence`, `parse_completeness` | Content presence and parsing completeness, distinct from calculation convergence. |

These types live in `molop.io.base_models.source`. Use `capture_source_evidence=True`
to request additional provenance. See [source evidence and serialization](behavior/serialization.md)
for source tracing and export.

## Cross-QM semantic rules

### Calculation setup and results

Prefer `model_chemistry`, `resource_request` and request containers when reading
setup across programs. Flat `method`, `functional`, `basis_set` and `keywords`
fields are convenience projections. Gaussian R/U/RO reference types reside in
`spin_treatment`; functionals retain normalized dispersion suffixes alongside
the correction identifier, for example `functional="B3LYP-GD3BJ"` and
`dispersion_correction="GD3BJ"`.

Frequency, NMR, excited-state and explicit-solvent requests describe intended
tasks. Results require corresponding output data. Basis comparisons should
include roles and scopes in `basis_sets`, not just the main basis string.

`resource_request.memory` and `request_memory` both give the total requested memory
for the job. MolOP selects binary units (B, KiB, MiB, GiB, …) to keep the magnitude
in `[0, 1024)` and retains fractional values. Use `memory.m_as("byte")` to compare
sizes and `to_unitless_dump_with_unit_keys()` to keep units in exported keys.

- Gaussian `%mem=96GB` requests 96 GiB (98,304 MiB) for the job.
  Without a suffix, Gaussian counts [8-byte words](https://www.cenapad.unicamp.br/parque/manuais/Gaussian/00000483.htm).
  For example, `%mem=131072` requests 1 MiB.
  `%mem=96 GB` and `%mem=96GB` are equivalent. MolOP defaults to one CPU and
  800 MiB for omitted GJF input directives. Unprinted log requests and explicit
  values that cannot be parsed stay `None`.
- ORCA `%maxcore 4000` sets a [per-process budget](https://www.faccts.de/docs/orca/6.0/manual/contents/structure.html)
  of 4000 MB, available as `resource_request.memory_per_process`. With `! PAL8`,
  the total is 32,000 MB (about 29.8023 GiB). Without a parallel directive,
  ORCA defaults to one process and the total is 4000 MB. If the output omits
  the input echo, the request stays unknown. Runtime MPI counts only affect timing estimates.

### Units, atom order and orientation

| Quantity | Shared default unit | Normalization |
| -------- | ------------------- | ------------- |
| Coordinates | Å | Convert Bohr to Å, preserving source atom order. |
| Electronic/orbital energies | Hartree (Eh) | Keep total, reference and correlation corrections separate. |
| Thermal corrections/totals | kcal/mol | Interpret printed Hartree per particle before conversion to molar quantities. |
| Entropy and heat capacities at constant volume (`C_V`) and pressure (`C_P`) | cal/(mol·K) | Temperature K and pressure atm; missing conditions remain unknown. |
| Forces/Cartesian Hessian | Eh/Bohr and Eh/Bohr² | Convert gradients through `F = -dE/dR`; printed forces are not negated again. |
| Frequency/reduced mass/force constant | cm⁻¹, amu and mdyne/Å | Preserve mode identity and normalization separately. |
| IR intensity/Raman activity | km/mol and Å⁴/amu | Preserve their distinct quantity names. |
| Dipole/polarizability | Debye and Bohr³ | Interpret tensor component ordering together with orientation. |
| Shielding/K and J coupling | ppm and Hz | Shielding differs from chemical shift; K and J remain distinct. |
| Calculation time | s | `cpu_time` and `wall_time` are independent; `running_time` aliases `wall_time`. |

Use `.to(...)` or `.m_as(...)` for another compatible unit. Equal units do not
establish equal reference frames. `forces` has shape `(N, 3)` and the Hessian
`(3N, 3N)`; compare atom order, axis order and input/standard/source orientation.
Unknown orientation stays unknown; tensors are not all rotated automatically.
Frames validate population lengths, bond-order matrix sizes and displacement atom
counts against their atoms. Each optional per-mode array is either absent or aligned
with all stored frequencies; incomplete tables must not shift values to another mode.

### Calculation time

Calculation files and frames expose `cpu_time` for CPU usage and `wall_time` for
elapsed wall-clock duration. `running_time` is an alias of `wall_time` in every
format. Missing wall time remains `None`, even when CPU time is available; CPU
time is never added to elapsed time or divided by a requested core count.

`cpu_time_source` distinguishes printed CPU durations (`observed`) from fallback
estimates (`estimated`); `None` means the source is unknown. For ORCA, missing CPU
time is estimated as wall time × process count, using the printed runtime MPI count
first, then `%pal nprocs` or `PALn`. A complete printed input without a parallel
request uses ORCA's serial default of one process. Unknown wall time or process
count leaves CPU time unknown. `cpu_time_num_processes` records the multiplier.
This estimate assumes every process uses the full elapsed duration; it does not
measure CPU utilization or exclude waiting time.

File totals sum each quantity independently across the selected source segments.
If any selected segment lacks a quantity, its file total stays unknown. With
`only_last_frame=True`, file timing follows the retained source segment, while
frame timing remains local to the stored frame. Gaussian file scopes prefer
printed job totals and frame scopes prefer local Link timings; these alternative
records are not added together. File summary columns distinguish CPU and wall time.
Any estimated segment makes the CPU total `estimated`; the process multiplier is
retained only if it is the same across all selected segments. File summaries also
include `CPUTimeSource` and `CPUTimeNumProcesses` when available.

### Energies and thermochemistry

`energies.total_energy` selects an available total in container-defined order:
`electronic_energy`, then CCSD(T), CCSD, MP5 through MP2, then `reference_energy`.
Method-specific fields remain available. Check method and source labels when
comparing protocols; this convenience field alone does not establish equal methods.

Thermochemistry uses these definitions, where `Eel` is electronic energy:

- `U_0 = Eel + ZPVE`;
- `U_T = Eel + TCE`;
- `H_T = Eel + TCH`;
- `G_T = Eel + TCG`.

Gaussian logs distinguish corrections from electronic-plus-thermal totals.
FCHK corrections derived by subtraction retain equations in `derivations`.
An incremental ORCA enthalpy correction alone is not `TCH`; its printed entropy
energy term is divided by temperature to obtain entropy. xTB retains available
thermal summaries and RRHO/QRRHO conditions. PySCF prints both heat capacities. Each additional temperature or pressure record appears in `thermal_variants` in source order.

Compare free energies alongside temperature, pressure, `entropy_model`, frequency
scaling, mode-exclusion cutoff, `rotor_reference_frequency` and imaginary-frequency
treatment. The HO/rotor interpolation reference differs from a mode-exclusion
threshold. FCHK totals alone do not establish an entropy model.

### Orbitals and spin

Alpha/beta arrays align by orbital index. Missing or shorter channels are padded
without discarding the longer channel. Padding does not establish shared spectra;
energies are shared only when a restricted shared reference is established.

`orbital_basis` distinguishes shared spatial, spin-resolved and unknown orbitals.
`total_occupancies` retains spatial-orbital totals; `occupancy_origin` identifies
observed, electron-count-derived, restricted or high-spin occupations. Closed-shell
totals can split equally; integer occupations with high-spin evidence can split
by spin. Other uncertain spin occupations remain unknown. Omitted xTB ranges are
not unoccupied orbitals; fractional occupations alone do not establish HOMO/LUMO
or SOMO identity. Reported frontiers reside in `reported_homo_index` and `reported_lumo_index`.

`spin_square` represents `<S²>`. The derived
`spin_quantum_number = sqrt(<S²> + 1/4) - 1/2` is an effective spin that can differ
from ideal spin for a contaminated wavefunction. Input multiplicity does not
replace an observed `<S²>`.

### Real-space grids

`frame.grid` holds a `ScalarGrid` of samples from a [Cube file](formats/cube.md).
`origin` is the first point and each row of `axes` gives one step, both in Bohr.
`shape` counts samples along the three axes. The last dimension of a multichannel
array follows `channel_ids`, or file order when IDs are absent. `kind` and `unit`
describe the quantity stored in `values`. `orientation` identifies the corresponding
molecular orientation. `nuclear_charges` retains the effective charges from the file.

### Wavefunctions, basis functions and matrices

Use `frame.wavefunction` to access a `Wavefunction` from [Molden](formats/molden.md),
[WFN](formats/wfn.md), [ORCA JSON](formats/orcajson.md), [Gaussian FCHK](formats/g16fchk.md),
[Psi4 FCHK](formats/psi4fchk.md), [Q-Chem FCHK](formats/qchemfchk.md), or the corresponding tables in
[Gaussian](formats/g16log.md), [ORCA](formats/orcaout.md), [Psi4](formats/psi4out.md), [PySCF](formats/pyscfout.md) and [Q-Chem](formats/qchemout.md) logs.
An energy listing alone can populate `frame.molecular_orbitals` and leave
`frame.wavefunction` empty. Structure-only parsing skips wavefunction data.

With `sidecars=True`, a Gaussian, Psi4 or Q-Chem FCHK or an ORCA molecular JSON export can supply
overlap and density matrices when the coordinate orientation and basis
function order agree. Printed natural orbitals stay in `wavefunction`.
Canonical orbital energies remain available separately in `molecular_orbitals`
when the source supplies them.

| Field | Interpretation |
| --- | --- |
| `coefficients[i, j]` | Real coefficient of basis function `j` in orbital `i`. The shape is `(n_orbitals, n_functions)`. Basis-only and matrix-only data can have zero orbital rows. |
| `basis.functions[j]` | A `GaussianBasisFunction` with zero-based center and shell indices and either `cartesian_powers` or `spherical_m`. |
| `basis.exponents` and `basis.contraction_coefficients` | Radial data in `GaussianBasis`. Index both arrays with `primitive_slice`. Exponents use bohr⁻² and `scale_factor` is stored separately. |
| `energies`, `occupations`, `spins`, `symmetries` | Values in coefficient row order. Energies use Hartree. `electron_count` sums the stored occupations, which may cover only a subset. Natural orbital occupations go in `occupations`. |
| `source_indices`, `ao_labels`, `ao_center_indices` | Original orbital numbers and printed AO labels in source order. Center indices start at zero. |
| `density_matrices`, `overlap_matrix` | Separate density matrices keyed by source label. Both axes use the same basis function order as the overlap matrix. |
| `orthonormal_basis` | FCHK transformation with one row per independent function and `n_functions` columns. |

Check `wf.basis` and `wf.n_orbitals` separately. Logs may print coefficients and
AO labels without exponents. `basis.normalization` records how to interpret the
radial terms. `normalized_primitives` uses contraction weights on normalized
primitives. `included_in_contraction_coefficients` and `included_in_mo_coefficients`
indicate where the normalization factors are already included. `source` means
the file values are retained with an unconfirmed convention. `basis.spherical_phase`
records the `standard` or `orca` phase convention for real spherical harmonics.
`frame.format_transform("molden")` and `frame.format_transform("wfn")` convert
column order and phases and use the coordinate orientation of the wavefunction.

### Populations and bond orders

Enumerate populations with `population_items()` / `population_names` and bond
orders with `bond_order_items()` / `bond_order_names`. Compare `scheme`, population
`quantity` and `spin_channel`; different schemes and total/alpha/beta results
remain separate.

`populations["mulliken_charges"].values` is atom-aligned;
`bond_orders["mayer_bond_order"].values` is an atom-pair matrix. Wiberg, Mayer, MO
and other schemes use the same record type with open scheme names. Unprinted
pairs in thresholded tables remain unknown; `print_threshold` and `missing_reason`
explain omissions. Printed zero and permitted negative values remain unchanged.
Embedding bond orders in RDKit annotates existing chemical bonds without changing
the molecular graph. Values for nonbonded atom pairs remain in the frame matrix.

### Vibrations, IR and Raman

`mode_indices` are internal zero-based identifiers; `source_mode_indices` retain
printed mode numbers, with `None` for modes without a printed number. Frequencies, spectra
and displacements align by mode identity; selection preserves both identifiers.

Mode arrays use `(mode, atom, xyz)` order. Source `normalization`, `mass_weighting`,
`orientation` and atom order stay attached. Vectors are not rescaled to force
agreement across programs. The Å displacement unit is a storage convention;
normalized-vector magnitudes are not experimental absolute amplitudes.

`IR_intensities` stores IR intensity and `raman_activities` Raman activity.
Gaussian P/U ratios reside in `raman_depolarization_ratios_polarized` and
`raman_depolarization_ratios_unpolarized`; unspecified polarization uses the
unsuffixed field. Ratios are dimensionless. Activity excludes experimental laser
and temperature factors. `raman_scattering_cross_sections` uses Å²/sr, separate from Raman activities in Å⁴/amu.
xTB `frequency_method` and `raman_activity_method` can
differ; unprinted vectors and depolarization remain absent.

### NMR and electric response

`ShieldingTensor.atom_index` is a zero-based source-order index;
`coupling_atom_indices` identifies coupling-matrix axes. A frame with N atoms
requires an N × N matrix if the indices are omitted. For a subset, list the
source atom indices in matrix order. K, J and FC/SD/PSO/DSO
components remain separate. Without isotope information, FCHK K does not supply J.

Shielding tensors and printed isotropic/principal/anisotropic values are retained
separately; absent scalars can be derived from the tensor. `anisotropy_convention`
identifies the convention: shared fallback uses Haeberlen, while a format can
preserve its program's convention. A chemical shift requires a reference;
unknown tensor orientation also prevents direct component-wise comparison.
Dipole/polarizability units are converted by source section, with packed-component
ordering documented on the format page.

### Electronic states, status and missing values

`ElectronicState.state_index` is a unique non-negative identifier within a collection.
`ElectronicStates` assigns the smallest available index to each unnumbered entry in
order and leaves the supplied object unchanged. `root` retains the program's root
number. `is_ground_state=True` / `False` / `None`
means explicit ground state, excited state or unknown. Neither list position nor
root zero alone establishes a ground state. Excited-only collections still export
transitions; an unstored initial ground state can have no internal index while
source labels remain attached.

`job.status.normal_terminated` describes program termination. In a calculation frame,
`is_normal` and `is_error` use only that frame's SCF and termination evidence.
A frame can therefore have `is_normal=None` in a normally terminated file.
The [field index](model_fields.md) shows both cases.

- `is_TS` requires a frequency table with exactly one imaginary mode and no explicit frame failure.
  `vibrations.imaginary_idxs` counts negative frequencies and modes marked imaginary by the
  source, including values rounded to zero.
- `is_optimized` requires a positive `geometry_optimization_status.geometry_optimized`.
  A frame with more than one imaginary frequency fails this check. A frame without
  frequencies can pass it, so check the frequency table separately when selecting minima.

Unknown orbital energies, bond orders and coupling cells use `np.nan`; unknown
occupations and labels use `None`. Fields allowing missing values export missing
entries as JSON `null`; `array_mode="ndarray"` can retain array NaN. Printed zeros
remain zero. An absent container, an empty array and a missing array element are
different cases when comparing or exporting results.

SMILES 2D coordinates, graphs recovered from coordinates and fakeG text are
generated data. Conversion uses existing data without performing a new quantum
calculation. Shared containers unify access and interpretation while preserving
program-specific information and physical conventions.
