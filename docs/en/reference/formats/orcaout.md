# ORCA Output

<!-- format-support:orcaout -->

| Item | Value |
| ---- | ----- |
| Format ID | `orcaout` |
| Extensions | `.out`, `.log`, `.orcaout` |
| Read | Yes |
| Write | No |
| Registry role | Reader |
| Data level | Coordinates and QM results |

## Quick read

Download the [shared ORCA example](../../../assets/examples/water_mp2.out), then run:

```python
from molop import AutoParser

job = AutoParser("water_mp2.out", parser_detection="orcaout", n_jobs=1)[0]
frame = job[-1]
print(frame.qm_software, frame.method, job.status.normal_terminated)
print(frame.energies.total_energy.m_as("hartree"))
```

??? example "Output"

    ```text
    ORCA MP2 True
    -74.999374598107
    ```

The echoed input in this example requests 4 processes and 700 MB per process.
On both the file and its frames, `resource_request.num_cpu` and `request_num_cpu`
give the process count from `%pal nprocs` or `! PAL4`. With `%MaxCore 700`,
`resource_request.memory_per_process.m_as("MB")` gives 700. The total in
`resource_request.memory` and `request_memory` is 2800 MB (about 2.608 GiB).
If the echoed input omits parallel directives, MolOP uses one process.
If the input echo or `%MaxCore` is missing, the total stays `None`.

With `only_extract_structure=True`, the reader keeps coordinates and atomic masses and
skips results such as energies, gradients and vibrations. During full parsing, `frame.solvent`
uses the frame's printed CPCM dielectric constant and fills missing solvent settings from the input echo.
An interrupted output can still be identified by the `* O   R   C   A *` banner and the
`Program Version` record. Check `job.status.normal_terminated` for the program's
termination and `frame.status.scf_converged` for an individual SCF step. SCF convergence
alone can make `frame.is_normal` true even when there is no termination marker.

MolOP counts a mode as imaginary if its frequency is negative or ORCA prints
`***imaginary mode***`. When any marker is present, `frame.vibrations.reported_imaginary`
records its presence for each mode. A marked mode still counts when its printed value
rounds to `0.00` or `-0.00`. The frequency retains its printed value.
MolOP uses the original mode numbers to match displacements and spectra, including blocks with
symmetry labels such as `1-Au`. The reader removes five or six leading external modes
only when they print as unmarked zeros starting at mode 0. A complete 3N-row table with exactly
three leading unmarked zeros is treated as a translation-only projection, keeping modes from
index 3 onwards. Even very small nonzero frequencies are retained.
A damaged frequency row or a missing or repeated mode number
invalidates that table. A damaged displacement or intensity table leaves valid frequencies available.
Spectral arrays require one row for each mode. For example, if a transition state's IR table lists
only real modes, `IR_intensities` is empty. The imaginary frequency and its displacement remain
available in `frequencies` and `vibration_modes` when printed.
Malformed rows in the printed Cartesian coordinate table raise an error.

If the last `FINAL SINGLE POINT ENERGY` record in a frame is malformed or overflows,
the value stays missing. MolOP never substitutes a numeric prefix or an earlier iteration.

In electronic absorption spectra, distinct roots retain their own oscillator strengths
and transition dipoles even at identical energies. Matching favors `STATE` rows with
compatible energy, multiplicity, symmetry and root number. Each row is used at most once.

| Feature | Support | Scope | Limits |
| ------- | ------- | ----- | ------ |
| <!-- feature-area:Molecular orbitals -->Molecular orbitals | Partial | Orbital energies, fractional occupations, alpha/beta channels and printed symmetry labels are structured. | Spin channels are aligned by source orbital index. Unprinted energies use `np.nan` in quantity arrays and `null` on JSON export; occupations and symmetry labels use `None`. Printed coefficient matrices are stored in `wavefunction`. |
| <!-- feature-area:Wavefunction and AO matrices -->Wavefunction and AO matrices | Partial | Reads `NewGTO`, MO coefficients, AO labels, overlap and density matrices. | Printed AO labels remain available without a basis listing. Binary `.gbw` files are unsupported. |
| <!-- feature-area:Thermochemistry -->Thermochemistry | Partial | The last temperature block supplies ZPVE, thermal corrections, internal energy, enthalpy, Gibbs energy, entropy, molecular mass and rotational constants; temperature and pressure are exposed on the frame. | Entropy energy terms are divided by temperature. Heat capacities and additional partition-function diagnostics are unavailable. |
| <!-- feature-area:Software metadata, frames, and status -->Software metadata, frames and status | Partial | Reads software name, version, jobs, geometry frames, normal termination and runtime. | Only recognized banners, coordinate tables and termination markers are supported; truncated files can lack status or properties. |
| <!-- feature-area:Energies -->Energies | Partial | Preserves final total, reference and supported correlation energies in Hartree. | Method-specific corrections and decompositions may be unmapped; correlation corrections are not total energies. |
| <!-- feature-area:Forces and geometry optimization -->Forces and geometry optimization | Partial | Builds force arrays from complete Cartesian gradients and reads optimization criteria, thresholds and completion. | Not every optimizer diagnostic is mapped; missing or truncated gradients do not produce complete force arrays. |
| <!-- feature-area:Vibrations and vibrational spectra -->Vibrations and vibrational spectra | Partial | Frequencies, source mode indices, Cartesian normal modes, legacy/modern IR intensities, Raman activities and depolarization ratios are structured. | Mode-resolved arrays require complete rows aligned to stored frequencies. Raman activities omit experimental laser and temperature factors. |
| <!-- feature-area:Charge and spin populations -->Charge, spin populations and bond orders | Partial | Mulliken, Loewdin and Hirshfeld charge/spin tables, printed Mayer bond orders and the expectation value of total spin squared are structured. | Mayer matrices retain unprinted entries as NaN (JSON null) and preserve the print threshold; reduced orbital populations, Mayer valence diagnostics and other unsupported schemes remain unavailable. |
| <!-- feature-area:Solvation -->Solvation | Partial | Reads recognized CPCM/SMD models, solvent names and printed parameters. | Full solvent energy decompositions are unavailable; a solvent name or input request does not establish a free-energy correction. |
| <!-- feature-area:Excited states and multireference results -->Excited states and multireference results | Partial | Reads supported TDDFT, ADC2, EOM-CCSD, STEOM-CCSD, STEOM-DLPNO-CCSD and ROCIS state energies and electric-dipole transition properties. | SOC, magnetic-dipole and velocity forms remain separate from electric-dipole results; multireference input requests do not establish parsed output results. |
| <!-- feature-area:Response properties -->Electric response, NMR and total spin | Partial | Polarizability, NMR shielding tensors and isotropic spin-spin J matrices are structured, with shielding principal values, anisotropy and FC/SD/PSO/DSO J contributions. | Full Cartesian coupling tensors and SD/FC cross terms are not exposed. Coupling matrices retain source atom indices and use NaN (JSON null) for unprinted entries. |

Raman values are available as `frame.vibrations.raman_activities` (`angstrom^4/amu`) and
`raman_depolarization_ratios` (dimensionless). Use `to_raman_spectrum()` to obtain a spectrum
whose band intensities hold activities. The units and activity interpretation follow the
[ORCA manual](https://www.faccts.de/docs/orca/6.0/manual/contents/typical/properties.html#raman-spectra).

## ORCA 6 and companion files

ORCA 6 can limit the virtual orbitals listed under `ORBITAL ENERGIES`. When
`MOLECULAR ORBITALS` contains additional consecutively numbered orbitals and the
overlapping energies and occupations agree, the reader extends the orbital
table and preserves its original precision. It also converts the zero-based
rows in `CARTESIAN GRADIENT (ANALYTIC)` to forces.

`AutoFileParser("job.out", sidecars=True)` looks for a [Hessian](orcahess.md),
a [gradient](engrad.md) and a [Cube grid](cube.md) with the same stem.
For the wavefunction, it looks for a [molecular JSON export](orcajson.md),
then a [Molden](molden.md) or [WFN](wfn.md) file, and uses the first match.
You can also select `sidecars="job.molden.input"`.
See [reading logs and companion files together](../../guides/parsing.md).

## Property sources and reading conventions

<!-- parsing-basis:start -->

The table maps file contents to MolOP data. See [data containers and cross-QM
semantics](../data_model.md) for shared units, indices and missing values.

The references below use ORCA 6.0/6.1 manuals and tutorials to explain syntax,
quantities and printed units. MolOP support is defined on this page; older
output headers and column orders can differ.

| Property and references | File marker or data source | Reading or writing convention |
| -------- | -------------------------- | ----------------------------- |
| <!-- parsing-basis:Molecular orbitals --><!-- source:ORCA-OUTPUT --><!-- source:ORCA-METHOD -->Molecular orbitals ([Output controls][output], [Wavefunction types][hftype]) | `ORBITAL ENERGIES`; `SPIN UP/DOWN ORBITALS`; `occupation/E(Eh)/E(eV)/Irrep`; `omitted-orbital notices` | Keep printed occupations and energy units, reference/spin identity and source labels. Restricted sharing requires evidence; fractional open-shell totals do not imply equally split spin occupations. Missing energies use NaN; occupations use None. |
| <!-- parsing-basis:Wavefunction and AO matrices -->Wavefunction and AO matrices | `BASIS SET IN INPUT FORMAT`, `MOLECULAR ORBITALS`, `OVERLAP MATRIX`, `DENSITY` | Expand element basis sets in geometry order and keep the printed `pz, px, py` ordering. Separate spin channels for coefficients and densities. |
| <!-- parsing-basis:Thermochemistry --><!-- source:ORCA-THERMO -->Thermochemistry ([Thermochemistry][thermo], [Thermodynamics tutorial][thermo-tutorial]) | `Last THERMOCHEMISTRY AT block`; `Electronic/Zero point/thermal/enthalpy/Gibbs energies`; `Final entropy term` | Keep totals and corrections distinct, converting printed Eh/particle to kcal/mol. Derive U₀/corrections relative to E(el), and S from the printed entropy-energy term divided by T. Retain T/P, masses and rotation metadata; an incremental ORCA correction is not a total correction. |
| <!-- parsing-basis:Software metadata, frames, and status --><!-- source:ORCA-INPUT --><!-- source:ORCA-COORD --><!-- source:ORCA-RESOURCE --><!-- source:ORCA-UNITS -->Software metadata, frames and status ([Input structure][input], [Coordinates][coordinates], [Parallelism and memory][parallel], [Units][units]) | `Program Version`; `echoed INPUT FILE`; `coordinate/SCF/optimization boundaries`; `ORCA TERMINATED NORMALLY`; `TOTAL RUN TIME` | Read software/version, tasks/resources and status separately. Coordinates prefer the printed Å layout; AU coordinates convert from Bohr, while its MASS column remains amu. Frame/segment source spans establish membership; normal termination alone does not establish every convergence field. `wall_time` and its `running_time` alias convert printed day/hour/minute/second/millisecond fields to seconds; file totals sum selected segment durations. Missing `cpu_time` falls back to wall time × process count with `cpu_time_source="estimated"` and `cpu_time_num_processes`. Prefer the runtime MPI count, then `%pal nprocs` / `PALn`; complete serial input defaults to one. Unknown wall time or count leaves CPU time unknown. This is an estimate, following the [cclib ORCA approach][cpu-estimate], rather than a measured CPU counter. |
| <!-- parsing-basis:Energies --><!-- source:ORCA-ENERGY -->Energies ([Energies and gradients][energy], [MP2][mp2]) | `FINAL SINGLE POINT ENERGY`; `E(SCF)/MPn/CC reference/correlation/total labels` | Map final/reference/correlated totals separately in Eh, retaining source observations and distinguishing correlation correction from a total. Method identity limits which label can populate which field. |
| <!-- parsing-basis:Forces and geometry optimization --><!-- source:ORCA-OPT -->Forces and geometry optimization ([Geometry optimization][optimization], [Numerical gradients][gradient]) | `CARTESIAN GRADIENT`; `geometry-convergence values/limits`; `optimization-converged markers` | `forces` = negative gradient in Eh/Bohr; source atom order remains explicit. Criteria, thresholds and completion are observed independently; truncated/missing gradients are not padded as zeros. |
| <!-- parsing-basis:Vibrations and vibrational spectra --><!-- source:ORCA-VIB -->Vibrations and vibrational spectra ([IR and Raman][vibrations]) | `VIBRATIONAL FREQUENCIES`; `NORMAL MODES`; `IR SPECTRUM Int/T**2`; `RAMAN SPECTRUM activity/depolarization` | Align printed mode IDs with cm⁻¹ frequencies, Cartesian vectors and km/mol IR. Modern IR uses `Int` (km/mol), excluding its `T**2` atomic-unit column; legacy IR follows the older table header. Activity is Å⁴/amu; unspecified polarization uses the unsuffixed ratio field. Preserve normalization/source axes and omit incomplete optional tables. |
| <!-- parsing-basis:Charge and spin populations --><!-- source:ORCA-POP -->Charge, spin populations and bond orders ([Populations and Mayer analysis][population]) | `MULLIKEN/LOEWDIN/HIRSHFELD atomic charge/spin tables`; `Mayer bond orders larger than threshold` | Charge/spin series retain scheme and channel; Mayer records retain the print threshold. Atom-pair matrices use source atom indices and preserve NaN for unprinted pairs rather than zero. |
| <!-- parsing-basis:Solvation --><!-- source:ORCA-SOLVENT -->Solvation ([Solvation][solvation]) | `CPCM/SMD/solvation section labels and echoed input solvent options` | `solvent` reflects recognized model/name and printed metadata. Input solvation requests and output energy corrections remain distinct; a solvent name does not establish a free energy. |
| <!-- parsing-basis:Excited states and multireference results --><!-- source:ORCA-EXCITED -->Excited states and multireference results ([Excited states][excited]) | `Covered TD/ADC/EOM/STEOM/ROCIS root tables`; `electric-dipole absorption spectrum` | Populate root/state energies in eV and covered electric-dipole transitions (atomic-unit vectors converted to Debye), with explicit state identity. SOC/magnetic/velocity spectra and unsupported MRCI/CASSCF result tables are not silently read as the same electric-dipole state collection; multireference input requests do not prove parsed results. |
| <!-- parsing-basis:Response properties --><!-- source:ORCA-ELECTRIC --><!-- source:ORCA-NMR --><!-- source:ORCA-SPIN -->Electric response, NMR and total spin ([Electrical properties][electric], [NMR][nmr], [SCF][scf], [UHF spin diagnostics][spin]) | `DIPOLE MOMENT/raw polarizability`; `Total shielding tensor (ppm)`; `J[...] / isotropic coupling summary`; `<S**2>` | Electric dipole vectors convert from ea₀ to Debye; retain polarizability tensors. NMR shielding uses ppm, J uses Hz with source atom-index mapping and independent contributions. <S²> is observed; effective S is derived via sqrt(<S²>+1/4)-1/2. None of these are inferred from multiplicity alone. |

<!-- parsing-basis:end -->

[input]: https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/input.html
[coordinates]: https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/coordinates.html
[parallel]: https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/parallel.html
[output]: https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/output.html
[hftype]: https://www.faccts.de/docs/orca/6.1/manual/contents/modelchemistries/hftype.html
[energy]: https://www.faccts.de/docs/orca/6.0/manual/contents/typical/energygradients.html
[mp2]: https://www.faccts.de/docs/orca/6.1/manual/contents/modelchemistries/MP2.html
[population]: https://www.faccts.de/docs/orca/6.1/manual/contents/spectroscopyproperties/population.html
[scf]: https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/scf.html
[spin]: https://www.faccts.de/docs/orca/6.1/tutorials/prop/single_point.html
[vibrations]: https://www.faccts.de/docs/orca/6.1/manual/contents/spectroscopyproperties/vibrations.html
[thermo]: https://www.faccts.de/docs/orca/6.1/manual/contents/structurereactivity/thermochemistry.html
[thermo-tutorial]: https://www.faccts.de/docs/orca/6.1/tutorials/prop/thermo.html
[nmr]: https://www.faccts.de/docs/orca/6.1/manual/contents/spectroscopyproperties/nmr.html
[electric]: https://www.faccts.de/docs/orca/6.1/manual/contents/spectroscopyproperties/electric.html
[optimization]: https://www.faccts.de/docs/orca/6.1/manual/contents/structurereactivity/optimizations.html
[gradient]: https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/numericalgradients.html
[solvation]: https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/solvationmodels.html
[excited]: https://www.faccts.de/docs/orca/6.1/manual/contents/spectroscopyproperties/excitedstates.html
[units]: https://www.faccts.de/docs/orca/6.1/manual/contents/orcaarchitecture/conversionfactors.html

[cpu-estimate]: https://github.com/cclib/cclib/blob/master/cclib/parser/orcaparser.py
