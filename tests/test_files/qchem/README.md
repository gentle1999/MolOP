# Q-Chem result examples

The `basicQChem` directories come from [cclib at `188089947029`](https://github.com/cclib/cclib/tree/188089947029a71e51f9c423d84b91bf2d3b41bc/data/QChem).
See the [cclib license](LICENSE.cclib). The `QChem5.2` and `QChem5.3` regression logs
come from [cclib-data](https://github.com/cclib/cclib-data/tree/fe0f0f7fa4a36e3693a6ec36c5ce6250627bd7cf/QChem).
Each excerpt keeps the upstream filename. The documentation archive includes only the files used in its examples.

| Directory | Files | Retained information |
| --- | --- | --- |
| [basicQChem5.4](https://github.com/cclib/cclib/tree/188089947029a71e51f9c423d84b91bf2d3b41bc/data/QChem/basicQChem5.4) | `water_mp2.out`, `water_ir.out` | Input echo and results through termination |
| [basicQChem5.4](https://github.com/cclib/cclib/tree/188089947029a71e51f9c423d84b91bf2d3b41bc/data/QChem/basicQChem5.4) | `dvb_gopt.out` | Five geometries, SCF results, gradients, optimization steps, final geometry and timing |
| [basicQChem5.4](https://github.com/cclib/cclib/tree/188089947029a71e51f9c423d84b91bf2d3b41bc/data/QChem/basicQChem5.4) | `dvb_sp_un.out` | Open-shell calculation, energy levels, populations and dipole. Large coefficient, basis and density tables are omitted. |
| [basicQChem5.4](https://github.com/cclib/cclib/tree/188089947029a71e51f9c423d84b91bf2d3b41bc/data/QChem/basicQChem5.4) | `dvb_raman.out` | An auxiliary finite-difference energy, all 54 modes and thermochemistry. Repeated auxiliary SCFs are omitted. |
| [basicQChem6.0](https://github.com/cclib/cclib/tree/188089947029a71e51f9c423d84b91bf2d3b41bc/data/QChem/basicQChem6.0) | `water_hf_solvent_pcm_cpcm.out`, `water_hf_solvent_pcm_cpcm.fchk` | Solvated HF calculation with its complete formatted checkpoint |
| [QChem5.2](https://github.com/cclib/cclib-data/tree/fe0f0f7fa4a36e3693a6ec36c5ce6250627bd7cf/QChem/QChem5.2) | `HSO2F_TS.out` | First frequency job, one displaced SCF, final Hessian, restored reference geometry, modes and thermochemistry |
| [QChem5.2](https://github.com/cclib/cclib-data/tree/fe0f0f7fa4a36e3693a6ec36c5ce6250627bd7cf/QChem/QChem5.2) | `qchem_tddft_rpa.out` | Ground-state energy and all ten roots in each of the TDA and full TDDFT tables |
| [QChem5.3](https://github.com/cclib/cclib-data/tree/fe0f0f7fa4a36e3693a6ec36c5ce6250627bd7cf/QChem/QChem5.3) | `tddft.out` | Open-shell TDA states, MO energies, labelled coefficient blocks, Mulliken populations and dipole |
| [QChem5.3](https://github.com/cclib/cclib-data/tree/fe0f0f7fa4a36e3693a6ec36c5ce6250627bd7cf/QChem/QChem5.3) | `ts_30_irc.out` | The first two and last reported steps in each direction, a trial geometry and the unevaluated TS reprint at the end |

The scan excerpts come from [pymatgen-core at `99792fe92bf3`](https://github.com/materialsproject/pymatgen-core/tree/99792fe92bf328decad5d0dbe0cfa8c6bb9a1bd7/test-files/io/qchem/new_qchem_files) under its [MIT license](LICENSE.pymatgen).
`pes_scan_single_variable.qout` and `pes_scan_double_variable.qout` retain the final geometry at each of the first two grid points, the intervening optimization restart and the corresponding two rows in the scan summary.

These repositories supply Q-Chem output files. The tests check the printed numbers, units and independent physical relationships without using either repository's parser.

The log headers retain the job, welcome, version and start lines. Host details and paths were removed. Blank lines separate excerpts, trailing whitespace was removed, and the printed numeric values were preserved.
