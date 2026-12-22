# Q-Chem result examples

These are excerpts from [cclib at `188089947029`](https://github.com/cclib/cclib/tree/188089947029a71e51f9c423d84b91bf2d3b41bc/data/QChem). The [upstream license](LICENSE.cclib) applies. Each filename matches the original.

| Directory | Files | Retained information |
| --- | --- | --- |
| [basicQChem5.4](https://github.com/cclib/cclib/tree/188089947029a71e51f9c423d84b91bf2d3b41bc/data/QChem/basicQChem5.4) | `water_mp2.out`, `water_ir.out` | Input echo and results through termination |
| [basicQChem5.4](https://github.com/cclib/cclib/tree/188089947029a71e51f9c423d84b91bf2d3b41bc/data/QChem/basicQChem5.4) | `dvb_gopt.out` | Five geometries, SCF results, gradients, optimization steps, final geometry and timing |
| [basicQChem5.4](https://github.com/cclib/cclib/tree/188089947029a71e51f9c423d84b91bf2d3b41bc/data/QChem/basicQChem5.4) | `dvb_sp_un.out` | Open-shell calculation, energy levels, populations and dipole. Large coefficient, basis and density tables are omitted. |
| [basicQChem5.4](https://github.com/cclib/cclib/tree/188089947029a71e51f9c423d84b91bf2d3b41bc/data/QChem/basicQChem5.4) | `dvb_raman.out` | An auxiliary finite-difference energy, all 54 modes and thermochemistry. Repeated auxiliary SCFs are omitted. |
| [basicQChem6.0](https://github.com/cclib/cclib/tree/188089947029a71e51f9c423d84b91bf2d3b41bc/data/QChem/basicQChem6.0) | `water_hf_solvent_pcm_cpcm.out`, `water_hf_solvent_pcm_cpcm.fchk` | Solvated HF calculation with its complete formatted checkpoint |

The log headers retain the job, welcome, version and start lines. Host details and paths were removed. Blank lines separate excerpts, trailing whitespace was removed, and the printed numeric values were preserved.
