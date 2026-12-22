# Psi4 regression data

These are small calculations run with the conda-forge build of Psi4 1.11 on Linux with one thread. The tests read saved outputs and require no Psi4 installation.

To reproduce a calculation, copy the top-level input between the dashed lines after `==> Input File <==` to `input.dat` in a fresh directory. Run `psi4 -n 1 -i input.dat -o job.out`. The numerical results can vary slightly with the libraries and convergence history. Some inputs intentionally fail or reach an iteration limit.

- `water_optfreq` runs an optimization followed by a frequency calculation. `h2_fd` includes displaced calculations inside a finite-difference job.
- `per_irc` follows the backward H₂O₂ IRC. The excerpt keeps the evaluated geometries, gradients, step summaries and final geometry. Lines marked `[...]` stand for omitted output. The accepted energies were checked against OptKing's separate IRC step report.
- `water_max`, `water_nonconv`, `water_optmax` and `water_fail` distinguish unconverged SCF, exhausted optimization steps and a driver error after a successful energy calculation.
- `eom_first` targets the first of three roots. `open_eom_sym` has a non-totally-symmetric ground state. In `eom_partial`, three of four requested states converged and the target energy is absent despite normal program termination.
- `pair_mp` and `pair_scaled` use two methods in the same process. Each results table includes multiple totals. The top-level calls identify the requested variants.
- The `oh_*` files include UHF, ROHF and UKS examples. `hbr` checks printed AO labels with a two-letter element. `water_mocart` and `water_mopure` exercise Cartesian and spherical basis functions.

The fixtures omit the build, contributor and add-on listings. Machine-specific paths and host information were replaced, trailing spaces stripped, mixed indentation in the OptKing banner expanded and punctuation standardized. Stored FCHK and Molden companions use the same stem as their output. Only companions used by the tests are included. The three downloads under `docs/assets/examples/psi4` are copies of the corresponding fixtures here.
