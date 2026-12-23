# PySCF calculations

The logs and companion files were generated for MolOP with PySCF 2.15.1 on Linux.
Files beginning with `old_` use PySCF 2.8.0. Tests run on the saved results
without importing PySCF, geomeTRIC or PyBerny.

For a detailed log, copy the first script between the two `#INFO:` markers into
`run.py` in an empty directory. Set `OMP_NUM_THREADS=1` and
`OPENBLAS_NUM_THREADS=1`, then run `python -u run.py > job.out 2>&1`.
The geometry optimizations used geomeTRIC 1.1.1 and PyBerny 0.7.0.
The output omits host names, installation paths, timestamps, temporary file names,
terminal colors and the geomeTRIC banner. The companion files use the same stem
as the corresponding log. The final digits and orbital phases can vary by build.

The four logs at verbosity 3 use the water geometry and RHF/STO-3G settings in
`water.out`, with these changes after creating the molecule.

- `water_v3.out` runs only `mf.kernel()`.
- `water_v3bad.out` sets `mf.max_cycle = 1` before the kernel.
- `water_an3.out` calls `mf.analyze()` after the kernel.
- `water_opt_only3.out` calls `pyscf.geomopt.geometric_solver.optimize(mf, maxsteps=2)`
  after the kernel.

The `water_fail` script intentionally raises a Python exception after a successful
SCF calculation. The `water_nonconv`, `water_cc_bad` and `water_tdnc` logs
limit different iterative solvers. `water_lin` contains redundant basis functions.
`water_td0` changes PySCF's printed orbital index origin to zero.

The coefficient checks compare PySCF's raw AO tables with independent
`pyscf.tools.molden.from_scf` output. `water_raw` uses the same setup as
`water`, with higher verbosity and `with_meta_lowdin=False`. WFN files were
written with `pyscf.tools.wfn_format.write_mo`. The `water_cube` example uses
`pyscf.tools.cubegen.density` on a 4 × 4 × 4 grid.
