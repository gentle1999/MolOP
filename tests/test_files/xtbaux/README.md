# xTB and g-xTB test files

These are small calculations on water and linear CO₂. Each directory contains
one calculation. The water coordinates come from
[the PTB water example](../xtbout/water_raman_ptb_6_7_1.xyz).
The program paths were shortened, trailing spaces were removed and only the
text files needed to verify the readers were retained.

| Directory | Program | Invocation |
| --- | --- | --- |
| `linear` | xTB 6.7.1, edcfbbe | `xtb struc.xyz --hess --json` |
| `localized` | xTB 6.7.1, edcfbbe | `xtb water.xyz --lmo --molden` |
| `open` | g-xTB build of xTB 6.7.1, 26dd68d | `xtb water.xyz --gxtb -c 1 -u 1 --grad --molden` |
| `optimized` | g-xTB build of xTB 6.7.1, 26dd68d | `xtb water.xyz --gxtb --ohess --json --molden` |
| `ptb` | xTB 6.7.1, edcfbbe | `xtb water.xyz --ptb --alpha --json` |
| `standalone` | standalone gxtb 1.1.0 | `gxtb -c water.xyz -hess` |

The PTB JSON omits a stray leading comma in the original bond list.
The test restores it in memory to check both forms.
The linear example has five projected external modes and a very strong IR
band that overflows the field in stdout. The optimized geometry in stdout
is slightly different from the geometry of the final Hessian calculation.
The standalone program writes an unnumbered `vibspec` and uses a build date
in its banner. The inputs, restart files and parameter files are unnecessary
for running the tests.
