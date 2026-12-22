# Wavefunction test files

The water geometry is the [PTB water example](../xtbout/water_raman_ptb_6_7_1.xyz).
All water calculations used the same Cartesian coordinates in Å before any
program-specific reorientation. The log and formatted checkpoint files are
excerpts with the original scientific tables. Local paths, unrelated records
and trailing spaces were removed.

| Files | Program and calculation |
| --- | --- |
| `water.molden`, `water.wfn` | PySCF 2.15.1, RHF/STO-3G. Both writers received the same converged orbitals. |
| `angular.molden`, `angular.wfn` | PySCF 2.15.1, synthetic single-center d, f and g shells with exponents 0.85, 1.15 and 0.55. Each orbital uses normalized consecutive integers on one shell in PySCF order. |
| `ion.log`, `ion.fchk`, `ion.wfn` | Gaussian 16 C.01, water cation doublet, `UHF/STO-3G IOp(3/33=1) GFInput Pop=Full NoSymm Output=WFN`. |
| `ion.out`, `ion.molden.input` | ORCA 5.0.4, water cation doublet, UHF/STO-3G with `P_MOs 1`, `P_Basis 2`, `P_Density 1` and `P_Overlap 1`. The export used `orca_2mkl ion -molden`. |
| `ion.json` | The same ORCA 5.0.4 calculation exported with `orca_2json` and all densities enabled. The base name, kinetic energy and core Hamiltonian matrices were omitted. |
| `natural.log`, `natural.fchk` | Gaussian 16 C.01, neutral water, `MP2/STO-3G GFInput Pop=(NO,Full) Density=Current`. |
| `rohf.log` | Gaussian 16 C.01, water cation doublet, `ROHF/STO-3G GFInput Pop=Full`. |
| `gfprint.log` | Gaussian 16 C.01, neutral water, `RHF/6-31G(d) GFPrint Pop=Full`, excerpt ending before the coefficient matrix. |
| `subset.log` | Gaussian 16 C.01, neutral F₂ at 1.4 Å, `RHF/6-31G Pop=Regular NoSymm`. Only orbitals 5 through 14 have printed coefficients. |

The PySCF exports used `pyscf.tools.molden.from_scf` or `from_mo` and
`pyscf.tools.wfn_format.write_mo` with MO coefficients, energies and occupations.
The tests compare orbital values at common spatial points, density matrices
and orthonormality, so no external chemistry executable is required.
