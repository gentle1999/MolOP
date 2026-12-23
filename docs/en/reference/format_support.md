# Format Support

<!-- format-support-overview -->

This page summarizes MolOP's built-in format support. Each format page describes
the information that can be read or written, the supported scope, and known
boundaries. The coverage statements are tested against the registered codecs.

=== "Choose by workflow"

    - Start with [`xyz`](formats/xyz.md), [`sdf`](formats/sdf.md), or [`smi`](formats/smi.md)
      for structure files.
    - Use [`gjf`](formats/gjf.md), [`orcainp`](formats/orcainp.md), [`qcheminp`](formats/qcheminp.md), [`psi4inp`](formats/psi4inp.md) for calculation inputs.
    - Use [`g16log`](formats/g16log.md), [`g16fchk`](formats/g16fchk.md), [`orcaout`](formats/orcaout.md),
      [`psi4out`](formats/psi4out.md), [`psi4fchk`](formats/psi4fchk.md),
      [`pyscfout`](formats/pyscfout.md), [`qchemout`](formats/qchemout.md),
      [`qchemfchk`](formats/qchemfchk.md) or [`xtbout`](formats/xtbout.md)
      for calculation results.
    - Use [`orcahess`](formats/orcahess.md) and [`orcajson`](formats/orcajson.md) for ORCA companions.
    - Use [`gxtbout`](formats/gxtbout.md) for standalone g-xTB and [`xtbaux`](formats/xtbaux.md) for companions.
    - Use [`molden`](formats/molden.md) and [`wfn`](formats/wfn.md) to read and write wavefunctions.
    - Use [`cube`](formats/cube.md) for orbital, density and electrostatic potential grids.
    - Use [`fakeg`](formats/fakeg.md) when a Gaussian-like text rendering is required from parsed data.

=== "Choose by extension"

    Extensions are only candidate hints. `.out` and `.log` can belong to more
    than one QM output format, so content probing determines the final reader.
    See the table below for the complete extension-to-codec mapping.

| Group | Formats | Summary |
| ----- | ------- | ------- |
| Structure formats | [`xyz`](formats/xyz.md), [`sdf`](formats/sdf.md), [`smi`](formats/smi.md), [`cml`](formats/cml.md) | Coordinate/graph structure IO and rendering. |
| QM input formats | [`gjf`](formats/gjf.md), [`orcainp`](formats/orcainp.md), [`qcheminp`](formats/qcheminp.md), [`psi4inp`](formats/psi4inp.md) | Read and write Gaussian, ORCA, Q-Chem and Psi4 inputs. |
| QM output formats | [`g16log`](formats/g16log.md), [`g16fchk`](formats/g16fchk.md), [`psi4out`](formats/psi4out.md), [`psi4fchk`](formats/psi4fchk.md), [`pyscfout`](formats/pyscfout.md), [`qchemout`](formats/qchemout.md), [`qchemfchk`](formats/qchemfchk.md), [`orcaout`](formats/orcaout.md), [`orcahess`](formats/orcahess.md), [`orcajson`](formats/orcajson.md), [`engrad`](formats/engrad.md), [`xtbout`](formats/xtbout.md), [`fakeg`](formats/fakeg.md), [`gxtbout`](formats/gxtbout.md), [`xtbaux`](formats/xtbaux.md), [`molden`](formats/molden.md), [`wfn`](formats/wfn.md), [`cube`](formats/cube.md) | Read QM results and companion files. Read and write wavefunctions and grids. Render Gaussian-like text from Gaussian results. |
| Special readers | [OpenBabel fallback](formats/openbabel-fallback.md) | Unknown-extension fallback through OpenBabel-compatible readers. |

| Format ID | Typical Extensions | Read | Write | Support Page |
| --------- | ------------------ | ---- | ----- | ------------ |
| `xyz` | `.xyz` | Yes | Yes | [XYZ](formats/xyz.md) |
| `sdf` | `.sdf`, `.sd`, `.mol` | Yes | Yes | [SDF/MOL](formats/sdf.md) |
| `smi` | `.smi`, `.txt` | Yes | Yes | [SMILES](formats/smi.md) |
| `gjf` | `.gjf`, `.gif`, `.com`, `.gau`, `.gjc` | Yes | Yes | [Gaussian input](formats/gjf.md) |
| `g16log` | `.log`, `.out`, `.g16`, `.gal`, `.irc`, `.gau`, `.g98`, `.fakeg` | Yes | No | [Gaussian output](formats/g16log.md) |
| `g16fchk` | `.fchk`, `.fch`, `.fck` | Yes | No | [Gaussian formatted checkpoint](formats/g16fchk.md) |
| `qchemout` | `.out`, `.log`, `.qcout`, `.qout`, `.qchemout` | Yes | No | [Q-Chem output](formats/qchemout.md) |
| `qchemfchk` | `.fchk`, `.fch`, `.fck` | Yes | No | [Q-Chem formatted checkpoint](formats/qchemfchk.md) |
| `psi4out` | `.out`, `.log`, `.dat`, `.psi4out` | Yes | No | [Psi4 output](formats/psi4out.md) |
| `psi4fchk` | `.fchk`, `.fch`, `.fck` | Yes | No | [Psi4 formatted checkpoint](formats/psi4fchk.md) |
| `pyscfout` | `.out`, `.log`, `.pyscfout`, `.stdout` | Yes | No | [PySCF output](formats/pyscfout.md) |
| `orcainp` | `.inp` | Yes | Yes | [ORCA input](formats/orcainp.md) |
| `qcheminp` | `.in`, `.inp`, `.qcin`, `.qin`, `.qchem`, `.qcheminp` | Yes | Yes | [Q-Chem input](formats/qcheminp.md) |
| `psi4inp` | `.dat`, `.in`, `.inp`, `.psi4`, `.psithon`, `.psi4inp` | Yes | Yes | [Psi4 input](formats/psi4inp.md) |
| `orcaout` | `.out`, `.log`, `.orcaout` | Yes | No | [ORCA output](formats/orcaout.md) |
| `orcahess` | `.hess` | Yes | No | [ORCA Hessian and vibrations](formats/orcahess.md) |
| `orcajson` | `.json` | Yes | No | [ORCA wavefunction JSON](formats/orcajson.md) |
| `engrad` | `.engrad` | Yes | No | [Energy and gradient](formats/engrad.md) |
| `xtbout` | `.out`, `.log`, `.xtbout` | Yes | No | [xTB output](formats/xtbout.md) |
| `gxtbout` | `.out`, `.log`, `.gxtbout`, `.gxtb` | Yes | No | [Standalone g-xTB output](formats/gxtbout.md) |
| `xtbaux` | `hessian`, `gradient`, `vibspectrum`, `.json` | Yes | No | [xTB and g-xTB auxiliary files](formats/xtbaux.md) |
| `molden` | `.molden`, `.moldeninput`, `.moldenin`, `.mld`, `.molf`, `.molden.input`, `.molden.inp` | Yes | Yes | [Molden](formats/molden.md) |
| `wfn` | `.wfn` | Yes | Yes | [WFN](formats/wfn.md) |
| `cube` | `.cube`, `.cub` | Yes | Yes | [Cube real-space grids](formats/cube.md) |
| `cml` | `.cml` | No | Yes | [CML writer](formats/cml.md) |
| `fakeg` | `.fakeg` | No | Yes | [Gaussian-like renderer](formats/fakeg.md) |
| OpenBabel fallback | Unknown or OpenBabel-supported extensions | Yes | No | [OpenBabel fallback](formats/openbabel-fallback.md) |

!!! note
    Suffixes are not always unique. For example `.out` and `.log` can be ORCA,
    xTB, or Gaussian output, and `.gau` can be Gaussian input or output. Reader
    selection uses extension candidates plus content checks; non-matching readers
    must raise `FormatMismatchError` so that the next candidate can be tried.
