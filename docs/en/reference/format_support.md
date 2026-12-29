# Format Support

<!-- format-support-overview -->

The table lists built-in readers and writers. A **Read** entry means that MolOP
can load that format. A **Write** entry means that the format can be an export
target. The frame data and options determine which targets are available.

Use the [format conversion matrix](conversion_matrix.md) to check the required
and optional fields and which arguments can supply them. Run `frame.check_export(target)`
on the frame you intend to export. A successful check may still require computation
such as reconstructing bonds or sampling an orbital during `format_transform`.

[Download the format examples](../../assets/examples/format-examples.zip) for this version.
Keep the directory layout when extracting. For example, `water_mp2.out` at the top level is
an ORCA log. `qchem/water_mp2.out` is a different calculation. The files in `vasp/` illustrate
independent inputs and outputs.

=== "Choose by workflow"

    - Use [`xyz`](formats/xyz.md) for coordinates. To retain bond orders and stereochemistry,
      use [`sdf`](formats/sdf.md), [`smi`](formats/smi.md) or [`cml`](formats/cml.md).
    - Read and write CP2K inputs with [`cp2kinp`](formats/cp2kinp.md). Read Quickstep results
      with [`cp2kout`](formats/cp2kout.md).
    - [Create a VASP input directory](formats/vaspinp.md) with POSCAR, INCAR, sampling via KPOINTS
      or `KSPACING` and optional local POTCAR data. You can also write
      [INCAR](formats/incar.md) or [KPOINTS](formats/kpoints.md) separately.
    - Read and write VASP structures and trajectories with [`poscar`](formats/poscar.md) and
      [`xdatcar`](formats/xdatcar.md). Read ionic results with
      [`vaspout`](formats/vaspout.md) and [`vasprun`](formats/vasprun.md).
    - Use [`gjf`](formats/gjf.md), [`orcainp`](formats/orcainp.md), [`qcheminp`](formats/qcheminp.md), [`psi4inp`](formats/psi4inp.md) for calculation inputs.
    - Use [`g16log`](formats/g16log.md), [`g16fchk`](formats/g16fchk.md), [`orcaout`](formats/orcaout.md),
      [`psi4out`](formats/psi4out.md), [`psi4fchk`](formats/psi4fchk.md),
      [`pyscfout`](formats/pyscfout.md), [`qchemout`](formats/qchemout.md),
      [`qchemfchk`](formats/qchemfchk.md) or [`xtbout`](formats/xtbout.md)
      for calculation results.
    - Use [`orcahess`](formats/orcahess.md) and [`orcajson`](formats/orcajson.md) for ORCA companions.
      [`engrad`](formats/engrad.md) reads energy and gradients from ORCA and xTB.
    - Use [`gxtbout`](formats/gxtbout.md) for standalone g-xTB and [`xtbaux`](formats/xtbaux.md) for companions.
    - Use [`molden`](formats/molden.md) and [`wfn`](formats/wfn.md) to read and write wavefunctions.
    - Use [`cube`](formats/cube.md) for orbital, density and electrostatic potential grids.
      [Sample orbitals and densities](formats/cube.md#sampling) from wavefunctions in a Gaussian basis.
    - Use [`fakeg`](formats/fakeg.md) when a Gaussian-like text rendering is required from parsed data.

=== "Choose by extension"

    Names and extensions select candidate readers. Content checks distinguish formats
    that share an extension, such as `.out` or `.log`. In automatic detection, reserved
    names such as `vasprun.xml` take precedence over generic extensions.

| Group | Formats | Summary |
| ----- | ------- | ------- |
| Structure formats | [`xyz`](formats/xyz.md), [`sdf`](formats/sdf.md), [`smi`](formats/smi.md), [`cml`](formats/cml.md), [`poscar`](formats/poscar.md), [`xdatcar`](formats/xdatcar.md) | Read and write molecular structures, periodic structures and trajectories. |
| QM input formats | [`gjf`](formats/gjf.md), [`orcainp`](formats/orcainp.md), [`qcheminp`](formats/qcheminp.md), [`psi4inp`](formats/psi4inp.md), [`cp2kinp`](formats/cp2kinp.md), [`incar`](formats/incar.md), [`kpoints`](formats/kpoints.md), [`vaspinp`](formats/vaspinp.md) | Read and write Gaussian, ORCA, Q-Chem, Psi4 and CP2K inputs. Write VASP controls and calculation directories. |
| QM output formats | [`g16log`](formats/g16log.md), [`g16fchk`](formats/g16fchk.md), [`psi4out`](formats/psi4out.md), [`psi4fchk`](formats/psi4fchk.md), [`pyscfout`](formats/pyscfout.md), [`qchemout`](formats/qchemout.md), [`qchemfchk`](formats/qchemfchk.md), [`orcaout`](formats/orcaout.md), [`orcahess`](formats/orcahess.md), [`orcajson`](formats/orcajson.md), [`engrad`](formats/engrad.md), [`xtbout`](formats/xtbout.md), [`fakeg`](formats/fakeg.md), [`gxtbout`](formats/gxtbout.md), [`xtbaux`](formats/xtbaux.md), [`molden`](formats/molden.md), [`wfn`](formats/wfn.md), [`cube`](formats/cube.md), [`cp2kout`](formats/cp2kout.md), [`vaspout`](formats/vaspout.md), [`vasprun`](formats/vasprun.md) | Read QM results and companion files. Read and write wavefunctions and grids. Render Gaussian-like text from frames with geometry and electronic state. |
| Special readers | [Open Babel fallback](formats/openbabel-fallback.md) | Tries installed plugins for unmatched files and recognizes MOL2 and PDB headers in text or bytes. |

| Format ID | Filenames and extensions | Read | Write | Support Page |
| --------- | ------------------ | ---- | ----- | ------------ |
| `xyz` | `.xyz` | Yes | Yes | [XYZ](formats/xyz.md) |
| `sdf` | `.sdf`, `.sd`, `.mol` | Yes | Yes | [SDF/MOL](formats/sdf.md) |
| `smi` | `.smi`, `.txt` | Yes | Yes | [SMILES](formats/smi.md) |
| `poscar` | `POSCAR`, `CONTCAR`, `POSCAR.*`, `CONTCAR.*`, `POSCAR-*`, `CONTCAR-*`, `.poscar`, `.contcar`, `.vasp` | Yes | Yes | [VASP POSCAR and CONTCAR](formats/poscar.md) |
| `incar` | `INCAR`, `.incar` | No | Yes | [VASP INCAR](formats/incar.md) |
| `kpoints` | `KPOINTS`, `.kpoints` | No | Yes | [VASP KPOINTS](formats/kpoints.md) |
| `vaspinp` | `.vaspinp` directory | No | Yes | [VASP input directory](formats/vaspinp.md) |
| `xdatcar` | `XDATCAR`, `XDATCAR.*`, `XDATCAR-*`, `.xdatcar` | Yes | Yes | [VASP XDATCAR](formats/xdatcar.md) |
| `cp2kinp` | `.inp`, `.in`, `.cp2k`, `.cp2kinp`, `.restart` | Yes | Yes | [CP2K Input](formats/cp2kinp.md) |
| `cp2kout` | `.out`, `.log`, `.cp2kout`, `.stdout` | Yes | No | [CP2K Output](formats/cp2kout.md) |
| `vaspout` | `OUTCAR`, `OUTCAR.*`, `OUTCAR-*`, `.outcar`, `.vaspout`, `.out`, `.log` | Yes | No | [VASP OUTCAR](formats/vaspout.md) |
| `vasprun` | `vasprun.xml`, `vasprun.xml-*`, `.xml`, `.vasprun` | Yes | No | [VASP vasprun.xml](formats/vasprun.md) |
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
| `engrad` | `engrad`, `.engrad` | Yes | No | [Energy and gradient](formats/engrad.md) |
| `xtbout` | `.out`, `.log`, `.xtbout`, `.gxtbout` | Yes | No | [xTB output](formats/xtbout.md) |
| `gxtbout` | `.out`, `.log`, `.gxtbout`, `.gxtb` | Yes | No | [Standalone g-xTB output](formats/gxtbout.md) |
| `xtbaux` | `.hessian`, `.hess`, `.gradient`, `.energy`, `.coord`, `.vibspectrum`, `.vibspec`, `.charges`, `.gfnff_charges`, `.wbo`, `.xtblmoinfo`, `.xtbopt.xyz`, `.xtbhess.xyz`, `.xtbopt.log`, `.json` | Yes | No | [xTB and g-xTB auxiliary files](formats/xtbaux.md) |
| `molden` | `molden`, `molden.inp`, `molden.input`, `.molden`, `.moldeninput`, `.moldenin`, `.mld`, `.molf`, `.molden.input`, `.molden.inp` | Yes | Yes | [Molden](formats/molden.md) |
| `wfn` | `.wfn` | Yes | Yes | [WFN](formats/wfn.md) |
| `cube` | `.cube`, `.cub` | Yes | Yes | [Cube real-space grids](formats/cube.md) |
| `cml` | `.cml`, `.xml` | Yes | Yes | [CML structures](formats/cml.md) |
| `fakeg` | `.fakeg` | No | Yes | [Gaussian-like renderer](formats/fakeg.md) |
| Open Babel fallback | Plugin-supported files, MOL2 and PDB text or bytes | Yes | No | [Open Babel fallback](formats/openbabel-fallback.md) |

!!! note
    `xtbaux` also recognizes native filenames such as `hessian`, `charges` and `xtbopt.xyz`.
    Both `xtb --gxtb` and standalone `gxtb` can use `.gxtbout`. Their readers are
    `xtbout` and `gxtbout` respectively. The `g16log` reader opens `.fakeg` files written
    by `fakeg`. The individual pages list filename conventions and data requirements.
