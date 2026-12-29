---
template: conversion-matrix.html
hide:
  - toc
---

# Format conversion matrix

**Choose one row for your output.** A **+** means you can supply that data at export.
For example, POSCAR needs a cell (**Req⁺**) from the frame or `cell=`.
Select a format, marker or argument for details and code.

<!-- conversion-matrix -->

[Writer requirements and arguments (CSV)](../../assets/writer-requirements.csv) · [Frame trials (CSV)](../../assets/frame-conversion-matrix.csv) · [File examples (CSV)](../../assets/conversion-matrix.csv) · [Formats](format_support.md)

## Read the table

- The table, `check_export()` and plan change detection share each writer's declarations.
  The table lists data each mode can use. The writer also checks array shapes, coordinate
  orientation, option combinations and multi-frame constraints.
- **Req** marks data the mode needs. **Opt** marks data it can use if present and consistent.
  A **+** means the writer accepts that information at export. Required data still have to be supplied.
  The last column shows common arguments. Select it for the complete list of format-specific arguments,
  including the ones you must pass explicitly. In the details, `/` separates alternatives.
  For instance, `method, basis_set / route_section` means you can supply both method and basis
  or pass a Gaussian route section.
- **State** means charge and spin multiplicity. **Job** means saved instructions for the target program
  or settings for a new job, such as `method="HF", basis_set="sto-3g", task="sp"`.
  **Extra settings** cover resources and additional input sections. **Metadata** includes titles,
  comments, atom labels and orbital annotations. You can supply individual optional fields.
  For example, POSCAR accepts `title=` and `coordinate_mode=` independently.
  **Orbitals** require a basis expansion, nuclear charges, orbital coefficients and matching axes.
  Orbital energies or a basis set name alone cannot supply a density.
- **Use graph** accepts `rdmol` or `omol`. A bond table (`bonds`) also needs elements,
  formal charges (`formal_charges`) and unpaired electron counts (`formal_num_radicals`) in atom order.
  **Infer graph** needs elements, positions and state. Check connectivity and bond orders.
  See [periodic topology](periodic.md#polyacetylene) for polymers crossing cell boundaries and
  [writer requirements](#requirements) for native sections and external geometry references.
- **Frame** writes one object. **File** examples select the last frame. Run the examples from the repository root.
  **Frame trials** provide only the listed attributes, without a file path or source format.
  A failed check reports the first missing data the writer encountered. Check again after supplying them.
  Choose **Arguments only** to try an empty frame. For example, `incar=` and `kpoints=` each provide
  everything their respective writer needs.
- **File examples** show individual inputs. Nine of the 14 xTB logs provide final positions
  and five lack a complete coordinate table. The details show separately when `sidecars=True`
  supplies additional data for the same job.

The example results come from actual exports in memory. In the file examples, stop after
`check_export` for a quick check. Run `format_transform(check, return_report=True)` to reproduce
the table. For example, a polymer repeat in POSCAR can pass preflight for SDF. During export,
the writer may fail to reconstruct a finite molecule and report `graph` as missing.

## Check your file

This example supplies only the atoms and positions of a hydrogen molecule. Replace `job` with the result of `AutoFileParser(path)` to check your file.

```python
from molop import AutoMemoryParser

job = AutoMemoryParser("2\nhydrogen\nH 0 0 0\nH 0 0 .74\n")
for target in ("xyz", "poscar", "molden"):
    check = job[-1].check_export(target)
    print(target, check.ok, check.writer_modes, check.missing)
print(job[-1].check_export("molden", structure_only=True).ok)
```

??? example "Preflight results"

    ```text
    xyz True ('geometry',) ()
    poscar False ('cell',) ('cell',)
    molden False ('orbitals',) ('wavefunction.basis', 'wavefunction.coefficients', 'wavefunction.occupations')
    True
    ```

If `check.ok` is `False`, inspect `check.failure.hint`. Once the check passes, call
`job[-1].format_transform(check)` to execute it. Graph reconstruction, sampling and rendering
take place during execution. See [exact transform behavior](behavior/transforms.md) for
multi-frame output and path rules.

### Inspect a writer's declarations

`check.writer_modes` identifies the modes selected for this export. `check.writer_requirements`
contains their declarations. Use `get_writer_requirements()` to inspect all modes before selecting a frame.

When you reuse a plan, MolOP selects fields to check based on the arguments and available
representations. For example, writing an existing Cube grid usually skips orbital coefficients.
Sampling an orbital uses those coefficients. Some fields affect only a notice, such as the
warning that XYZ drops forces. They add no required inputs to the table.
See [reusing a plan after edits](../guides/conversion.md#refresh).

```python
from molop.io.codec_registry import get_writer_requirements

for mode in get_writer_requirements("cube"):
    print(mode.name, mode.required_fields, mode.required_args)

mode, = get_writer_requirements("poscar")
print(mode.optional_fields, mode.allowed_args)
```

??? example "Field names and writer arguments"

    ```text
    grid ('atoms', 'coords', 'grid') ()
    orbital ('atoms', 'coords', 'orbitals') ('field', 'orbitals')
    density ('atoms', 'coords', 'orbitals', 'occupations') ('field',)
    spin ('atoms', 'coords', 'orbitals', 'occupations') ('field',)
    ('selective_dynamics', 'metadata') ('cell', 'coordinate_mode', 'title')
    ```

`required_fields` and `optional_fields` name the table columns. Each item in `mode.required` and
`mode.optional` lists frame paths in `attributes`, other representations in `alternatives` and
supplemental parameters in `arguments`. `argument_groups` shows which options work together.
For Cube, the `orbitals` column covers the basis,
coefficients and nuclear charges. The argument `orbitals=0` selects the orbital to sample.

### Supply a cell or job settings at export

All three writers accept the same duck-typed object with elements and coordinates.
XYZ uses those attributes directly. Supply a cell for POSCAR, or an electronic state and calculation settings
for a new ORCA single-point job. These arguments apply only to the call that receives them.

```python
from types import SimpleNamespace
from molop import PeriodicCell
from molop.io.codec_registry import write_frame

sites = SimpleNamespace(atom_symbols=["H", "H"], coords=[[0, 0, 0], [0, 0, 0.74]])
xyz = write_frame("xyz", sites)
box = PeriodicCell(vectors=[[10, 0, 0], [0, 10, 0], [0, 0, 10]])
poscar = write_frame("poscar", sites, cell=box)
settings = dict(charge=0, multiplicity=1, method="HF", basis_set="sto-3g", task="sp")
orca = write_frame("orcainp", sites, **settings)
assert set(vars(sites)) == {"atom_symbols", "coords"}
```

The box is illustrative. Choose the physical cell or calculation box for your system.
For an existing MolOP frame, use `check = frame.check_export("orcainp", **settings)` and,
if it succeeds, `frame.format_transform(check)`. You can also pass an existing scalar grid with
`grid=`. See [Cube export and sampling](formats/cube.md#sampling).

## Required frame data by target { #requirements }

Geometry below means finite N×3 Cartesian `coords` in `atoms` or `atom_symbols` order. Bare positions use Å. Pint length arrays are converted automatically. Modes, orbitals and grids with `orientation="standard"` use `standard_coords`. Molecular input jobs can reuse the frame's charge and spin multiplicity or take explicit `charge` and `multiplicity` values. Structured target instructions can be reused. Free-text keywords from other programs need translation.

| Target | Required data by mode | Format constraints and exceptions |
| --- | --- | --- |
| [`xyz`](formats/xyz.md){ #to-xyz } | <!-- writer:xyz --> | Keep comments on one line. Plain XYZ omits the molecular graph. Check `Lattice` and `pbc` in extended XYZ if you need a cell. |
| [`sdf`](formats/sdf.md){ #to-sdf } | <!-- writer:sdf --> | Check reconstructed bond orders and stereochemistry. A graph without a conformer cannot establish the original 3D structure. |
| [`smi`](formats/smi.md){ #to-smi } | <!-- writer:smi --> | A single atom can have no bonds. Chirality requires known or assignable stereochemistry. The output omits 3D coordinates. |
| [`cml`](formats/cml.md){ #to-cml } | <!-- writer:cml --> | Check coordination bonds and hydrogen counts. A single cell may contain only fragments of a molecule. |
| [`poscar`](formats/poscar.md){ #to-poscar } | <!-- writer:poscar --> | The 3×3 cell must be invertible. Supplying `cell=PeriodicCell(...)` keeps Cartesian positions fixed. Each file holds one frame and preserves existing selective dynamics flags. Reading assumes 3D periodicity. |
| [`incar`](formats/incar.md){ #to-incar } | <!-- writer:incar --> | Supply tags as a mapping or a complete document. INCAR contains no lattice or positions. See [Create a VASP input directory](formats/vaspinp.md). |
| [`kpoints`](formats/kpoints.md){ #to-kpoints } | <!-- writer:kpoints --> | Three positive integers produce a Γ-centered mesh. A mapping can specify a shifted Monkhorst–Pack mesh or weighted points. Each file describes one sampling scheme. |
| [`vaspinp`](formats/vaspinp.md){ #to-vaspinp } | <!-- writer:vaspinp --> | One directory per structure. Provide INCAR with k points or set `KSPACING` in INCAR. Supply a local POTCAR before running VASP. |
| [`xdatcar`](formats/xdatcar.md){ #to-xdatcar } | <!-- writer:xdatcar --> | Each 3×3 cell must be invertible. Cells may vary between frames. Combined frames must have identical elements in the same order. Use `include_selective_dynamics=True` for existing flags. Reading assumes 3D periodicity. |
| [`gjf`](formats/gjf.md){ #to-gjf } | <!-- writer:gjf --> | An empty route produces a template. `molecule_specifications` can supply geometry and state. `Geom=Check` still needs the state. `Geom=AllCheck` reads it from the checkpoint. Checkpoint geometry precludes an explicit connectivity section. `add_gjf_connectivity=True` uses an explicit graph or infers bonds for the requested charge and multiplicity. |
| [`orcainp`](formats/orcainp.md){ #to-orcainp } | <!-- writer:orcainp --> | A new job needs calculation instructions. Resource settings alone are insufficient. Native `%coords` or `%compound` blocks can be reused. Supply files referenced by `xyzfile`, `gzmtfile` or `pdbfile` at run time. |
| [`qcheminp`](formats/qcheminp.md){ #to-qcheminp } | <!-- writer:qcheminp --> | Native `$molecule READ` can reference the preceding structure or a file. A `READ` reference alone supplies no coordinates for another program. Explicit FSM geometry also needs `product_coords`. |
| [`psi4inp`](formats/psi4inp.md){ #to-psi4inp } | <!-- writer:psi4inp --> | Saved `drivers` can be used without `psi4_options`. A native molecule block alone yields no calculation task. Pass extra settings in `options`. |
| [`cp2kinp`](formats/cp2kinp.md){ #to-cp2kinp } | <!-- writer:cp2kinp --> | **Isolated molecules are supported.** If the frame lacks a cell, pass a calculation box with `cell=` for Quickstep and use `pbc=(False, False, False)`. A first box given as bare vectors defaults to 3D periodicity. For a cell with unknown axes, pass `pbc=` or a `PeriodicCell` with known axes. A `structure_only=True` template can omit the box and excludes electronic settings. |
| [`molden`](formats/molden.md){ #to-molden } | <!-- writer:molden --> | Orbitals take priority, with shells through g. Vibrations need one Cartesian displacement per frequency. Mass-weighted displacements alone are insufficient. Intensities are optional. A Raman activity column requires the IR intensities. `structure_only=True` omits orbitals and modes and conflicts with `occupied_only=True`. |
| [`wfn`](formats/wfn.md){ #to-wfn } | <!-- writer:wfn --> | The Gaussian basis must expand to Cartesian primitives. Energy levels alone are insufficient. `occupied_only=True` keeps positive occupations. Shells through h and up to 999 atoms are supported. Check placeholders for missing orbital energies, total energy and virial ratio. |
| [`cube`](formats/cube.md){ #to-cube } | <!-- writer:cube --> | A stored grid needs `origin`, three independent steps in `axes` and `values`. [Sampling with `field=`](formats/cube.md#sampling) needs real Gaussian orbitals and matching normalization. Orbital row indices start at zero. Spin density needs spin channels or a closed shell. An explicit zero-atom grid can retain its empty atom table. |
| [`fakeg`](formats/fakeg.md){ #to-fakeg } | <!-- writer:fakeg --> | `frame.format_transform("fakeg")` includes a standalone header. Only a reference energy can populate `SCF Done`. The synthetic termination line cannot establish a successful Gaussian run. |

## File examples and data sources

These notes describe the default example for each reader. The PET and polyacrylonitrile
VASP data come from the [NOMAD Polymers dataset](https://doi.org/10.17172/NOMAD/2016.01.27-1)
by Tran et al. See [periodic structures](periodic.md) for image bonds and
[structure recovery](../guides/structure-recovery.md) for molecular graph reconstruction.

| Source | Available data and limitations in this example |
| --- | --- |
| [`xyz`](formats/xyz.md){ #from-xyz } | The water molecule has three atoms and positions. Its comment lacks a lattice. Extended XYZ can supply `Lattice` and `pbc` in the comment. |
| [`sdf`](formats/sdf.md){ #from-sdf } | The V2000 record contains 24 atoms, 24 bonds and 3D coordinates. It has no lattice property. |
| [`smi`](formats/smi.md){ #from-smi } | The input specifies connectivity and chirality. The four explicit atoms have a generated 2D layout. Implicit hydrogens remain implicit. Prepare a conformer before a 3D calculation. |
| [`cml`](formats/cml.md){ #from-cml } | The water record supplies coordinates for three atoms, two O–H single bonds, charge and multiplicity. Writers can use the supplied graph directly. |
| [`poscar`](formats/poscar.md){ #from-poscar } | The initial PET relaxation cell has 22 sites. The oblique chain extends into adjacent images. The repeat is only a fragment. |
| [`xdatcar`](formats/xdatcar.md){ #from-xdatcar } | Twelve variable-cell frames were converted from the PET relaxation `vasprun.xml`. The example selects the final 22 sites and lattice. |
| [`cp2kinp`](formats/cp2kinp.md){ #from-cp2kinp } | The water input contains a cell, PBE settings and atom kinds. Basis names and grid cutoffs do not supply calculated orbital coefficients or field values. |
| [`cp2kout`](formats/cp2kout.md){ #from-cp2kout } | The water log contains positions, energy, forces and a 7×8×9 Å cell. The axes are unspecified, so `pbc=None`. A template or VASP structure reads back with 3D periodicity. |
| [`vaspout`](formats/vaspout.md){ #from-vaspout } | The polyacrylonitrile relaxation gives 14 positions, cell, energy, forces and stress. It has no Gaussian orbitals to sample. |
| [`vasprun`](formats/vasprun.md){ #from-vasprun } | This polyacrylonitrile job matches the OUTCAR cell and energy. Nitrile groups cross a cell face and need image-aware bonds. |
| [`gjf`](formats/gjf.md){ #from-gjf } | The neutral singlet water input supplies geometry, charge, multiplicity and an HF/STO-3G Raman request. Computed normal modes are absent. |
| [`g16log`](formats/g16log.md){ #from-g16log } | Three water frequencies have matching displacements. The energy levels lack orbital coefficients. Check the checkpoint file before reusing the Gaussian route. |
| [`g16fchk`](formats/g16fchk.md){ #from-g16fchk } | Neutral water has a full HF/STO-3G wavefunction and three modes. Orbital coefficients and occupations allow density sampling. The connection table supplies both O–H bonds. |
| [`orcainp`](formats/orcainp.md){ #from-orcainp } | Embedded H₂ positions and a PBE0 gradient request are available. The input contains no calculation results. |
| [`orcaout`](formats/orcaout.md){ #from-orcaout } | The last step contains geometry, energy, orbital levels and reusable ORCA directives. The basis expansion and orbital coefficients are missing. |
| [`orcahess`](formats/orcahess.md){ #from-orcahess } | Three atoms, a Hessian and normal modes support vibration export. A Hessian cannot supply orbitals or lattice vectors. |
| [`orcajson`](formats/orcajson.md){ #from-orcajson } | The water cation has positions, unrestricted orbitals, charge +1 and multiplicity 2. Its finite graph retains the positive charge and unpaired electron on oxygen. |
| [`engrad`](formats/engrad.md){ #from-engrad } | Three positions, total energy and nine gradient components. The example sets charge +1 and multiplicity 2 from the matching invocation `-c 1 -u 1`. |
| [`qcheminp`](formats/qcheminp.md){ #from-qcheminp } | The water Z-matrix resolves to Cartesian positions. The single-point TDA request and solvent settings are retained. |
| [`qchemout`](formats/qchemout.md){ #from-qchemout } | The MP2 example contains geometry and energy. The main log lacks a complete Gaussian basis and orbital coefficients. |
| [`qchemfchk`](formats/qchemfchk.md){ #from-qchemfchk } | The water solvent calculation provides geometry and a wavefunction. WFN output uses placeholders for total energy and virial ratio. |
| [`psi4inp`](formats/psi4inp.md){ #from-psi4inp } | The native water input includes a basis and B3LYP optimization and frequency calls. The frequency request contains no mode data. |
| [`psi4out`](formats/psi4out.md){ #from-psi4out } | The log provides water positions and energy. Use `sidecars=True` to load seven orbitals from the matching `water_hf.fchk`. |
| [`psi4fchk`](formats/psi4fchk.md){ #from-psi4fchk } | Water geometry, an RHF wavefunction and energy are available. WFN output uses a placeholder for the virial ratio. |
| [`pyscfout`](formats/pyscfout.md){ #from-pyscfout } | The log provides water positions and energy. Use `sidecars=True` to load seven orbitals from the matching `water.molden`. |
| [`xtbout`](formats/xtbout.md){ #from-xtbout } | The `final structure` of this chloromethane optimization prints all five positions for direct XYZ output. Other logs can omit them. |
| [`gxtbout`](formats/gxtbout.md){ #from-gxtbout } | The log lists O, H, H in order. `sidecars=True` adds positions and vibrations from the matching `water.xyz` and `g98.out`. The cell and orbitals remain unavailable. |
| [`xtbaux`](formats/xtbaux.md){ #from-xtbaux } | The selected `xtbopt.xyz` supplies a water geometry and energy. Other companion types carry different data. |
| [`molden`](formats/molden.md){ #from-molden } | The example contains water geometry, `[GTO]` and `[MO]`. Other Molden files containing only vibrations or geometry cannot export orbitals. |
| [`wfn`](formats/wfn.md){ #from-wfn } | Three atomic centers, seven orbitals and 21 primitives are available. Molden output uses uncontracted shells because the original contractions cannot be recovered. |
| [`cube`](formats/cube.md){ #from-cube } | Water positions and a 4×4×4 density grid are available. The sampled region defines no physical unit cell. Density values cannot uniquely determine the orbitals. |
