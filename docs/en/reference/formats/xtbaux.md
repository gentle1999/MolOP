# xTB and g-xTB companion files

<!-- format-support:xtbaux -->

Read a companion on its own or combine it with [xTB](xtbout.md) or
[standalone g-xTB](gxtbout.md) standard output. `xtbaux` provides reading only.
A property file can have an empty `frame.atoms` list. When an array implies an
atom count, `source_atom_count` records it.

Unpack the [example archive](../../../assets/examples/format-examples.zip) and run the code in `xtb/`.

```python
from molop import AutoFileParser

h = AutoFileParser("calc/hessian")[0]
print(h.source_atom_count, h.hessian.shape)
print(h.hessian.m_as("hartree / bohr**2")[0, 0])

frame = AutoFileParser("calc/xtb.out", sidecars=True, capture_source_evidence=True)[-1]
print(sorted(source.kind for source in frame.sidecar_sources))
```

??? example "Example output"

    The water Hessian has nine rows. The last line depends on the files present in
    your directory. Each entry in `frame.sidecar_sources` also exposes `path` and `sha256`.

    ```text
    3 (9, 9)
    0.4862668064
    ['charges', 'g98', 'hessian', 'molden', 'vibspectrum', 'wbo', 'xyz']
    ```

## Selecting companions

By default the reader opens only the supplied file. `sidecars=True` looks for
task-specific files in the log directory. With `--namespace job`, the reader looks
for names such as `job.hessian`. Otherwise it tries files named after the log
stem first, for example `water.hessian` for `water.out`, followed by `hessian`.
List the paths explicitly for a directory shared by several calculations.
Relative paths start at the log directory. Absolute paths are also accepted.

```python
from molop import AutoFileParser

frame = AutoFileParser("calc/xtb.out", sidecars=["vibspectrum", "g98.out", "hessian"])[-1]
print(frame.vibrations.frequencies, frame.hessian.shape)
```

??? example "Example output"

    A water calculation with three vibrational modes gives this output.

    ```text
    [1602.7636 3617.0268 3673.3932] reciprocal_centimeter (9, 9)
    ```

On the command line, use `--sidecars` for discovery or repeat
`--sidecar PATH` to choose individual files.

```bash
molop parse calc/xtb.out --sidecars --report
molop parse calc/xtb.out --sidecar hessian --sidecar g98.out --report
```

??? example "Example output"

    The first three report lines count the merged result as one input file and show
    its absolute path. The following lines list stages and companions, including
    which fields were added or checked.

    ```text
    total=1  succeeded=1  failed=0
    status  format  path                       message
    ok      xtbout  /work/calc/xtb.out
    ```

Association requires one selected run on disk. Use `only_last_frame=True` to select
the last run of a concatenated log. The reader compares available atom counts,
element order, coordinates, total energy, orbitals and frequencies. Conflicts
raise an error. A bare `hessian` has no elements, coordinates or job identifier.
Matching dimensions alone cannot establish its origin. `capture_source_evidence=True`
records SHA-256 for each companion used.

## Choosing a file

| File | Available results |
| --- | --- |
| `xtbopt.log`, `xtbopt.xyz`, `xtbhess.xyz`, `coord` | Optimization steps, final structure or coordinates. Read `xtbopt.log` separately for the trajectory. |
| `gradient`, [`*.engrad`](engrad.md), `energy` | Coordinates, forces from negated gradients or total energy, according to the source. |
| `hessian`, `.hess` with a `$hessian` group | Cartesian `(3N, 3N)` matrix in source atom order. |
| `vibspectrum`, `vibspec` | Frequencies, IR intensities and, where units are defined, Raman activities and scattering cross sections. |
| `g98.out` | The [Gaussian log](g16log.md) reader supplies frequencies and normal modes. |
| `charges`, `wbo`, `xtbout.json` | Charges, sparse bond orders, dipole, atomic multipoles, orbital energies and occupations, vibrational arrays. |
| `ceh.charges` | CEH charges, stored separately under `ceh_charges`. |
| `xtblmoinfo`, `lmocent.coord` | Localized centers for xTB-IFF. The former includes center types, frontier levels and atomic populations. |
| `gfnff_charges`, `gfnff_lists.json` | GFN-FF EEQ charges. JSON can also supply total energy and gradient norm. |
| `molden.input`, `*.molden`, `*.wfn` | Automatic discovery prefers one [Molden](molden.md) file, then looks for a [WFN](wfn.md) file matching the log stem or namespace. Both formats supply basis and orbital coefficients. |
| `*.cube`, `*.cub` | Attach one [Cube grid](cube.md) matching the log stem or namespace. Use `cube` to read the grid on its own. |

For occupied-only exports, `frame.wavefunction.coefficients` contains the
occupied orbitals. Virtual orbital energies from the log remain available
in `frame.molecular_orbitals`. The reader compares the energies and occupations
present in both files.

Keep original filenames for unlabeled numeric tables and orbital center files. Ordinary `.xyz` files keep the XYZ reader. Binary restarts
are unsupported.

With `--lmo`, `frame.localized_orbitals` holds the types, diagonal Fock matrix
elements, centers and atomic contributions (zero-based) from stdout.
`frame.lmo_info` holds the centers from the companion file.
[xTB shifts the displayed lone-pair positions](https://github.com/grimme-lab/xtb/blob/v6.7.1/src/local.f90#L572-L612),
so these coordinates may differ.

Use `AutoFileParser("lmocent.coord")` to read the center markers. The filename
identifies the trailing `He` rows as orbital centers. The same bytes also form a
valid `$coord` geometry. Without a filename, `AutoTextParser` and
`AutoBytesParser` keep all `He` rows as helium atoms. If the real atom list
ends in helium, use `xtblmoinfo` or supply it alongside `lmocent.coord`
when reading the log. Its atom count identifies where the centers begin.

When `xtbout.json` contains atomic multipoles, `frame.atomic_dipole_moments`
holds `x, y, z` components in e·bohr. The six components of
`frame.atomic_quadrupole_moments` follow the
[xTB order](https://github.com/grimme-lab/xtb/blob/v6.7.1/src/aespot.f90#L90-L91)
`xx, xy, yy, xz, yz, zz` in e·bohr².

For standalone PTB, `source_orbital_count` can exceed the number of levels in
`xtbout.json`. The [PTB writer](https://github.com/grimme-lab/xtb/blob/v6.7.1/src/main/json.F90#L258-L276)
stops at HOMO + 8. Merging retains any additional levels in stdout and leaves
unprinted energies unknown. The reader ignores the PTB placeholder of zero
for total energy. `frame.shell_charges` contains the per-atom shell charges
from JSON. For shell populations printed in stdout, use
`frame.charge_spin_populations.populations["mulliken_charges"].metadata["shell_populations"]`.

## Parsing basis

<!-- parsing-basis:start -->

See the [common data model](../data_model.md) for fields and units. File conventions follow the [xTB command manual](https://github.com/grimme-lab/xtb/blob/v6.7.1/man/xtb.1.adoc) and [Hessian documentation](https://xtb-docs.readthedocs.io/en/latest/hessian.html).

| Data | Source records | Interpretation |
| --- | --- | --- |
| <!-- feature-area:Coordinates and derivatives --><!-- parsing-basis:Coordinates and derivatives -->Coordinates and derivatives | `$coord`, `$grad`, `$energy`, `$hessian`, `engrad`, XYZ comments | Read source coordinate units. Use Hartree/bohr for forces and Hartree/bohr² for the Hessian. Reject incomplete or asymmetric Hessians. |
| <!-- feature-area:Vibrational data --><!-- parsing-basis:Vibrational data -->Vibrations | `$vibrational spectrum`, `vibspec`, `g98.out` | Projection typically removes five external modes for linear molecules and six for nonlinear molecules. Preserve imaginary modes and matching intensities and vectors. |
| <!-- feature-area:Electronic data --><!-- parsing-basis:Electronic data -->Electronic data | `charges`, `wbo`, `xtbout.json` | Align charges in atom order. Expand sparse bond orders symmetrically, preserving unknown pairs. Convert JSON orbital energies from eV to Hartree. |
| <!-- feature-area:Source matching --><!-- parsing-basis:Source matching -->Source matching | `program call`, `--namespace`, explicit paths | Prefer coordinates from stdout. Compatible spectra can supply higher precision. See `sidecar_sources` for file identities. |

<!-- parsing-basis:end -->
