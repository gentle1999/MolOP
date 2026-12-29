# VASP INCAR

<!-- format-support:incar -->

`INCAR` sets the calculation parameters. It contains no atomic coordinates or
lattice vectors, so the `incar` writer can create it without a structure frame.
MolOP supports writing `INCAR` and `.incar` files. There is no standalone reader.
To prepare the structure, sampling and controls together, see
[Create a VASP input directory](vaspinp.md).

## Write calculation settings

Pass a mapping to `incar=`. The values below illustrate the syntax. Choose
the convergence settings for your own calculation.

```python
from molop.io.logic.vasp.input.frame_models.INCARFileFrame import INCARFileFrameMemory

settings = {"system": "Si example", "EDIFF": 1e-6, "LWAVE": False}
frame = INCARFileFrameMemory(incar=settings)
text = frame.format_transform("incar")
print(text, end="")
```

??? example "Output"

    ```text
    SYSTEM = Si example
    EDIFF = 1e-06
    LWAVE = .FALSE.
    ```

The writer preserves mapping order, capitalizes tag names and writes Python
booleans as `.TRUE.` or `.FALSE.`. Values may also be finite numbers, single-line
strings or nonempty flat sequences. For example, `"MAGMOM": [2, -2]` produces
`MAGMOM = 2 -2`. Check the order against [POSCAR](poscar.md).

To keep comments, line continuations or several assignments on one line, pass
the complete text, for example `incar="LWAVE = F  ! skip WAVECAR\n"`. MolOP checks
the assignments and preserves the supplied text. It rejects duplicate tags
regardless of case, empty values and nonpositive `KSPACING`. It does not infer
`ENCUT`, `ISPIN` or `NELECT` from the frame or verify that all settings are
appropriate for the calculation.

## Write from a frame or file

Use `frame.format_transform("incar", incar=settings, file_path="INCAR", write_to_disk=True)`
to save one file. An explicit `incar=` replaces the entire `frame.incar` value.
If neither is available, the writer asks for settings. Selecting several frames
requires `embed_in_one_file=False` so that each gets its own control file.
Use `frame.check_export("incar", incar=settings).warnings` to see which frame
fields, such as coordinates and cell vectors, the file will omit.

If you use [KSPACING](https://vasp.at/wiki/KSPACING) to generate a mesh, check
the working directory. An existing [KPOINTS](kpoints.md) file takes precedence.

## Data sources and writing conventions

<!-- parsing-basis:start -->

See the [VASP INCAR specification](https://vasp.at/wiki/INCAR) for assignment
syntax and the [shared data model](../data_model.md) for frame fields.

| Setting | Source | Writing convention |
| ------- | ------ | ------------------ |
| <!-- feature-area:VASP INCAR creation --><!-- parsing-basis:VASP INCAR creation -->Calculation controls | `incar=` or `frame.incar` | Write one assignment per mapping entry or preserve validated INCAR text. Geometry and sampling files are separate. |

<!-- parsing-basis:end -->
