# Troubleshooting

Extract the [quickstart archive](../../assets/examples/quickstart.zip) and work from the directory containing `jobs/`.
Start with `n_jobs=1` to keep diagnostics in order while investigating a failure.

## `AutoParser` returns an empty batch or misses files

Check the pattern first. `jobs/*.*` misses VASP’s `OUTCAR` because its name has no dot.
Include a missing path as well to see how these cases differ in the report.

```python
from pathlib import Path

from molop import AutoParser

partial = AutoParser("jobs/*.*", n_jobs=1)
report = AutoParser(["jobs/*", "missing.out"], n_jobs=1, return_report=True)
batch = report.batch
print(len(partial), len(batch), (batch - partial).file_names)
for item in report.failures:
    print(Path(item.file_path).name, item.status)
```

??? example "Output, excluding log messages"

    ```text
    7 8 ['OUTCAR']
    missing.out missing
    ```

Paths that never matched a glob have no outcome. An explicitly requested path that does not exist has status `missing`.
For an existing file, [inspect the parse report](parsing.md#outcomes) and check for empty or truncated content and scheduler logs.

## Extension and content disagree

The five `.out` files come from different programs. Inspect the detected formats, then use `parser_detection` to check one known input.

```python
outputs = batch.filter_value("format", ".out", n_jobs=1)
print([job.detected_format_id for job in outputs])
xtb = AutoParser("jobs/xtb_opt.out", parser_detection="xtbout", n_jobs=1)
print(xtb.file_names)
```

??? example "Output"

    ```text
    ['cp2kout', 'psi4out', 'pyscfout', 'orcaout', 'xtbout']
    ['xtb_opt.out']
    ```

The [format overview](../reference/format_support.md) lists the registered IDs and extensions.
Choosing a reader narrows the search but cannot recover missing source data.

## A result field is `None`

Both Gaussian logs have coordinates in the final frame. Only the copper complex has vibrational data there.

```python
for job in batch.filter_by_codec_id("g16log", n_jobs=1):
    print(job.filename, job[-1].vibrations is None)
```

??? example "Whether vibrational data are missing"

    ```text
    cu_ts.log False
    mn_complex_sp.log True
    ```

`None` means that the selected frame lacks a structured value. Check the task, printed sections and frame index.
`only_extract_structure=True` skips many calculated properties. Missing termination or convergence records can leave `is_normal` at `None`.
A successful single point with no optimization record still has `is_optimized=False`.

## Writing to an output directory fails

Create the destination before writing a batch directly by format name. Keep inputs and outputs in separate directories to avoid naming conflicts.

```python
directory = Path("diagnostics")
directory.mkdir(parents=True, exist_ok=True)
outputs = batch.format_transform(
    "xyz", output_dir=directory, write_to_disk=True, n_jobs=1
)
print(len(outputs), (directory / "OUTCAR.xyz").is_file())
```

??? example "File count and whether the VASP geometry was written"

    ```text
    8 True
    ```

The CLI creates `--output-dir` as needed. In Python you can also pass a new directory to `batch.check_export`
and [reuse the plan when writing](conversion.md#reuse). Use `write_to_disk=False` for an in-memory preview.

## SDF, SMILES, or CML conversion fails

Preflight skips graph reconstruction. Inspect the conversion report, then access `frame.rdmol` to check
reconstruction on the original frame. The manganese complex illustrates a successful conversion.

```python
frame = batch["jobs/mn_complex_sp.log"][-1]
result = frame.format_transform("sdf", return_report=True)
print(result.status)
if result.failure:
    print(result.failure.message)
print(frame.rdmol is not None)
print(frame.topology_reconstruction_status)
```

??? example "Output"

    ```text
    rendered
    True
    succeeded
    ```

For `failed` or `suspicious_fallback`, [inspect the diagnostics](structure-recovery.md) and check charge, multiplicity and geometry.
For a polymer extending into adjacent cells, see [bonds across cell boundaries](structure-recovery.md#periodic).

## Native crash when importing RDKit and Open Babel

Importing Open Babel before RDKit can cause a native segmentation fault. Import
MolOP before using the native packages, or load RDKit first in a process that
imports both directly:

```python
import molop
from rdkit import Chem
from openbabel import pybel
```

MolOP initializes RDKit before loading Open Babel-dependent modules. Restart the
Python process after changing the import order; native library state cannot be
repaired after the first conflicting import.

## Report a reproducible issue

Include the MolOP and Python versions, the smallest input that reproduces the
problem, the exact command or Python code, `parser_detection`, `n_jobs`, the
complete error text, and the source lines corresponding to the expected field.
Use [GitHub Issues](https://github.com/gentle1999/MolOP/issues).
