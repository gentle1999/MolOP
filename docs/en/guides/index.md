# Workflows

Use the [mixed-format archive](../../assets/examples/quickstart.zip) from the
[5-minute start](../getting_started/quickstart.md). Run the examples in the directory containing
`jobs/`. Each guide works independently, so you can start with the task you need.

- `jobs/` contains eight outputs from seven programs, with 32 frames in total. Use `AutoParser("jobs/*")` to read the batch.
- `extras/` contains a CP2K log and position trajectory, a wavefunction checkpoint and a polyacetylene cell.
- `python_api.py`, `concepts.py`, `cli.sh` and `substitution.py` reproduce the corresponding pages.

## Everyday operations

| Task | Page | Use it for |
| --- | --- | --- |
| Parse files | [Parse files](parsing.md) | Single files, globs, mixed inputs, and parse options |
| Read results | [Read calculation results](results.md) | Energies, thermochemistry, vibrations, orbitals, populations, and NMR |
| Build summaries | [Batch summaries](batch.md) | DataFrames, CSV/JSON output, and parallel processing |
| Filter and select | [Filter and select](filtering.md) | Normal, optimized, transition-state, and custom conditions |
| Check export requirements | [Conversion matrix](../reference/conversion_matrix.md) | Required and optional frame fields and options supplied at export time |
| Convert and export | [Convert and export](conversion.md) | Check inputs, preview output and reuse a conversion plan |
| Recover structures | [Structure recovery](structure-recovery.md) | Molecular graphs, bond orders and [bonds across cells](structure-recovery.md#periodic) |
| Replace substituents | [Substituent replacement](substituent-replacement.md) | Locate an attachment bond, replace one or all sites and export derivatives |
| CLI recipes | [CLI task recipes](cli-recipes.md) | Reproducible shell command chains |
| Diagnose issues | [Troubleshooting](troubleshooting.md) | Paths, formats, fields, conversion, and native libraries |

## Complete task tutorials

When a task combines several operations, open the [complete task tutorials](../tutorials/index.md).
Each tutorial starts from input files and finishes with a selection, summary, or export workflow that
can be adapted to a real project.

## Choose a starting page

- Reading one file: start with [Parse files](parsing.md).
- Already have a batch: read [calculation results](results.md), [batch summaries](batch.md), or [filter and select](filtering.md).
- Writing a new file: use [Convert and export](conversion.md), then check the target [format reference](../reference/index.md).
- Tuning logging, parallelism, or topology recovery: see the [configuration reference](../reference/config.md).
