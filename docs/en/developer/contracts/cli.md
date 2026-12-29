# CLI Chain Contract

A `molop parse` chain runs on a batch. You can filter the batch repeatedly, then finish with one
operation that produces a result. See [CLI first steps](../../getting_started/cli.md) for a walkthrough
and the [CLI command reference](../../reference/cli.md) for option details.

## Command shape

```text
molop parse PATTERN [parse options] OPERATION [operation options] ...
                                                     -> terminal operation
```

Use a path or glob for `PATTERN` and repeat `--input PATH_OR_GLOB` for additional input groups.
The CLI validates the order of operations before reading any files.

The examples below use the bundled [water_mp2.out](../../../assets/examples/water_mp2.out).

## Common chains

=== "Filter by codec"

    ```bash
    molop -q parse "water_mp2.out" \
      --parser-detection orcaout \
      --n-jobs 1 \
      --output-format json \
      filter-by-codec --codec-id orcaout
    ```

    ??? example "Output shape"

        ```json
        [
          "<absolute path to water_mp2.out>"
        ]
        ```

=== "Summary"

    ```bash
    molop -q parse "water_mp2.out" --n-jobs 1 \
      filter-state --state normal \
      to-summary-df --full --out summary.csv
    ```

    ??? example "Terminal output"

        ```text
        Summary written to summary.csv
        ```

=== "Conversion"

    ```bash
    molop -q parse "water_mp2.out" --n-jobs 1 \
      format-transform --format xyz --output-dir converted
    ```

    ??? example "Created file"

        ```text
        converted/water_mp2.xyz
        ```

## Operation classes

| Class | Operations | Returned state |
| --- | --- | --- |
| Chainable | `filter-state` (default `--mode file`), `filter-value`, `filter-by-codec`, `sample` | New batch |
| Terminal | `filter-state --mode frame` | Paths and frame IDs of matches |
| Terminal | `to-summary-df` | CSV, JSON, or table result |
| Terminal | `format-transform` | Rendered text, generated files or a conversion report |
| Terminal | `draw-grid-image` | SVG/PNG image |
| Terminal | `groupby`, `copy-to`, `move-to` | Grouped paths or file-operation result |

This chain fails before parsing because `to-summary-df` returns a summary and `filter-state` expects
a batch.

```bash
molop parse "water_mp2.out" \
  to-summary-df --out summary.csv \
  filter-state --state normal
```

??? example "Error shape"

    ```text
    Error: to-summary-df returns non-FileBatchModelDisk and must be the last operation.
    ```

Move the filter before `to-summary-df` to correct the chain.

## Preflight and reports

| Command | Work performed |
| --- | --- |
| `parse PATTERN --report` | Report the result for each input and stop. No operations can follow. |
| `format-transform --format xyz --check` | Check selected frames, options and applicable paths. Skip rendering, directory creation and file writes. |
| `format-transform --format xyz --report` | Run the conversion and report outcomes, warnings and paths in place of the file contents. |

Both conversion reports include inputs that failed to parse and exit with status 1 if any outcome
failed. With both flags, `--check` takes precedence. A CLI check discards the plan after reporting.
To reuse a plan in the same process, use the [Python API](api.md).

By default, `format-transform` prints the rendered result. `--output-dir` enables writing and the
CLI can create the directory. Use `--no-write` to disable writing, or `--write` without an output
directory to write beside each source file.

## Writer-specific options

Append options declared by the selected writer after the common `format-transform` options.

```bash
molop parse "water_mp2.out" --n-jobs 1 \
  format-transform --format gjf --output-dir gaussian_inputs \
  --route-section "#p B3LYP/6-31G(d) opt" \
  --link0-commands "%nprocshared=8"
```

??? example "Created file"

    ```text
    gaussian_inputs/water_mp2.gjf
    ```

Use `--help` to inspect common options. Click captures writer options as `EXTRA_ARGS`.

```bash
molop parse PATTERN format-transform --help
```

??? example "Help excerpt"

    ```text
    Usage: molop parse PATTERN format-transform [OPTIONS] [EXTRA_ARGS]...
    --format TEXT           Target writer format id.  [required]
    --output-dir DIRECTORY  Directory for generated files.
    --frame TEXT            Frame selection: all, int, or csv ints.  [default:
                            -1]
    ```

To inspect the writer options available for a specific target, query the installed registry.
Shell completion uses these options after you select a format.

```python
from molop.io.codec_registry import get_writer_option_specs

options = {spec.option for spec in get_writer_option_specs("gjf")}
print("--route-section" in options, "--link0-commands" in options)
```

??? example "Result"

    ```text
    True True
    ```

## Shell completion

Inspect the completion script without changing shell configuration.

```bash
molop completion show --shell bash
```

Install completion with `molop completion install --shell bash`, then reload the shell. Installation
modifies the current user's shell configuration. In automation, use `completion show` and manage
the script explicitly.

## Related pages

- [CLI first steps](../../getting_started/cli.md)
- [CLI command reference](../../reference/cli.md)
- [API Contracts](api.md)
