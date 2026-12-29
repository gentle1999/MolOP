# CLI command reference

Start a command with `molop parse`. Put global options before `parse`.

```text
molop [global options] parse PATTERN [parse options] operation [operation options] ...
```

Start with [CLI first steps](../getting_started/cli.md) or
[CLI task recipes](../guides/cli-recipes.md). Use this page for options and chaining rules.

Extract the [quickstart archive](../../assets/examples/quickstart.zip) and work in the directory containing `jobs/`.
All examples use this set of eight calculations, including the extensionless VASP file `jobs/OUTCAR`.

## Global options

| Option | Purpose |
| --- | --- |
| `-v, --verbose` | Show more detailed logs |
| `-q, --quiet` | Suppress progress and non-result output for scripts |
| `--max-jobs N` | Set a process-wide worker ceiling for parsing and operations |
| `--version` | Show the version |
| `-h, --help` | Show help |

## `parse` options

| Option | Default | Purpose |
| --- | --- | --- |
| `PATTERN` | required | One path or glob |
| `--input PATH_OR_GLOB` | none | Add another path or glob; repeat the option for more inputs |
| `--parser-detection` | `auto` | Automatic detection or an ID such as `g16log`, `orcaout`, `xtbout` |
| `-j, --n-jobs` | `-1` | Parser process count |
| `--output-format` | `text` | Final terminal output as `text` or `json` |
| `--total-charge` | source value | Override molecular charge for every input |
| `--total-multiplicity` | source value | Override spin multiplicity for every input |
| `--only-extract-structure` | off | Skip energies, frequencies, and other non-structural results |
| `--only-last-frame` | off | Retain only the final frame from each file |
| `--capture-source-evidence` | off | Capture supported source spans, hashes, and parser provenance |
| `--sidecars` | off | Find [companion files](../guides/parsing.md) beside CP2K, Gaussian, ORCA, Psi4, PySCF, Q-Chem, xTB and g-xTB logs |
| `--sidecar PATH` | none | Select one file per option, relative to each log directory or by absolute path. Excludes automatic discovery |
| `--source-encoding` | `utf-8` | Text decoding and source-offset encoding |
| `--source-decode-errors` | `strict` | `strict` fails on invalid bytes; `surrogateescape` preserves them and continues parsing |
| `--release-file-content / --keep-file-content` | release | Release or retain raw source text after parsing |
| `--force-unit-transform / --no-force-unit-transform` | configured value | Override unit conversion for this parse |
| `--graph-reconstruction-backend` | configured value | Use the `cpp` or `python` graph backend for this parse |
| `--reconstruction-failure-policy` | configured value | Use `raise` or retain a `return_suspicious` fallback graph |
| `--make-dative-bonds / --no-make-dative-bonds` | configured value | Override dative-bond reconstruction for this parse |
| `--make-stereochemistry / --no-make-stereochemistry` | configured value | Override stereochemistry assignment during topology reconstruction |
| `--report` | off | Report one outcome per distinct expanded path |

For `parse` and operations that accept `--n-jobs`, the default `-1` uses the CPU limit
available to the process, capped by `molopconfig.max_jobs` if set. Each command has its own
setting. Use `molop --max-jobs N parse …` to cap the chain, or set `--n-jobs 1` on a single
command to diagnose a problem. `sample` runs without a worker pool.

Parsing keeps the full process-aware limit. Operations that may enter MolGR, including custom graph
callbacks, automatically use the separate two-thirds CPU budget.

The charge and multiplicity options apply to every matched input, so split heterogeneous inputs into
separate commands. `--only-extract-structure` is a fast path and deliberately omits non-structural
scientific results. The unit and topology options are immutable per-command overrides; when omitted,
they inherit `molopconfig` without changing process-global configuration.

Combine three input patterns to read the five `.out` files, two `.log` files and `OUTCAR`, keeping only the final frame of each.

```bash
molop -q --max-jobs 1 parse "jobs/*.out" \
  --input "jobs/*.log" --input jobs/OUTCAR \
  --only-last-frame \
  to-summary-df --full --out cli-summary.csv
```

??? example "Created file"

    ```text
    cli-summary.csv
    ```

## Parse outcome report

Here `required.out` is intentionally missing. Use `--report` to audit successful, missing, unsupported, empty, and failed inputs. It is a terminal
parse mode and cannot be combined with operation commands.

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  --input required.out \
  --report --output-format json > parse-report.json
```

??? example "Created file"

    ```text
    parse-report.json
    ```

The `summary` reports `total=9`, `succeeded=8` and `failed=1`. Even with `required.out` missing,
`parse --report` exits with code 0. In scripts, check the JSON field `summary.failed`.

The report expands globs, deduplicates absolute paths, and sorts them. An unmatched glob contributes zero rows.
A missing literal path contributes one `missing` row. The `summary` counts and `input_index` refer to this normalized list. Each outcome includes the
input index, absolute path, status, detected format, parser warnings, and a serializable failure when
applicable. The default text output is a tab-separated diagnostic table.

Progress goes to standard error, so JSON on standard output can be piped to another program.
An operation chain uses the successfully parsed inputs. It exits with a nonzero status if no input
parses or a conversion, copy, or move fails. Use `--report` separately to identify partial parse failures.
File outputs are checked against the original inputs, including paths excluded by filters.

With `parse --sidecars --report`, JSON also includes `calculations` with the
`sources` and `stages` of each calculation. Parse counts still refer to individual files.

## Chainable operations

| Operation | Options | Result state |
| --- | --- | --- |
| `filter-state` | `--state STATE [--mode file] [--negate]` | New batch |
| `filter-value` | `--target charge|multiplicity|format --value VALUE [--compare OP]` | New batch |
| `filter-by-codec` | `--codec-id FORMAT_ID [--negate] [--on-missing drop|keep|error]` | New batch |
| `sample` | `[--n N] [--seed SEED]` | New batch |

Another filter or one terminal operation can follow. Brackets mark optional arguments.
`filter-state` defaults to whole files. Set `--state` to `ts`, `error`, `opt`, `normal`, `thermal` or `no-img`.
See the [file and frame selection rules](../guides/filtering.md) for each state.
`sample` defaults to 10 files. `--negate` inverts a filter. `--on-missing` defaults to `drop`.
`--compare` defaults to `==` and also accepts `!=`, `>`, `<`, `>=` and `<=`. Quote shell operators.
For `filter-value`, `charge` and `multiplicity` require a finite number. `format` compares text.

## Terminal operations

| Operation | Main options | Output |
| --- | --- | --- |
| `filter-state` | `--state STATE --mode frame [--negate]` | File path and frame ID for each match |
| `to-summary-df` | `--frame`, `--full`, `--out`, `--format` | CSV/JSON or terminal table |
| `format-transform` | `--format`, `--output-dir`, `--frame`, `--embed/--no-embed`, `--write/--no-write`, `--check`, `--report` | Rendered text, files or a report |
| `draw-grid-image` | `--out` | PNG/SVG image |
| `groupby` | `--key detected_format_id|file_format|state` | Grouped paths |
| `copy-to` | `--output-dir DIR` | Copied source files |
| `move-to` | `--output-dir DIR` | Moved source files |

A terminal operation must end the operation chain. `filter-state --mode frame` prints one tab-separated
path and frame ID per line. With `parse --output-format json` the result is an array of objects
with `file_path` and `frame_id`, or `[]` when no frames match.

`draw-grid-image` selects SVG for `.svg` paths and raster output for `.png` paths.
If supplied, `--use-svg` or `--no-use-svg` must agree with the extension.
Grid dimensions and molecule counts must be positive. An empty selection returns an error
and leaves an existing output file unchanged.

## Summary options

```bash
molop parse "jobs/*" to-summary-df --help
```

??? example "Help summary"

    ```text
    Usage: molop parse PATTERN to-summary-df [OPTIONS]
    --mode [file|frame]       Summary mode.  [default: frame]
    --frame TEXT              Frame selection: all, int, or csv ints.
    --brief / --full          Use compact or full summary fields.
    --out FILE                Output file.
    --format [csv|json]       Output file format.  [default: csv]
    ```

Common options:

- `--mode frame|file`: frame- or file-level summary.
- `--frame -1|all|0,2`: final, all, or selected frames.
- `--brief/--full`: base columns or extended scientific results.
- `--flatten-columns/--multi-index-columns`: flat or three-level columns.
- `--on-missing-frame skip|error`: missing frame behavior.
- `--out PATH --format csv|json`: output path and format.

Run:

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  to-summary-df --full --format json --out summary.json
```

Each of the eight records in `summary.json` describes the final frame of one file. Here are three fields from the VASP and xTB records, with energies rounded to ten decimal places.

??? example "JSON output"

    ```json
    [
      {
        "Calc Parameter.Software": "VASP",
        "Status.IsNormal": true,
        "Energy.total_energy.hartree": -0.7077919451
      },
      {
        "Calc Parameter.Software": "xTB",
        "Status.IsNormal": true,
        "Energy.total_energy.hartree": -25.3244566123
      }
    ]
    ```

    Created file: `summary.json`.

## Transform options

```bash
molop parse "jobs/*" format-transform --help
```

??? example "Help summary"

    ```text
    Usage: molop parse PATTERN format-transform [OPTIONS] [EXTRA_ARGS]...
    --format TEXT           Target writer format id.  [required]
    --output-dir DIRECTORY  Directory for generated files.
    --frame TEXT            Frame selection: all, int, or csv ints.
    --write / --no-write    Write generated files.
    ```

- `--format FORMAT_ID` is required.
- `--frame -1|all|0,2` selects frames.
- `--embed/--no-embed` controls multi-frame embedding.
- `--output-dir DIR` selects a directory and enables writing by default.
- `--write` writes beside the source when no output directory is given.
- `--no-write` disables writing and prints rendered output by default.
- `--check` validates the selected frames, options and planned paths. It skips graph reconstruction,
  sampling, rendering and file creation, even with `--write`. A `ready` result means preflight passed.
  Use `--report` to review errors discovered during execution.
- `format-transform --report` converts with the usual write options and prints just the conversion report.

`molop -q --max-jobs 1 parse "jobs/*.log" --output-format json format-transform --format xyz --check`
reports `ready`. Replace `--check` with `--report --output-dir geometry` to write
`geometry/cu_ts.xyz` and `geometry/mn_complex_sp.xyz`. If both flags are present, `--check` takes precedence.

Both conversion reports include failed input paths and known data losses. Any failed item sets
exit code 1. Put `--output-format json` before `format-transform` and the conversion flag
`--report` after it.

`--help` lists the shared flags. See the [conversion matrix](conversion_matrix.md) for each
writer's inputs and options. Replace underscores with hyphens in option names (`basis_set`
becomes `--basis-set`). Use `--key value` or `--key=value`.

```bash
molop -q --max-jobs 1 parse "jobs/*.log" \
  format-transform --format orcainp --output-dir next \
  --keywords "B3LYP def2-SVP Opt" --nprocs 8 --maxcore 2000
```

??? example "Created file"

    ```text
    next/cu_ts.inp
    next/mn_complex_sp.inp
    ```

For [Q-Chem](formats/qcheminp.md) and [Psi4](formats/psi4inp.md) inputs, pass JSON objects to `--rem`, `--sections` and `--options`.

```bash
molop -q --max-jobs 1 parse jobs/xtb_opt.out format-transform --format qcheminp --output-dir next \
  --method UHF --basis-set cc-pVDZ --task opt+freq --rem '{"mem_total":2000}'
molop -q --max-jobs 1 parse jobs/xtb_opt.out format-transform --format psi4inp --output-dir next \
  --method UHF --basis-set cc-pVDZ --task opt+freq --options '{"scf_type":"df"}'
```

??? example "Created files"

    ```text
    next/xtb_opt.in
    next/xtb_opt.dat
    ```

For [periodic structures](periodic.md), `--cell` accepts a JSON array of three row vectors in Å.
For [CP2K](formats/cp2kinp.md), `--pbc` accepts three booleans. Use a 20 Å nonperiodic box for the xTB-optimized molecule. Both `--basis-set` and `--potential`
accept a name or a JSON object keyed by element. For a geometry template, replace the electronic settings with `--structure-only`.
The second command takes the cell from `OUTCAR` and writes a two-frame trajectory.

```bash
molop -q --max-jobs 1 parse jobs/xtb_opt.out format-transform --format cp2kinp --output-dir cp2k \
  --cell '[[20,0,0],[0,20,0],[0,0,20]]' --pbc '[false,false,false]' \
  --method PBE --basis-set DZVP-MOLOPT-SR-GTH \
  --potential '{"H":"GTH-PBE-q1","C":"GTH-PBE-q4","N":"GTH-PBE-q5","O":"GTH-PBE-q6"}'
molop -q --max-jobs 1 parse jobs/OUTCAR format-transform --format xdatcar --frame all --output-dir next
```

??? example "Created files"

    ```text
    cp2k/xtb_opt.inp
    next/OUTCAR.xdatcar
    ```

For individual VASP controls, `--incar` accepts a JSON object and `--kpoints` accepts a mesh array
or a sampling object. Both also accept full file text. The first two commands write individual files.
The third creates a [`vaspinp` directory](formats/vaspinp.md). Add `--check` to review paths and
missing inputs first. Supply a local POTCAR before running this example in VASP.

```bash
molop -q --max-jobs 1 parse jobs/OUTCAR format-transform --format incar --incar '{"NSW":0,"LWAVE":false}' --output-dir next
molop -q --max-jobs 1 parse jobs/OUTCAR format-transform --format kpoints --kpoints '[2,2,1]' --output-dir next
molop -q --max-jobs 1 parse jobs/OUTCAR format-transform --format vaspinp --incar '{"NSW":0}' --kpoints '[2,2,1]' --output-dir next
```

??? example "Created files"

    ```text
    next/OUTCAR.incar
    next/OUTCAR.kpoints
    next/OUTCAR.vaspinp/POSCAR
    next/OUTCAR.vaspinp/INCAR
    next/OUTCAR.vaspinp/KPOINTS
    ```

## Inspect exact help

```bash
molop --help
molop parse --help
molop parse PATTERN filter-state --help
molop parse PATTERN to-summary-df --help
molop parse PATTERN format-transform --help
```

??? example "First line of `molop parse --help`"

    ```text
    Usage: molop parse [OPTIONS] PATTERN COMMAND1 [ARGS]... [COMMAND2 [ARGS]...]...
    ```

See the [Advanced CLI contract](../developer/contracts/cli.md) for internal plan validation, terminal
operation constraints, and dynamic completion behavior.
