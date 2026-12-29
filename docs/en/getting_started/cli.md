# CLI first steps

Check the parse status of eight files, reproduce the optimization table from
[Python API first steps](python-api.md), then export the trajectory of a transition-state candidate to XYZ.

Extract the [quickstart archive](../../assets/examples/quickstart.zip) or reuse your
[5-minute start](quickstart.md) directory. Open a terminal in the directory containing `jobs/`.
These examples use the Bash line continuation character `\`. You can also join each command into a single line.
To run all commands on this page, use `bash cli.sh`.

## Check the parsed files

Start with `molop parse PATTERN`. Quote `"jobs/*"` so MolOP expands the glob. It also matches
the extensionless `OUTCAR`. `-q` hides progress bars and `--max-jobs 1` limits the entire command to one process.

```bash
molop -q --max-jobs 1 parse "jobs/*" --report
```

??? example "First line of the report"

    ```text
    total=8	succeeded=8	failed=0
    ```

Each subsequent row gives a status, format and path. The five `.out` files are detected as
`cp2kout`, `psi4out`, `pyscfout`, `orcaout` and `xtbout`. The command ends after `--report`.
Run `molop --help` and `molop parse --help` to inspect the options.

## Summarize the last frame of each file

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  to-summary-df --full --out cli-final.csv
```

??? example "Created file"

    ```text
    cli-final.csv
    ```

`cli-final.csv` has eight data rows. `--full` includes additional columns for energies and vibrations.
Add `--frame all` after `to-summary-df` for all 32 frames.

## Chain filters

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  filter-state --state normal \
  filter-state --state opt \
  to-summary-df --frame all --full --out cli-optimized.csv
```

??? example "Created file"

    ```text
    cli-optimized.csv
    ```

Operations run from left to right. The first filter keeps seven normally terminated files.
The second keeps three files with converged optimizations. `--frame all` exports two frames from
`OUTCAR`, six from `psi4_water.out` and one from `xtb_opt.out`. Compare the nine rows with
`python-optimized.csv` from the Python example.

## Check and export the candidate trajectory

Select files containing transition-state candidates with `ts`. Use `--check` to inspect the
requirements and information loss before exporting all frames.

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  filter-state --state ts \
  format-transform --format xyz --frame all --check
```

??? example "First line of the report"

    ```text
    total=1	succeeded=1	failed=0
    ```

The report counts files. The `ready` row indicates that preflight passed and lists data that XYZ
omits, including energies and vibrations. Replace `--check` with `--output-dir` to write the file.

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  filter-state --state ts \
  format-transform --format xyz --frame all --output-dir cli-trajectories
```

??? example "Created file"

    ```text
    cli-trajectories/cu_ts.xyz
    ```

The CLI creates the directory. `cu_ts.xyz` contains all 13 frames from the log.
Replace `--output-dir cli-trajectories` with `--no-write` to preview the rendered text in the terminal.

## Next steps

- [CLI task recipes](../guides/cli-recipes.md)
- [Filter and select](../guides/filtering.md)
- [CLI reference](../reference/cli.md)
