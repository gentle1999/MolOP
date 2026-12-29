# CLI task recipes

Extract the [quickstart archive](../../assets/examples/quickstart.zip) and work in the directory containing `jobs/`.
Each command reads the same eight files independently. Keep the pattern quoted so MolOP expands it.

## Summarize final frames

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  to-summary-df --full --out final.csv
```

??? example "Created file"

    ```text
    final.csv
    ```

The eight rows in `final.csv` include `Status.IsNormal` for termination status and `Energy.total_energy.hartree` for total energy.
The message `Summary written to final.csv` goes to standard error.

## Summarize all frames

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  to-summary-df --frame all --full --out trajectory.csv
```

??? example "Created file"

    ```text
    trajectory.csv
    ```

The 32 rows in `trajectory.csv` use `DiskStorage.FilePath` and `General.FrameID` together to identify a frame.
Different files can have the same frame index.

## Keep normally terminated, converged optimizations

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  filter-state --state normal \
  filter-state --state opt \
  to-summary-df --full --out optimized.csv
```

??? example "Created file"

    ```text
    optimized.csv
    ```

The default frame selection gives one row each for `OUTCAR`, `psi4_water.out` and `xtb_opt.out`.
With `--frame all` in [CLI first steps](../getting_started/cli.md), the same three files give nine rows.

## Export molecular graphs by detected format

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  filter-by-codec --codec-id g16log \
  format-transform --format sdf --output-dir complexes
```

??? example "Created files"

    ```text
    complexes/cu_ts.sdf
    complexes/mn_complex_sp.sdf
    ```

`filter-by-codec` selects the two Gaussian logs by detected format.
For derivatives of the manganese complex, see [substituent replacement](substituent-replacement.md).

## Check export requirements {#check}

Use `--check` to check the three optimization results without reconstructing graphs, sampling a grid, rendering or creating files.

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  filter-state --state opt \
  format-transform --format xyz --check
```

??? example "First line of the report"

    ```text
    total=3	succeeded=3	failed=0
    ```

`ready` means preflight passed. The row for `OUTCAR` warns that XYZ omits the cell, periodic boundary conditions and stress, among other fields.
Use `format-transform --report` to inspect conversion results. Run `molop parse "jobs/*" --report` separately for parse results.

## Export final XYZ geometries

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  filter-state --state opt \
  format-transform --format xyz --output-dir optimized-xyz
```

??? example "Created files"

    ```text
    optimized-xyz/OUTCAR.xyz
    optimized-xyz/psi4_water.xyz
    optimized-xyz/xtb_opt.xyz
    ```

The CLI creates the output directory. To keep the cell, check the POSCAR requirements in [Convert and export](conversion.md).

## Preview the doublet geometry

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  filter-value --target multiplicity --value 2 \
  format-transform --format xyz --no-write
```

Only `xtb_opt.out` ends in a doublet. The first line gives the source path and atom count of 13.
The excerpt shows the comment and the first two atoms. `--no-write` leaves no output file.

??? example "XYZ excerpt"

    ```text
    comment charge 0 multiplicity 2
    N              -2.4128654577     -1.0663076068      0.0155194453
    H              -2.4686407966     -1.5488358054      0.9224706326
    ```

## Pass candidate paths to another program

```bash
molop -q --max-jobs 1 parse "jobs/*" --output-format json \
  filter-state --state ts > candidates.json
```

??? example "Created file"

    ```text
    candidates.json
    ```

`candidates.json` is an array of absolute paths with one entry for `jobs/cu_ts.log`. A downstream program can read this array directly.
Add [`--mode frame`](filtering.md#ts-frames) to get the path and frame ID of each candidate.
To get calculated properties for every frame, use `to-summary-df --frame all --format json --out frames.json` instead.

## Rules

- Operations run in written order.
- `filter-state` (default file mode), `filter-value`, `filter-by-codec`, and `sample` can be chained further.
- `filter-state --mode frame`, `to-summary-df`, `format-transform`, `copy-to`, `move-to`, `groupby`, and `draw-grid-image` are
  terminal operations; no business operation may follow them.
- Use `molop parse --help` for the operation list and a specific operation's `--help` for options.

See the [CLI command reference](../reference/cli.md) for exact constraints.
