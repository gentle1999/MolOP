# Format conversion and information loss

Use the [conversion matrix](../conversion_matrix.md) to look up a writer's required
and optional data and the arguments that can supply them. Writers inspect the selected
frames and the options for this call. A file extension alone cannot predict the result.

## Return values

| Call on | `check_export(...)` | `format_transform(...)` |
| --- | --- | --- |
| Frame or [PeriodicStructure](../periodic.md) | `ExportOutcome` | One string or `FileBundle` |
| File | `ExportOutcome` for the selected frames | One value, or a list with `embed_in_one_file=False` |
| Batch | `ExportReport` with an outcome per file | Mapping from source path to each file's result |

`format_transform("xyz")` preflights and then renders. If you need to inspect the
plan first, pass the original check result to the same object's `format_transform`.
The call returns the rendered content even when it also writes to disk.
Set `return_report=True` for an outcome or report instead. Use `outcome.value` or
`report.outputs` to retrieve successful results.

## Check, preview and write

Download the [water calculation](../../../assets/examples/water_mp2.out).
The example prepares an output directory, renders the geometry once and reuses it
when saving. The directory may be missing at preflight time.

```python
from pathlib import Path
from molop import AutoParser

batch = AutoParser("water_mp2.out", n_jobs=1)
check = batch.check_export("xyz", output_dir="structures", n_jobs=1)
if not check.ok:
    raise ValueError(check.failures[0].failure.message)

preview = batch.format_transform(check)
print(check.outcomes[0].status, preview[batch.file_paths[0]].splitlines()[0])
report = batch.format_transform(check, write_to_disk=True, return_report=True)
print(report.outcomes[0].status, Path("structures/water_mp2.xyz").is_file())
```

??? example "Output"

    ```text
    ready 3
    written True
    ```

A `ready` outcome confirms that preflight succeeded. Graph reconstruction, wavefunction
sampling and rendering can still fail. Check `failure`, `missing`, `warnings` and
`writer_modes` on each outcome. If one file fails, other files can still be written.
A conflict between destinations can block the whole batch. Inspect `report.failures`
to identify unsuccessful files.

The plan borrows data from the source. Reusing it checks relevant fields and refreshes
affected frames, including changes that alter diagnostics. Use `strict=True` on
`check_export` to detect changes through untracked array views by reading the relevant
arrays in chunks. The original diagnostic object describes the initial check. Request
a new report at execution to see the current result. See [plan reuse](../../guides/conversion.md#refresh).

## Selection and destinations

- `frame=-1` selects the last retained frame. A file or batch also accepts `"all"`,
  a zero-based index or an ordered sequence of indices. `embed_in_one_file=True`
  combines selected frames when the writer supports it. Use `False` for separate outputs.
- `format_transform` defaults to `write_to_disk=False`. For a plan intended for disk,
  provide `file_path` on a frame or file, `output_dir` on a batch, or request
  `write_to_disk=True` during preflight. An explicit `False` at preflight skips destination
  planning. Only execution with `write_to_disk=True` creates output.
- Direct batch writes by format name to a regular file format require an existing
  `output_dir`. The CLI creates `--output-dir`. Without an explicit destination,
  disk-backed inputs normally write beside the source. Generated names replace
  the final suffix, for example `name.hash.log` becomes `name.hash.xyz`.
- [VASP input](../formats/vaspinp.md) returns a `FileBundle` keyed by member name.
  `file_path` names the calculation directory. Select `embed_in_one_file=False` for
  multiple structures. A new plan is required to change paths, frame selection or writer options.

## What survives conversion

XYZ carries elements and positions. Use SDF, SMILES or CML for molecular bonds.
If a graph has to be inferred, review its bond orders. POSCAR, XDATCAR and CP2K
input omit cross-cell bonds. To retain the periodic graph, save the
[periodic structure](../periodic.md) separately. For scientific fields and source
locations see [serialization](serialization.md). The [API contract](../../developer/contracts/api.md)
lists defaults and error handling.
