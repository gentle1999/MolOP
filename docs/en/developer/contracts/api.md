# API Contracts

Use this page as a compact reference for the public batch, frame-selection,
conversion, summary, and CLI contracts. See the [parser contract](parser.md) and the
[model and export contract](model.md) for implementation details.

## At a glance

| Need | API | Result |
| --- | --- | --- |
| Parse one file | [`AutoFileParser(...)`](#autofileparser) | File-level model |
| Parse loaded text or bytes | [`AutoMemoryParser(...)`](#automemoryparser) | Memory file-level model |
| Parse files and globs | [`AutoParser(...)`](#autoparser) | `FileBatchModelDisk` |
| Stream one outcome per input | [`iter_parse_outcomes(...)`](#iter_parse_outcomes) | `FileParseOutcome` iterator |
| Select frames | [Frame selector](#frame-selector) | Normalized frame indices |
| Trace one calculation | [`file.calculation`](#calculation) | `Calculation` view over existing frames |
| Check an export | [`check_export(...)`](#check_export) | `ExportOutcome` or `ExportReport` |
| Convert formats | [`format_transform(...)`](#format_transform) | Text, file bundle, path mapping or report |
| Render trajectories | [`draw_animation(...)`](#draw_animation) | GIF or animated SVG |
| Export TS endpoints | [`save_pre_post_ts(...)`](#save_pre_post_ts) | Endpoint path mapping |
| Build a table | [`to_summary_df(...)`](#to_summary_df) | `pandas.DataFrame` |
| Run one function per file | [`parallel_execute(...)`](#parallel_execute) | Results or `None` |
| Compose from the shell | [CLI command reference](../../reference/cli.md) | A terminal operation result |

## `AutoFileParser`

The file and batch examples use [water_mp2.out](../../../assets/examples/water_mp2.out).
Save it in the working directory and keep `parsed_file` and `batch` for later sections.

```python
from molop import AutoFileParser

parsed_file = AutoFileParser("water_mp2.out")
```

`AutoFileParser` accepts one existing file path, probes reader candidates, and
returns the file-level model directly. It does not expand globs, construct a
batch parser, or schedule worker processes. This makes it suitable for callers
that own the surrounding process or task model. `parser_detection="auto"` is
the default; explicit format IDs are also accepted. Missing files, unsupported
formats, format mismatches, and parse failures raise exceptions.

## `AutoMemoryParser`

```python
from molop import AutoBytesParser, AutoTextParser

xyz = "3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n"
parsed_text = AutoTextParser(xyz, parser_detection="xyz")
raw_bytes = xyz.encode("utf-8")
parsed_bytes = AutoBytesParser(raw_bytes, parser_detection="xyz")
```

`AutoMemoryParser` accepts already-loaded text, bytes-like data, or a text/binary
stream and returns a memory-backed file model. A string is source text. A stream is read
from its current position. Companion files require a disk source. `AutoTextParser` and
`AutoBytesParser` make the input type explicit. Specify `parser_detection` when you know
the format. The default `"auto"` tries the registered memory readers and their content probes.
Byte inputs are decoded with `source_encoding`.
With `capture_source_evidence=True`, hashes and offsets refer to the original bytes.
Keep the bytes separately if you need to reproduce them later. The public parsers
clear `file_content` and `frame_content` by default. Pass `release_file_content=False`
to retain the decoded text.
Decoding is strict by default. For UTF-8 files with only localized invalid
bytes, `source_decode_errors="surrogateescape"` preserves those
bytes and their exact source offsets. Extracted text fields use U+FFFD for undecodable
bytes so they can be encoded as UTF-8. The Gaussian log reader first rejoins wrapped
archive records to recover characters that span two lines. To try the decoding
option with a Gaussian log, use [water_opt_freq.log](../../../assets/examples/water_opt_freq.log).

```python
from molop import AutoParser

batch = AutoParser(
    "water_opt_freq.log",
    parser_detection="g16log",
    source_decode_errors="surrogateescape",
)
```

## `AutoParser`

```python
from molop import AutoParser

batch = AutoParser("water_mp2.out", n_jobs=1)
```

The input is one path, `os.PathLike`, or a one-dimensional iterable of paths and
glob patterns. MolOP expands globs, converts matches to absolute paths,
deduplicates them, and sorts them by normalized path. Input grouping and input
order are not retained.

Unmatched globs add no files. An empty iterable returns an empty batch. A
missing literal path is passed to the batch parser and then warned about and
skipped. Nested iterables and non-path members raise `TypeError` with the input
index. Parse options apply to every expanded path.

By default only successfully parsed files enter the batch. Pass `return_report=True`
to get a `BatchParseResult` with the successful `batch` and one entry in `outcomes`
for each distinct expanded path. For supported formats, `sidecars=True` looks for
companion data beside the primary file. An explicit companion path is resolved
relative to that file's directory. See the [calculation view](#calculation).

To reuse settings, pass `parse_options=ParseOptions(...)` with `ParseOptions` from `molop`.
Its values take precedence over individual `total_charge`, `total_multiplicity`,
`only_extract_structure`, `only_last_frame`, `capture_source_evidence`, `source_encoding`
and `release_file_content` arguments. Per-call settings such as `source_decode_errors`
and `force_unit_transform` can override the corresponding options. For disk inputs,
`sidecars=True` or explicit paths replace the option's selection. `sidecars=False` keeps it.

## `iter_parse_outcomes` {#iter_parse_outcomes}

```python
from molop import iter_parse_outcomes

for outcome in iter_parse_outcomes(["water_mp2.out", "missing.out"], n_jobs=1):
    print(outcome.input_index, outcome.status)
```

??? example "Output"

    ```text
    0 ok
    1 missing
    ```

This API streams one `FileParseOutcome` for every expanded input path, including
repeats. The example uses one worker for predictable order. With parallel workers,
outcomes arrive as they complete. Use `input_index` to recover input order. Closing the iterator
early releases workers and result streams created by MolOP. With `fail_fast=True`, the first non-`ok` outcome raises
`BatchParseError` and cancels remaining work.

## `calculation`

`file.calculation.primary` references the original file. Each entry in `stages` has the
original `frame_count` and a tuple of retained `frames`. `input` exposes the settings
on the first retained frame of the first stage. `results` is the last frame of the final
stage. An unavailable frame or absent input settings yield `None`.
`batch.calculations` groups only linked companions. Batch indexing and transforms
still operate on individual files.

`sources_for(field, frame=None)` queries the final result by default. Pass an integer
to select a retained frame by position. Companions list fields they supplied in
`provided_fields`, fields combined with existing data in `merged_fields` and
consistency checks in `checked_fields`. A checked field can also supply a result.
Sources reflect parse-time decisions and do not track subsequent edits.

## Frame selector {#frame-selector}

The same selector is used by Python conversion and summary APIs:
`int | Sequence[int] | "all"`.

| Value | Meaning |
| --- | --- |
| `-1` | Last frame; negative integers count from the end. |
| `0`, `[0, 2]` | One frame or an explicit list of frames. |
| `"all"` | Every frame. |

Indices refer to **retained** frames. After `only_last_frame=True` the retained frame
has position `0`, even in a longer trajectory. To find its original position, parse with
`capture_source_evidence=True` and inspect `file_frame_index`. Selection preserves
order and repetitions. A boolean mask or `slice` is invalid. See [errors and boundaries](#errors-and-boundaries)
for selector errors.

## `check_export`

Frames and files return an `ExportOutcome`. Batches return an `ExportReport`.
The check has `value=None` or an empty batch `outputs` mapping. Pass the original report
to `format_transform(check)` on the same object to execute the plan.

| Stage | Call | Success status | Work performed |
| --- | --- | --- | --- |
| Preflight | `check_export("cube", **options)` | `ready` | Select a mode and validate fields, arguments, shapes, units and grid limits. Check requested paths. |
| Preview | `format_transform(check, return_report=True)` | `rendered` | Compute and render on first use. The report can include new warnings, such as a change in spin multiplicity on SMILES readback. |
| Write | `format_transform(check, write_to_disk=True, return_report=True)` | `written` | Generate the content if needed, check destinations again and publish the files. |

Any stage can return `failed`. A `ready` status means the inputs passed preflight. Graph
reconstruction, periodic contact searches and wavefunction sampling can still fail.
`missing` lists data gaps. `failure` gives the error code, reason and a hint when available.
See the [batch example](../../guides/conversion.md#reuse).

- Choose frames, grouping, writer options and paths during preflight. On execution,
  pass the original check and only the keywords `write_to_disk` and `return_report`.
  Batches also accept `n_jobs` to override the planned worker count. Preflight runs in the calling process.
- The writer declares which fields affect output, validation and diagnostics. A field
  replaced by an argument remains relevant only if it can still affect validation or a
  notice. On reuse, MolOP checks for newly available data, higher-priority representations
  and mode changes. A warning about an omitted field often depends only on its presence.
  See [reusing a plan after edits](../../guides/conversion.md#refresh).
- The optional keyword-only parameter `strict: bool = False` controls how MolOP checks
  those fields. By default it compares versions, identities, shapes, units and stored values. Edits
  through native coordinate, cell, orbital coefficient and grid arrays update their versions.
  MolOP also inspects the contents of small arrays without versions. Version checks skip
  full scans of large arrays.
- With `strict=True`, plan creation and reuse also fingerprint the selected arrays in chunks.
  The amount read scales with the size of these arrays. Temporary buffers stay bounded.
  Use this setting for writes through `np.asarray`, shared buffers or external software.
  For explicitly supplied RDKit and Open Babel graphs, strict mode also inspects atoms,
  bonds and coordinates.
- The plan keeps the absolute frame indices selected at preflight. Batches and multiframe
  files recheck only the selected frames that changed. Writers still check constraints across
  frames when combining them. Editing a shared argument such as `grid` or `incar` in place
  invalidates each record that uses it. A writer can select individual fields in shared
  options. For example, when a KPOINTS export specifies `title`, editing the overridden
  title inside the `kpoints` dictionary leaves the plan valid. Create a new plan to change
  the selection, destination or keyword arguments.
- For legacy plugins without field or diagnostic declarations, MolOP checks stored data
  conservatively. For changes to dynamic properties or external state, update the provider's
  `__molop_revision__` or `revision`, or call `check_export` again.
- A plan caches the result or failure. On detecting edits, MolOP drops stale entries and
  repeats preflight before execution. If required data are missing and preflight stops
  before collecting warnings, edits that affect only warnings keep that failure valid.
  Once you supply the missing data, the report includes any changes to warnings on
  other selected frames. The original `ok` and `status` stay unchanged.
  Read `format_transform(check, return_report=True)` for the current outcome. After
  supplying missing data on the frame, reuse the original check. To retry a calculation
  with unchanged data, create a new plan.
- Plans borrow selected data and retain explicit mutable arguments after execution for
  future checks. Edit inputs between calls. Avoid concurrent writes during preflight
  or rendering. Release the original check to free the plan and its cache.
  Copies, serialized checks and `to_dict()` retain only metadata.
- To write later, supply `file_path`, `output_dir` or `write_to_disk=True` during preflight.
  The default `write_to_disk=None` on `check_export` enables path checks when a destination
  is given. An explicit `False` disables them. Relative paths use the working directory
  of the check. The plan may name a future directory. Execution defaults to an in-memory
  preview even when the check specified paths. Pass `write_to_disk=True` to publish.
  MolOP rechecks targets, permissions and input conflicts before publication. If a target changes, including after a successful write,
  run another check before writing again.
- For a batch, pass the entire `ExportReport` and keep the input paths in the same order.
  `outcomes` preserves input order. Use `succeeded` and `failures` to filter results.
  Successful files can still be written if another conversion fails. A path conflict blocks
  the entire batch write. To require success for every input, render in memory and check
  the execution report's `ok` before writing. The CLI `--check` collects diagnostics only.

`outcome.writer_modes` lists the modes used by the selected frames, once each in order of
first use. `outcome.writer_requirements` holds the corresponding `WriterMode` declarations.
Both tuples can be empty if the check fails before mode selection or the plugin has no
declaration. `to_dict()` includes the mode names and omits the full declarations.

Call `molop.io.codec_registry.get_writer_requirements("cube")` to inspect all modes without
loading an input file. The default domain is `"file"`. Pass `domain="frame"` for a frame writer.
Each mode's `required`, `optional` and `allowed_args` describe the required data, optional data
and format arguments in the [conversion matrix](../../reference/conversion_matrix.md).

## `format_transform`

Frames, files and batches accept `format_transform("xyz")` directly. Each call by format
name runs the same writer preflight as `check_export` once on the current data, then
executes the eligible conversions. Passing `format_transform(check)` checks for changes
and reuses the unchanged parts of the plan. `return_report` controls the result and diagnostic format.

=== "Python"

    ```python
    rendered = batch.format_transform(
        "xyz",
        frame=-1,
        embed_in_one_file=True,
        write_to_disk=False,
        n_jobs=1,
    )
    print(type(rendered).__name__, len(rendered))
    ```

=== "CLI"

    ```bash
    molop -q parse "water_mp2.out" \
      format-transform --format xyz --frame -1 --no-write
    ```

??? example "Return shape"

    ```text
    dict 1
    ```

    For one input file, the Python call returns a `dict` containing the source path and rendered
    text. The CLI prints the source path and rendered text without creating an `.xyz` file.
    Replace the sample path with `results/*.out` when processing a glob.

| Parameter | Applies to | Default | Contract |
| --- | --- | --- | --- |
| `format` | frame, file, batch | required | Registered writer ID or the result of `check_export` on the same object. |
| `frame` | file, batch | `-1` | `int`, integer sequence, or `"all"`. |
| `embed_in_one_file` | file, batch | `True` | Combine selected frames when the writer supports it. |
| `write_to_disk` | frame, file, batch | `False` | Write output; disk-backed objects use a source-derived path when no path is supplied. |
| `file_path` / `output_dir` | frame/file / batch | `None` | Writing a memory-only object requires `file_path`. For a direct batch write by format name, create `output_dir` first unless the writer produces directories. A checked plan can create the directory when executed. |
| `n_jobs` | batch | `-1` | Workers for batch execution. A check saves the requested count in its plan. |
| `return_report` | frame, file, batch | `False` | Set to `True` for the same result types as `check_export`, with the rendered data for successful conversions. |
| `**kwargs` | frame, file, batch | - | Writer-specific options, such as Gaussian route or link-0 settings. |

Single-file formats return `str` per record. Directory formats such as
[`vaspinp`](../../reference/formats/vaspinp.md) return a `FileBundle` mapping names to
`str` or `bytes`. Split exports return a list. Batch results are keyed by absolute source path.
Without a report, frames and files raise conversion errors. Batch conversion logs
individual failures and returns an empty string or list for each failed file.
Batch-wide errors such as conflicting destinations can raise before processing any file.
With `return_report=True`, inspect per-file failures and get successful conversions from `outcome.value` or `report.outputs`.

See [transform behavior](../../reference/behavior/transforms.md) for writer domains, frame
composition, and format-specific details.

## `draw_animation`

```python
animation = parsed_file.draw_animation(
    image_format="gif",
    file_path="trajectory.gif",
    duration=120,
)
```

`draw_animation` renders every frame with a usable RDKit graph. Invalid frames are skipped, and
default legends retain frame IDs, TS status, and total energy when available. `image_format` accepts
`"gif"` or `"svg"`. Specify `duration` in positive integer milliseconds, once or per original frame.
SVG preserves milliseconds. GIF rounds down to a multiple of 10 ms with a minimum of 10 ms.
The maximum delay is 655350 ms per GIF frame, including consecutive identical images that
the encoder merges into one frame. When
frames are skipped, frame-aligned sequences such as `duration`, `legends`, and highlight lists are
filtered to the retained frames.

## `save_pre_post_ts`

Use [the transition-state log](../../../assets/examples/ts_endpoint_additional_sampling.log)
for this example. A single-point water calculation has no transition state to export.

```python
from molop import AutoParser

ts = AutoParser("ts_endpoint_additional_sampling.log", n_jobs=1)
file_exports = ts[0].save_pre_post_ts("ts-endpoints", format="sdf")
batch_exports = ts.save_pre_post_ts("ts-endpoints-batch", format="sdf", n_jobs=2)
print(list(file_exports))
```

??? example "Exported frame ID"

    ```text
    [12]
    ```

The file-level method returns `{frame_id: (pre_path, post_path)}` and the batch-level method adds
the source path as its outer key. Only calculation files with this operation are exported; other
files in a mixed batch are skipped with a warning. Unique source stems are retained, while duplicate
stems receive a stable source-path digest to prevent overwriting another file's results. The
endpoints are geometry-based candidates, not optimized reactant or product structures. Endpoint
inference samples `steps=8` amplitudes per displacement side from `min_ratio=0.6` through
`max_ratio=1.4`, selects each side's most frequent topology, and maps the candidate with more
fragments to the precursor. `sampling_method` defaults to `"harmonic_potential"` to space
squared amplitudes, and therefore the
harmonic potential (or the magnitude of the potential-energy decrease for an imaginary mode),
evenly. Set it to `"amplitude"` to use linear-amplitude spacing. The option is also available on `additional_pre_post_ts`, `to_diff_rdmol`, and
`save_pre_post_ts`.

The standard endpoint pair is unchanged by the optional additional sampling. To generate an
additional-sampling pair, keep the standard endpoints' conformers and call
`additional_pre_post_ts(pre, post)`;
atoms incident to changed bonds remain at their endpoint coordinates while the other atoms are
resampled along the imaginary mode. If no bond changes are present, the input pair is returned.

## `to_summary_df`

```python
summary = batch.to_summary_df(
    mode="frame",
    frame=-1,
    brief=False,
    flatten_columns=True,
    on_missing_frame="skip",
)
print(summary.shape)
```

??? example "Output"

    ```text
    (1, 23)
    ```

| Parameter | Default | Contract |
| --- | --- | --- |
| `mode` | `"frame"` | Summarize selected frames or one row per file with `"file"`. |
| `frame` | `-1` | Frame selector; used in frame mode. |
| `brief` | `True` | Compact fields when `True`; request expanded result fields with `False`. |
| `flatten_columns` | `False` | Convert the three-level column index to names such as `Energy.total_energy.hartree`. |
| `on_missing_frame` | `"skip"` | Drop unavailable frames or raise `IndexError` with `"error"`. |
| `n_jobs` | `-1` | Workers for batch summaries. MolOP applies the configured CPU limit and the number of tasks. |
| `**kwargs` | - | Extra options forwarded to `to_summary_series`. |

The return value is a `pandas.DataFrame`; no selected rows produces an empty
DataFrame. The [batch guide](../../guides/batch.md) and [batch summary
Notebook](../../examples/02-batch-summary-filter-select.ipynb) show the complete
table, including all columns generated by the shared example.

## `parallel_execute`

```python
def describe(parsed_file):
    return parsed_file.filename, parsed_file.detected_format_id

rows = batch.parallel_execute(
    describe,
    n_jobs=1,
    return_results=True,
)
print(list(rows))
```

??? example "Output shape"

    ```text
    [('water_mp2.out', 'orcaout')]
    ```

MolOP invokes `func(diskfile, *args, **kwargs)` once for each file in the batch.
`n_jobs` controls execution, `desc` labels progress, and `return_as` accepts
Joblib's `"list"`, `"generator"` or `"generator_unordered"` modes.
With the default `return_results=None`, a nonempty result list containing only
`None` values becomes `None`. Set `True` to keep every result or `False` to exhaust
the work and return `None`. Exceptions from the callable or Joblib propagate.

`_diskfiles_snapshot` is an internal alignment hook for MolOP operations and is
not part of normal application code.

## CLI and serialization

- See the [CLI command reference](../../reference/cli.md) for parsing, filtering, summary,
  and conversion chains.
- See [Source evidence and serialization](../../reference/behavior/serialization.md) for exporting file metadata and frame
  records to a database or audit system.

## Errors and boundaries {#errors-and-boundaries}

| Situation | Behavior |
| --- | --- |
| Unsupported input or parser | Single-source parsers raise. `AutoParser` skips unsuccessful files and includes the diagnostics when `return_report=True`. |
| Invalid frame selector | Invalid strings raise `ValueError`. Non-integer sequence members raise `TypeError`. Export reports can carry these errors as failed outcomes. |
| Missing summary frame | Skip by default. `on_missing_frame="error"` raises `IndexError`. |
| Unsupported writer or writer validation failure | A direct file or frame conversion raises by default. Use `return_report=True` to inspect the failed outcome. |
| One file fails during batch conversion | By default, MolOP logs a warning and returns an empty string or list for that file. With `return_report=True`, inspect `report.failures`. |

## Related pages

- [Parsing files](../../guides/parsing.md)
- [Batch summaries](../../guides/batch.md)
- [Transform behavior](../../reference/behavior/transforms.md)
- [Source evidence and serialization](../../reference/behavior/serialization.md)
- [Format support](../../reference/format_support.md)
- [Parser contract](parser.md)
- [Model and export contract](model.md)
