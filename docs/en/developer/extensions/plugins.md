# Format development and plugin registration

**Parsers implement the reader. Models implement the writer.** Built-in formats and
independently distributed plugins use the same layout. They differ in how MolOP discovers
their registration functions. Those functions connect existing parsers and models to the `Registry`.

## The four modules of a format { #format_layout }

The package at `docs/assets/examples/molop-myfmt/` implements a teaching format called `myfmt`.
Each frame starts with a line containing `MYFMT`. Each subsequent atom line contains an atomic
number and three Cartesian coordinates in Å. One file can contain several frames.

```text
molop_myfmt/
├── frame_models/MyFmtFileFrame.py
├── frame_parsers/MyFmtFileFrameParser.py
├── models/MyFmtFile.py
├── parsers/MyFmtFileParser.py
├── _requirements.py
├── _diagnostics.py
└── __init__.py
```

| Module | Responsibility |
| --- | --- |
| [`frame_model`](../contracts/model.md#frame_model) | Store atoms and positions for one frame, validate inputs and render one record. |
| [`frame_parser`](../contracts/parser.md#frame_parser) | Decode one source block into frame model fields. |
| [`file_model`](../contracts/model.md#file_model) | Manage frames and separators. Register the writer in this module. |
| [`file_parser`](../contracts/parser.md#file_parser) | Identify the format and locate frames. Register the reader in this module. |

The directories for `file_model` and `file_parser` are called `models/` and `parsers/`.
The frame model imports input requirements from `_requirements.py` and loss diagnostics from
`_diagnostics.py`. Each subdirectory has an empty `__init__.py`. Read-only formats can omit
export hooks. Write-only formats need only the models. Keep format-dependent logic in
these modules and their local helpers. The shared registry, conversion pipeline and CLI
use the declarations and adapters.

## Register reading and writing independently { #registration }

1. In `register(registry)` in `parsers/MyFmtFileParser.py`, call `register_parser_reader`
   with the disk and memory file parsers. Each binds its frame parser and file model
   through `_frame_parser` and `_chem_file`.
2. In `register(registry)` in `models/MyFmtFile.py`, pass the target `file_cls` and
   `frame_cls` to `register_writer`. Shared adapters provide `prepare` and `write`.
   The models own the format logic.

You can enable either direction independently. Adding INCAR export alone, for example,
only requires registering the file and frame models. Use `domain="file"` for conversion
from a file and `domain="frame"` for conversion from a single frame. Omit `domain` to
register both with the same settings, as in the example. Specify the domain explicitly
when the format supports just one.

| Deployment | How MolOP calls `register(registry)` in the two modules |
| --- | --- |
| Built-in format | Place the modules under `src/molop/io/logic/`. The catalog discovers public `parsers/*FileParser.py` and `models/*File.py` modules automatically. See XYZ under `coords/` and the rules for [readers](../contracts/parser.md#registration_rules_for_new_formats) and [writers](../contracts/model.md#writer_registration). |
| Independently distributed package | Declare a `molop.codecs` entry point in the package's `pyproject.toml`. The entry point calls both modules. |
| Manual registration by a host | Call the package's `register(registry)` once on the target `Registry` at startup. Avoid loading the same plugin again through automatic discovery. |

## Package the format as a plugin { #package }

The example's `pyproject.toml` maps `myfmt` to `molop_myfmt:register`. Built-in formats
need no changes to MolOP's `pyproject.toml`.

```toml
--8<-- "docs/assets/examples/molop-myfmt/pyproject.toml"
```

The entry point in `src/molop_myfmt/__init__.py` only calls the two registration functions.

```python
--8<-- "docs/assets/examples/molop-myfmt/src/molop_myfmt/__init__.py"
```

The example uses internal helpers from `molop.io.codecs._shared` in the current checkout.
These interfaces may change between versions. Before publishing, restrict the `molop`
dependency to the versions you tested. See [documentation versions](../release/versioning.md).

## Round-trip two frames from XYZ { #roundtrip }

Use an isolated test environment with this checkout of MolOP installed. Activate
that environment and install the example from the repository root.

```bash
uv pip install --no-deps ./docs/assets/examples/molop-myfmt
```

Start a new Python process in the same environment. A running registry will already
have cached its plugins after the first lookup. Preflight builds a plan. Execute it
and pass the resulting text to the parser for the same format.

```python
from molop import AutoTextParser

source = AutoTextParser("1\nfirst\nHe 0 0 0\n1\nsecond\nHe 0 0 1\n", parser_detection="xyz")
check = source.check_export("myfmt", frame="all")
assert check.ok and check.value is None
text = source.format_transform(check)
restored = AutoTextParser(text, parser_detection="myfmt")
assert len(restored) == 2
assert restored.format_transform("myfmt", frame="all") == text
print(text)
```

??? example "Two MYFMT records"

    ```text
    MYFMT
    2 0.0 0.0 0.0
    MYFMT
    2 0.0 0.0 1.0
    ```

The input frames come from XYZ. The target frame model reads atoms and coordinates directly,
so the caller can skip constructing a `MyFmtFileFrameDisk`. Use
`restored[0].format_transform("myfmt")` to export the first frame alone.
If `myfmt` is unavailable, check that the Python interpreter running the example
can import `molop_myfmt`. A project sync can remove a manually installed package.

## Reader detection and errors { #reader }

A file parser declares its canonical name as `format_id`. The disk parser declares
extensions and fixed filenames in `allowed_formats` and `allowed_filenames`.
The adapter created by `register_parser_reader` forwards `ParseOptions`, wraps the
file model in a `ParseResult` and sets `detected_format` and `StructureLevel.COORDS`.

### Automatic detection

Use `_quick_check_file_format` on the file parser for inexpensive checks such as the
`MYFMT` header. When multiple candidates need disambiguation, define a function such
as `confirm_header` in the file parser module and pass
`detection=ReaderDetection(confirm_header=confirm_header)` to `register_parser_reader`.
Import `ReaderDetection` from `molop.io.codec_types`.

- `confirm_header(prefix)` confirms the header. A `True` result selects this format alone and preserves its errors.
- `defer_result(value)` holds a weak match while later readers try to parse a more complete record.
- `fallback_only=True` skips this reader when another result is on hold.
- `allow_fallback(filename)` decides from the lowercase filename whether to append an Open Babel candidate.
- `exclusive_filename=True` skips extension-only candidates and the Open Babel fallback when automatic detection matches a declared filename. For example, `vasprun.xml` selects the VASP parser.

`unmatched=True` registers a disk fallback. To opt into automatic detection
for text and bytes, supply `confirm_header`. The registry tries the fallback
header only if no named reader confirms the input. A caller can still use
`parser_detection` to select a reader explicitly.

### Parse errors and warnings

Raise `FormatMismatchError` for an unrecognized first line so automatic detection can
try another candidate. Once the header matches `MYFMT`, a malformed coordinate row
raises a `ParseError` with the line number within its frame. For ambiguous loaded
text, automatic detection can still try other readers. A confirmed header or explicit
`parser_detection="myfmt"` keeps the failure scoped to MYFMT. The per-file report returned by
`AutoParser(..., return_report=True)` includes any `ParseResult.warnings` from the
underlying `ReaderCodec`. By default, `AutoParser()` returns the successful batch.

### Parse state and source loading

Frame parsers use an immutable `FrameParseContext` for metadata and options. Keep the
current block, cursor and context local to the parse call. Disk parsers normally call
`parse(path)`. If the caller already loaded the source, `parse_bytes(..., file_path=...)`
and `parse_decoded_source(..., file_path=...)` preserve disk identity and exact offsets.
See the [frame parser contract](../contracts/parser.md#frame_parser).

## Declare writer inputs on the model { #writer }

Set `writer_requirements = MYFMT_MODES` and `export_profile = MYFMT_PROFILE` on the
`frame_model`. File and frame exports share both declarations. The `positions` mode in
`_requirements.py` requires elements and coordinates.

```python
--8<-- "docs/assets/examples/molop-myfmt/src/molop_myfmt/_requirements.py"
```

`_diagnostics.py` declares possible information loss. MYFMT stores positions but cannot
represent bonds, charge or spin multiplicity. Frames lacking those fields still export.
Preflight reports the loss of a non-default charge or multiplicity.

```python
--8<-- "docs/assets/examples/molop-myfmt/src/molop_myfmt/_diagnostics.py"
```

Other formats can declare optional data in `WriterMode.optional`, additional options in
`extra_args` and mandatory arguments in `required_args`. A periodic format could put
`CELL.accepting("cell")` in `required` to let `cell=` supply a missing cell.
`accepting("method", "basis_set")` specifies one group of arguments. A second call
to `accepting("route_section")` on the returned field declares an alternative.
Use the returned field in `WriterMode`. `accepting` leaves the original field unchanged.

During preflight the model selects a mode, resolves defaults and native sections and checks
`mode.missing_fields(data, options)` and `mode.missing_args(options)`. Raise
`MissingExportData(message, *missing)` for missing data. Check shapes and units, then
call `record_writer_mode(mode)`. For conditional graph reconstruction, declare the
condition with `WriterMode(graph_when=...)` so batch preparation and rendering agree.

### Declare which fields the plan tracks

By default, a plan tracks `required` and `optional` fields and their alternative representations.
When arguments supply a whole group, the plan skips that group's frame fields. A partial
override keeps the other fields active. For example, `charge=0` supplies the charge while the
frame still supplies multiplicity. Use `WriterField.extra_paths` or `WriterMode.extra_paths`
for inputs used only in validation or inference. These paths add no requirements to the matrix.

The `position_inputs` callback uses `atom_paths` to follow the same priority as
`frame_atom_sequence` on the frame model. It reads atomic numbers from `atoms` when
available and falls back to `atom_symbols` only when needed.

The callback receives a view of stored fields, the arguments and all candidate paths for
the mode. It returns the paths to track and takes over the default argument override logic.
MolOP runs it at plan creation and reuse, so adding `atoms` will switch the selection.
Use dotted paths for nested fields such as `energies.reference_energy`. The path
`comments.items.0.text` selects only the first row's text. Share selection rules with
the model's preflight hook and keep computed properties, array validation and rendering out of the callback.

Select columns of a mapping with `rows.*.values`. This tracks key order and each record's
`values` field. Use `rows.*` for the keys and their order alone. For a sequence of rows, `rows.*.0`
tracks the first item of each row. For example, KPOINTS validates
option names before reading the point list. Use `source.is_dynamic("atoms")` to detect a
computed attribute without loading it. A provider can signal changes to dynamic values through
`__molop_revision__` or `revision`.

Plans track all supplied options by default. For partial overrides inside a mapping,
`WriterMode.option_dependencies(options)` returns paths relative to the keyword dictionary.
For example, an explicit KPOINTS `title` overrides `kpoints.title`. The plan still tracks
the point list and the explicit title. A batch shares this selection, so the callback can
only depend on options. If every candidate mode supplies a callback, MolOP uses the union
of their paths. Otherwise the plan tracks all options.

If the writer provides an `export_profile`, declare which changes can affect its notices.
In `molop.io.codecs._shared.export_diagnostics`, use `@loss_flags` for lightweight checks
that derive omitted field names from stored values. Use `@diagnostic_inputs()` when the mode's paths and arguments
cover every input to the rule. For additional fields, use `@diagnostic_inputs(probe)` and
add the paths to `result.paths` in `probe(result, source)`. Legacy rules without a declaration
trigger conservative checks of stored data.

If notices depend on the selected mode per frame, call
`record_writer_mode(mode, per_frame=True, fields=("selective_dynamics",))` once when preparing
that frame. Use `fields` for conditional inputs actually used. Diagnostic rules can read
`result.mode` and `result.selection.fields` without evaluating properties again.
Handle `result.selection is None` during dependency probes before mode selection.

### Prepare an export plan in the model

The registry checks argument names first. The adapter's `prepare` method then calls
the target model's preflight hook. The example uses
[`_plan_export` on the frame model](../contracts/model.md#frame_model) to read the
source frame directly and return a `WriterPlan(render)`. Formats that first normalize
data on a target frame can implement `_prepare_export` there. A direct call to
`format_transform("myfmt")` runs preflight once and then renders the plan.

- The first `format_transform(check)` calls `render`. Further calls reuse the result while
  inputs stay unchanged. Include all fields you read, optional data and alternative
  representations in `writer_requirements` so the plan can detect edits. For dynamic
  properties, store an integer `__molop_revision__` or `revision` on the provider and
  increment it when its data changes. Change detection avoids invoking computed properties.
  Hold references to just the fields you need. Validate large arrays in chunks. If an algorithm
  modifies its inputs, make working copies of the affected fields in `render`.
  Set `in_process=True` if a worker process cannot deserialize the retained objects.
- For a directory writer, declare all possible names in `output_members`. Pass a tuple of
  `BundleLayout(members, input_paths, overwrite)` objects to `WriterPlan` as `bundles`,
  one per record. Include the selected names in order, the inputs to protect and the overwrite
  policy. Return a matching `FileBundle` for each record and let MolOP publish the files.
- Legacy plugins registered through `Registry.writer_factory` with just `write` still work. Preflight can check their declarations,
  inspectable signatures and reserved paths. These plugins read the source and determine
  the exact directory members at execution. For changes that exist only in external state,
  update the provider's revision or call `check_export` again.

The [CLI](../contracts/cli.md) uses the declaration to discover writer options.
The signatures and docstrings of `write()` and `_render()` supply types, defaults and help.
Plugins without declarations retain signature-based discovery. The published conversion
matrix includes only built-in writers.

## Loading and precedence

For automatic disk detection, filename matches come first, followed by compound
extensions and then shorter suffixes. For example, `.molden.input` precedes `.input`.
Within a group, higher `priority` values come first and ties retain registration order.
For writers, domain and graph policy determine the candidate group before priority
decides among implementations. Test collisions with existing formats explicitly.

By default, the first lookup on a `Registry` loads built-ins and then installed plugins
once for that instance, including under concurrent access. Plugins can query formats
already available during `register()`. To test a manually registered plugin alone,
create `Registry(autoload_defaults=False)` and pass that instance to the plugin's
`register` function. Public parsing and conversion calls use `codec_registry.default_registry`.

MolOP loads third-party entry points in order of name and value. If a plugin fails to
import, has no callable `register()`, or fails during registration, MolOP emits
`CodecPluginWarning` and continues loading the remaining plugins. If `register()`
raises an exception, MolOP rolls back changes made by that call to the current registry.
The plugin remains responsible for any files it writes and other external side effects.
Plugin tests should treat these warnings as installation or compatibility errors.

## Verification checklist

Cover at least these behaviors:

1. The installed entry point is discovered by the default registry and registers only once.
2. Both explicit `parser_detection="myfmt"` and extension-based automatic selection parse a fixture.
3. A probe mismatch falls through to the next reader, while a real parse error is not swallowed.
4. `ParseOptions` reaches the file/frame parser, and reader warnings appear in the structured report.
5. The returned disk file model joins a batch and supports summaries, frame selection, and `format_transform()`.
6. Writer tests cover string rendering, disk output, naming, file/frame domains, and failure behavior.
7. Run the contract suite against both the minimum supported MolOP release and current mainline.

When adding a built-in format, update the paired format pages and user examples, then
run the [quality gates](../contributing/quality.md). Keep the evidence in
`tests/format_feature_coverage/support_matrix.py` aligned with tested capabilities.
For writers, [update the matrix examples and snapshots](../contributing/documentation.md)
alongside the live declarations.
