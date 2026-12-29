# Model and export contract

**File and frame models store data and implement the writer for a target format.**
On input, the [parsers](parser.md) supply the fields. On export, the target models use
the fields available on the source frame and the options supplied by the caller.
For example, a CP2K writer can take atoms and coordinates from an XYZ frame and
calculation settings from the caller. Eligibility depends on these inputs, independent
of the source filename or format.

## The four modules of a format { #format_layout }

| Scope | Models store data and implement export | Parsers implement reading |
| --- | --- | --- |
| Frame | [`frame_model`](#frame_model)<br>`frame_models/*FileFrame.py` | [`frame_parser`](parser.md#frame_parser)<br>`frame_parsers/*FileFrameParser.py` |
| File | [`file_model`](#file_model)<br>`models/*File.py` | [`file_parser`](parser.md#file_parser)<br>`parsers/*FileParser.py` |

## Choose the containers

A file model is a re-iterable sequence of frames. `BaseChemFile` manages `frames`, indexing,
appending and file-wide metadata. `BaseChemFileFrame` manages `frame_id`, `prev` and `next`.
Put fields specific to one geometry or job on the frame. Keep shared metadata on the file.

| Data | File base | Frame base |
| --- | --- | --- |
| Controls such as INCAR and KPOINTS | `BaseChemFile` | `BaseChemFileFrame` |
| Elements, coordinates and electronic state | `BaseCoordsFile` | `BaseCoordsFrame` |
| Calculation requests and resources | `BaseQMInputFile` | `BaseQMInputFrame` |
| Computed properties such as energies and vibrations | `BaseCalcFile` | `BaseCalcFrame` |

Use `DiskStorageMixin` and `MemoryStorageMixin` for the two storage backends. Share fields
and validators across them. Parsers extract data. Model validators normalize fields and
units and derive properties. When a public parser receives `release_file_content=False`,
it retains the decoded text in `file_content` and `frame_content`. The default is to
clear both. Structured data should remain usable after `release_file_content()`. Read-only formats
also need both model classes. Write-only formats can reuse existing models and omit both parsers.

## Implement the writer in the models

Both modules below come from the runnable [MYFMT example package](../extensions/plugins.md#format_layout).
Its [frame parser](parser.md#frame_parser) and [file parser](parser.md#file_parser)
read the text back into these models.

- Declare `writer_requirements` and `export_profile` on the frame class. `WriterMode` declarations drive preflight, the conversion matrix and input tracking. `ExportProfile` defines notices and the additional dependencies needed to keep them current.
- Select fields according to the options and check them in preflight. Raise `MissingExportData` with the missing fields and a recovery hint.
- Return `WriterPlan(render)`. Defer computation and text generation to `render`. Keep references to large arrays and validate them in chunks.
- Handle shared sections, record order and splitting in the file class. The shared adapters provide `prepare` and `write` for file and frame exports.
- Document options and the return type in the frame's `_render` signature and docstring. The typing generator reads both.

### Frame model `frame_model` { #frame_model }

`frame_models/MyFmtFileFrame.py` inherits atoms and coordinates from `BaseCoordsFrame`.
`_plan_export` accepts frames from any source. It checks missing data, units, shapes and
atom counts, then returns a deferred plan. `render` formats the coordinate rows only on
execution. `_render` reuses the same planning logic for direct rendering of a model.
See [input requirements and loss diagnostics](../extensions/plugins.md#writer) for the two constants.

```python
--8<-- "docs/assets/examples/molop-myfmt/src/molop_myfmt/frame_models/MyFmtFileFrame.py"
```

### File model `file_model` { #file_model }

`models/MyFmtFile.py` declares the frame type and separator. It registers the writer at
the end of the module. Each record is independent, so the shared file adapter executes
the frame plans in selection order. With `embed_in_one_file=True` it joins records
using `file_frame_separator`. With `False` it returns separate strings. When frames
share headers or calculation settings, the file model also checks for conflicts.

```python
--8<-- "docs/assets/examples/molop-myfmt/src/molop_myfmt/models/MyFmtFile.py"
```

## Assemble a document from frames

| Document structure | File class responsibilities | Example |
| --- | --- | --- |
| Independent records with a separator | Set `FileMixin.file_frame_separator`. | `coords/models/XYZFile.py` |
| One record per document | Inherit `SingleRecordFileMixin` and set `_frame_type`. The frame's `SingleRecordFrameMixin` binds the options. | `vasp/input/models/INCARFile.py` |
| Shared header or sections | Inherit `PlannedFileMixin` and implement `_plan_export` to check common fields and assemble selected indices. | `cp2k/input/models/CP2KInpFile.py` |
| Jobs that need a projection onto the target input model | Use `_prepare_record_export` to reuse individual records during assembly. | `psi4/input/models/Psi4InpFile.py` |

## Preflight and rendering

`check_export` prepares a plan. The target's field declarations determine eligibility,
diagnostics and when a plan expires. A missing optional field must still allow export in
the selected mode. Apply permitted option values before checking for missing fields.
For MYFMT, the file adapter gets the separator from the file model and calls the frame
model for each selected frame.

```mermaid
sequenceDiagram
    participant IO as MolOP
    participant FM as file_model
    participant M as frame_model
    loop Each distinct selected frame
        IO->>M: _plan_export(source)
        M-->>IO: WriterPlan
    end
    IO->>FM: Get record separator
    Note over IO,M: check_export returns a report here
    opt format_transform
        IO->>IO: Execute plan, join or split records
    end
```

Reusing a `check_export` report first checks its dependencies. A current plan can run
immediately or return its cached output. Changes to relevant inputs trigger a new
preflight for affected records. The shared adapter prepares each distinct frame index
once and preserves repetitions in the rendered output. If you implement file assembly
yourself, use `prepare_record` and `render_records` or `prepare_part` for a record with
shared sections. See the [plan reuse rules](api.md#check_export) for version tracking,
strict fingerprints and invalidation.

`molop.io.codecs._export` manages execution and caching. `prepared.py` prepares
plans, `records.py` reuses per-frame results, `revision.py` tracks field versions
and fingerprints, and `refresh.py` repeats preflight on stale records.
Each format model owns its validation and rendering. Plugins use `WriterPlan` from
`molop.io.codec_types` and [register against the registry](../extensions/plugins.md#registration).
The helpers under `codecs._shared` and `codecs._export` are internal.

## Register the writer { #writer_registration }

Call `register_writer` in `models/*File.py` with the file class defined in that module
and its corresponding frame class. Implement record validation and `_render` in
`frame_models/*FileFrame.py`. Define `<FORMAT>_MODES` in `_requirements.py` and
`<FORMAT>_PROFILE` in `_diagnostics.py`. The old `codecs/*_reader.py` and
`codecs/*_codec.py` paths support existing imports only. Keep new conversions behind
`check_export` and `format_transform`. Existing convenience methods such as `to_XYZ()`
and `to_SMILES()` remain available for compatibility. Avoid adding a format-specific
method or a separate writer class.

Register the disk file and frame classes. The memory classes share their implementations.
Set `required_level` and `default_graph_policy` for formats that use a molecular graph.
The adapters call `_plan_export` on the target class when available. Formats that normalize
fields by projecting them onto the target model can implement `_prepare_export` on that frame.

For `cp2kinp`, `cp2k/input/frame_models/CP2KInpFileFrame.py` prepares one `FORCE_EVAL`
per frame. `cp2k/input/models/CP2KInpFile.py` registers both domains. For combined output,
the file class checks that shared sections such as `GLOBAL` agree across frames. Use
`embed_in_one_file=False` when those sections differ.

## Choose file and frame interfaces

File and frame exports have independent registry entries. Resolution constructs only the requested writer.

- Omit `domain` to share registration settings. For example, CML registers once. Its file class combines XML records and its frame class renders a single molecule.
- To vary priority or graph policy, call the helper separately with `domain="file"` and `domain="frame"`. If only one domain makes sense, register just that one. Requesting an unregistered domain raises `UnsupportedFormatError`.
- Use `frame_as_file=True` when even a single frame requires the full file header. FakeG uses this option to assemble a complete document from one frame.

## Writing several files per record

Each frame in a [VASP input directory](../../reference/formats/vaspinp.md) represents one calculation.
`vasp/input/frame_models/VASPInputFileFrame.py` reuses the POSCAR, INCAR and KPOINTS checks and renderers.
Each of `VASPInputFile.py`, `INCARFile.py` and `KPOINTSFile.py` in `vasp/input/models/`
registers its own file and frame classes. The legacy `VASPInputFile.register()` entry point
still registers all three targets.

- Declare the required data, optional data and options for each mode in `writer_requirements`.
- List every possible filename in `output_members`, including optional files. Names must be direct children.
- Return a `FileBundle` from each record’s `render` function with the actual filenames as keys and text or bytes as values.
  Supply one matching `BundleLayout` per record in `WriterPlan.bundles` so preflight can check
  filenames, inputs and overwrite rules without rendering. For split selections the file
  adapter returns a list in selection order. The export pipeline writes the files.
- If rendering reads local files, record their paths in `FileBundle(files=..., input_paths=...)`
  and implement `additional_inputs(frame, options)`. Batch exports use this hook to catch
  conflicting paths across jobs before starting workers.
- `file_path` names the destination directory. Existing files are protected by default.
  `overwrite=True` on a `FileBundle` allows replacement of regular files in the current output.
  Inputs, symbolic links and members omitted from this export remain protected.

## Verify models and exports

1. Iterate over the file twice and check frame indices and neighbor links after copying.
2. Test required fields, optional fields, caller-supplied values and diagnostics in both domains.
3. Check multi-frame selection, repeated indices, joined and split output, and plan reuse after relevant edits.
4. For formats with both directions, [run a round trip](../extensions/plugins.md#roundtrip) and compare retained fields and units.

## Update the generated type declarations { #typing }

Regenerate the type declarations after adding a built-in format, changing registration or
editing the frame model's `_render` signature. The generator reads source code statically.
Use a literal format ID, pass `frame_cls` as a named class and, if specified, use a literal
`domain` in the call to `register_writer`. External entry points do not generate built-in
overloads.

- `uv run python scripts/generate_io_typing_catalog.py`
- `uv run python scripts/generate_chemfile_format_transform_stubs.py`

Check the four module bindings in the live registry, run the example plugin round trip and
verify that the generated declarations are up to date.

- `uv run pytest -q tests/test_io_codec_architecture.py tests/test_parser_style_invariants.py tests/test_developer_format_example.py --no-cov`
- `uv run python scripts/generate_io_typing_catalog.py --check`
- `uv run python scripts/generate_chemfile_format_transform_stubs.py --check`
