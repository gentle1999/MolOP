# Parser contract

**The file parser and frame parser implement the reader.** The file parser identifies the format,
locates source blocks and creates the file model. The frame parser extracts the fields of one
selected block. Its base class constructs the frame model from those fields.
See the [model and export contract](model.md) for fields, preflight and rendering.

## The four modules of a format { #format_layout }

| Scope | Models store data and implement export | Parsers implement reading |
| --- | --- | --- |
| Frame | [`frame_model`](model.md#frame_model){ #frame_model }<br>`frame_models/*FileFrame.py` | [`frame_parser`](#frame_parser)<br>`frame_parsers/*FileFrameParser.py` |
| File | [`file_model`](model.md#file_model){ #file_model }<br>`models/*File.py` | [`file_parser`](#file_parser)<br>`parsers/*FileParser.py` |

Keep the modules for a format in one package. Disk and memory entry points share parsing logic.
Related formats can share modules. Read-only formats still need both models and can omit
export hooks. Write-only formats can omit both parsers.

The [MYFMT example package](../extensions/plugins.md#format_layout) uses a `MYFMT` header
for each frame, followed by at least one row with an atomic number and three coordinates in Å.

## Implement the reader in the parsers

Built-in formats and external plugins register the reader in the file parser module. Disk and memory parsers share the following methods.

| Owner | Required member | Responsibility |
| --- | --- | --- |
| file parser mixin | `format_id` | Declare the canonical lowercase, stripped format identifier. |
| file parser mixin | `_quick_check_file_format()` | Check any stable format fingerprint available near the start of the file. |
| file parser mixin | `_locate_segments()` | Return exact source ranges for all segments and their frames. |
| frame parser mixin | `_parse_block_to_result()` | Run the frame state machine or call a shared decoder. Return a `ModelParseResult`. |
| frame parser mixin | `_parse_frame()` | Project the result into the field mapping for the frame model. |
| `*FileParser.py` module | `register(registry)` | Register disk and memory parsing through one reader factory. |

Both file parsers bind `_frame_parser` and `_chem_file` to classes for their storage
backend. Both frame parsers bind `_file_frame_class_`. For a mixed trajectory,
`_frame_model_for(fields)` may select a specialized frame subclass. The disk parser
also declares `allowed_formats` and, when relevant, `allowed_filenames`.
Choose [matching file and frame bases](model.md#format_layout). Map extracted fields
to the corresponding model attributes.

Use `_locate_segments()` to define segment and frame boundaries. The base class takes frame slices from these ranges. Keep the old `_split_file()` and `_parse_metadata()` hooks out of new parsers.

### Locator requirements

`_locate_segments()` must return a non-empty `Sequence[LocatedSourceSegment]` and follow these rules:

- `LocatedTextBlock(start_char, end_char)` is a non-empty half-open character range `[start_char, end_char)` over the original `file_content`.
- Segments are source-ordered and non-overlapping. Every frame is contained by its segment and frames are ordered and non-overlapping within that segment.
- If a segment contains frames, those frame ranges must cover every non-whitespace character in the segment. Pure-whitespace gaps are allowed, for example blank lines between SMILES records. A zero-frame segment may retain arbitrary job metadata.
- Do not call `.strip()`, normalize line endings, or split and rejoin text before calculating ranges. Prefer regular-expression `match.span()` values or `splitlines(keepends=True)` with cumulative character offsets.
- A normal multi-conformer file generally uses one artifact-wide segment containing multiple frames. A multi-job input generally uses one segment per job. A calculation output generally uses one segment per job with multiple geometry frames.
- A segment may contain no frame, such as a calculation job that prints no coordinates. Do not fabricate an empty frame or borrow coordinates from an adjacent job.
- If no valid segment can be located, or the format requires a frame and none is found, raise `FormatMismatchError` or a specific parse error. Never return reconstructed text.

The locator receives decoded text. The base parser replaces a bare CR with LF without
changing character offsets and keeps both characters of a CRLF pair. Frame parsing then
uses a separate view with LF line endings. With `capture_source_evidence=True`, the base
parser derives `SourceSpan` values and SHA-256 hashes from the original source. Return
character ranges even when evidence capture is off. Strict decoding is the default.
`source_decode_errors="surrogateescape"` preserves offsets through malformed byte sequences.

Use `_quick_check_file_format()` to reject an incompatible source with `FormatMismatchError`.
The full parse always calls it. During automatic detection the two backends probe differently.

- The default UTF-8 disk probe reads up to `20_000` characters for the header check.
  If there is more text, `_quick_check_file_prefix()` receives the prefix. By default
  it calls `_quick_check_file_format()`. Override the prefix hook when a truncated
  record cannot pass the full check. Other encodings skip this UTF-8 probe.
- The memory adapter checks the complete normalized text. A separate
  `ReaderDetection.confirm_header` check can disambiguate candidates using the first
  `20_000` characters on either backend.
- If the format has no stable leading signature, the quick check can be a no-op.
  The locator or frame extractor must still reject mismatched input.

### Parsing phases

Disk and memory readers using `BaseFileParser` share the same file state machine.
The parser reads file-wide metadata before locating jobs and frames. It then extracts job
metadata, builds the file model and optionally records source evidence. Finally it parses
the selected frames in each job and finalizes the file.
With `only_last_frame=True`, the last geometry has `frame_id=0` in the retained file.
Enable `capture_source_evidence=True` to keep `segment_frame_index` and `file_frame_index`
for the original positions. A later job that failed before printing coordinates can
still determine the calculation status.

Keep frame state local to one call. Choose the next phase from the records present in
the current job, and finish at `DONE`. A structure-only read can stop after the atoms.
Use record boundaries to skip large tables. For counted arrays such as FCHK, check the
declared size even when skipping numeric conversion.

- Gaussian, Psi4, PySCF and Q-Chem logs dispatch phases in their frame parser. Use
  `context.source_records` to reuse records that the metadata phase already decoded.
- Molden, WFN, Cube and ORCA JSON share their format-specific decoder with the corresponding
  sidecar reader. The frame adapter wraps the decoder output in `ModelParseResult`.
- Exercise full reads, early exits and malformed records. The registry checks in
  `tests/test_parser_style_invariants.py` follow both reader entry points to the phase loop.

### Frame parser `frame_parser` { #frame_parser }

`frame_parsers/MyFmtFileFrameParser.py` handles one source block. `_parse_block_to_result`
checks the header, parses the atom rows and stops at `MyFmtParsePhase.DONE`.
`_parse_frame` calls `.model_data()` on the result to return a mapping keyed by frame model fields. The base class builds a frame using `_file_frame_class_`.
Both storage backends share this parsing code.

```python
--8<-- "docs/assets/examples/molop-myfmt/src/molop_myfmt/frame_parsers/MyFmtFileFrameParser.py"
```

### File parser `file_parser` { #file_parser }

`parsers/MyFmtFileParser.py` checks the header, then accumulates character offsets from
the original line lengths. The whole file forms one segment. Each `MYFMT` line starts a
new frame. The base class invokes `_frame_parser` for the selected blocks and adds the
frames to the file model specified by `_chem_file`. The module's `register` function
registers the reader alone.

```python
--8<-- "docs/assets/examples/molop-myfmt/src/molop_myfmt/parsers/MyFmtFileParser.py"
```

### Optional file parser hooks

| Hook | Use case |
| --- | --- |
| `_default_frame_indices()` | Select the default frame range without changing source indices. `only_last_frame=True` takes precedence. |
| `_parse_artifact_metadata()` | Artifact-wide metadata such as software name and version. |
| `_parse_segment_metadata()` | Per-job/segment metadata such as route, runtime, or termination status. |
| `_parse_located_segment_metadata()` | Use source boundaries while reading a job, for example to retain a CML layout. |
| `_postprocess_segment_metadata()` | Resolve dependencies across jobs while preserving the segment count. |
| `_prepare_file_metadata()` | Combine file-wide metadata with metadata from the selected jobs. |
| `_postprocess_frame_configuration()` | Complete one frame's calculation settings from its job metadata. |
| `_postprocess_parsed_frame()` | Apply format-owned cross-frame adjustments before append. |
| `_source_frame_role()` | Mark roles such as `initial`, `intermediate`, `terminal`, or `single_point`. |
| `_source_frame_fields()` | Populate format-specific source fields such as `coordinate_source`. |
| `_update_file_metadata_from_frames()` | Backfill file fields from the first or last frame after parsing. |

Override only the hooks the format needs. By default, `_parse_located_segment_metadata()`
calls `_parse_segment_metadata()` with normalized text. Override the former if you need the
source ranges. For formats where later jobs inherit earlier settings, such as Gaussian logs,
set `_parse_unselected_segment_metadata = True` to include earlier job metadata in the
last-frame path. Keep termination status at job scope unless it applies to a specific frame.

Set `_release_frame_text_early = True` on each concrete disk and memory file parser if later
frames and file finalization only need structured fields from earlier frames. Subclasses
must opt in separately. When the caller requests text
release, the base parser clears each frame's `frame_content` after postprocessing, evidence
capture and attachment. Keep the flag `False` if later hooks read earlier frames' text.
Passing `release_file_content=False` preserves all frame text in either case.

The frame parser receives a slice with normalized line endings and an immutable
`FrameParseContext`. The original source determines all offsets and hashes.
Read metadata from `context.additional_data`. Context values take precedence during frame
assembly. A frame parser can supply a complete graph in `provided_topology`. The base class
removes this entry before model validation, rejects incompatible charge or multiplicity
overrides and attaches the graph to the validated frame. Keep the block and context local
to the parse call.

### Other file parsers

- `coords/parsers/XYZFileParser.py` locates multiple coordinate frames.
- `gaussian/input/parsers/GJFFileParser.py` separates input jobs.
- `gaussian/log/parsers/G16LogFileParser.py` handles output from multiple jobs.

These paths are relative to `src/molop/io/logic/`. For loading built-in and external
formats, see [registering reading and writing independently](../extensions/plugins.md#registration).

## Registration and verification { #registration_rules_for_new_formats }

The built-in catalog discovers public `parsers/*FileParser.py` and `models/*File.py` modules
under `logic/`. In `parsers/*FileParser.py`, call `register_parser_reader` inside
`register(registry)` to bind the disk and memory parsers. Declare the priority and
[detection rules](../extensions/plugins.md#reader) in that module.
[Writer registration](model.md#writer_registration) belongs to the file model.

`CMLFileParser` locates all outer molecules. It selects the first by default
or the last with `only_last_frame=True`. `CMLFileFrameParser` maps atom IDs
to indices and passes a complete graph to the frame model through
`provided_topology`. Geometry alone leaves reconstruction available on demand.

`OpenBabelFileParser` registers with `unmatched=True` for unmatched disk
files. Text and bytes with a clear MOL2 or PDB header can also select this
reader automatically. Explicit selection uses `parser_detection="openbabel"`.

For binary or streaming formats handled by Open Babel, its file parser selects
the record for the frame parser. Byte ranges are available only when the backend
supplies source boundaries. The public memory API reads a supplied stream into
memory before selecting a reader.

Verify the following when you add a reader.

1. Disk, text and byte inputs produce the appropriate models. With evidence capture enabled, source indices match the original frames.
2. LF, CRLF, non-ASCII and multi-frame samples have correct source slices, byte spans and SHA-256 hashes.
3. Incompatible prefixes raise `FormatMismatchError`. Recognized but malformed inputs report a specific parse error.
4. [Run the example round trip](../extensions/plugins.md#roundtrip) and [regenerate the type declarations](model.md#typing).
