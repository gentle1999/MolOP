# Developer documentation

## Which modules implement a format?

**Parsers implement the reader. Models implement the writer.** XYZ under
`src/molop/io/logic/coords/` illustrates the four modules of a typical format.

| Role | XYZ implementation | When to edit it |
| --- | --- | --- |
| [`frame_model`](contracts/model.md#frame_model) | `frame_models/XYZFileFrame.py` | Add frame fields, validate inputs or change the text of a single record. |
| [`frame_parser`](contracts/parser.md#frame_parser) | `frame_parsers/XYZFileFrameParser.py` | Read atoms and coordinates from one source block. |
| [`file_model`](contracts/model.md#file_model) | `models/XYZFile.py` | Manage multiple frames and output separators. Register the writer. |
| [`file_parser`](contracts/parser.md#file_parser) | `parsers/XYZFileParser.py` | Identify the format and locate frames. Register the reader. |

**Reading** starts with the file parser. It locates each frame, asks the frame parser to build
it and adds it to the file model. Common models store scientific results and units across
formats. Applications handle database identity, admission policies and reaction paths.

**Export** accepts frames from any source. To turn XYZ into CP2K input, the CP2K frame model
reads atoms and positions. The caller can supply settings for a new calculation or request
a geometry template with `structure_only=True`. When combining jobs, the file model checks
that their shared sections agree. `check_export` validates the inputs and builds a plan. `format_transform`
executes it. Passing a format name directly includes preflight.

[Run the two-frame round trip](extensions/plugins.md#roundtrip) to see a built-in format and an external plugin work together.

## Dependencies between the four modules

Solid arrows show calls and references. Dashed arrows show the separate registration
functions in the file parser and file model modules. The diagram omits storage suffixes.

```mermaid
flowchart TD
    subgraph parser
        FP["file_parser<br/>MyFmtFileParser"] --> FR["frame_parser<br/>MyFmtFileFrameParser"]
    end
    subgraph model
        FM["file_model<br/>MyFmtFile"] --> M["frame_model<br/>MyFmtFileFrame"]
    end
    FP -->|_chem_file| FM
    FR -->|_file_frame_class_| M
    FP -.-> R["register_parser_reader"]
    FM -.-> W["register_writer"]
    R --> Registry
    W --> Registry
    M --> WriterMode
    M --> ExportProfile
    M --> WriterPlan
```

## Development entry points

| Task | Documentation |
| --- | --- |
| Add a format or register a plugin | [Format development and plugin registration](extensions/plugins.md) |
| Identify input, locate jobs and extract frames | [Parser contract](contracts/parser.md) |
| Choose containers, check inputs and render output | [Model and export contract](contracts/model.md) |
| Change documentation | [Documentation contributions](contributing/documentation.md) |
| Run tests and quality gates | [Development environment and quality gates](contributing/quality.md) |
| Understand the common QM model | [Common QM data model](architecture/qm_data_model.md) |
| Check fields and limits for a specific format | [Format overview](../reference/format_support.md) |
| Understand public containers and cross-program results | [Data containers and cross-QM semantics](../reference/data_model.md) |
| Inspect writer selection and declared modes | [Registry](extensions/registry.md) |
| Check parsing, frame selection and conversion behavior | [API contracts](contracts/api.md) |
| Verify CLI chaining and conversion reports | [CLI contract](contracts/cli.md) |
| Identify the source revision behind a page | [Documentation versions](release/versioning.md) |

When changing a public API, update user guides and executable examples so readers can complete
their tasks without consulting the developer documentation.
