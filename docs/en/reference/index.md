# Reference

Use this index to look up a specific option or behavior. For a first example, see
[Quick Start](../getting_started/index.md) or [Workflows](../guides/index.md).

| Look up | Entry | Contents |
| --- | --- | --- |
| How to choose among related tools | [Tool selection](comparison.md) | Compare the roles and boundaries of MolOP, cclib, and pymatgen |
| Configuration defaults and global policies | [Configuration](config.md) | Logging, parallelism, structure recovery, and drawing |
| CLI parameters and chain rules | [CLI command reference](cli.md) | Global options, parse options, operations, and writer arguments |
| Format capabilities | [Format overview](format_support.md) | Per-format pages, read and write support, scientific fields and limits |
| Convert between formats | [Format conversion matrix](conversion_matrix.md) | Required frame data, writer options, example results and information loss for each direction |
| Understand containers and compare programs | [Data containers and cross-QM semantics](data_model.md) | Public containers, field relationships, units, identity and cross-QM rules |
| Calculate periodic distances and coordination | [Periodic structures and bonds across cell boundaries](periodic.md) | Cells, minimum images, periodic topology, supercells and storage |
| A scientific field | [Scientific field index](model_fields.md) | Find common fields by property |
| Python signatures and members | [Python API](api/index.md) | Core entry points, module APIs, and generated source reference |
| Export plans and file paths | [Export behavior](behavior/transforms.md) | Preflight, rendering, paths, reports and plan reuse |
| Preserve results and provenance | [Source evidence and serialization](behavior/serialization.md) | File and frame payloads, source indices, units and model round trips |

## How to use the reference

- Check the [format overview](format_support.md) and individual format pages for capability coverage.
- Use the [Python API](api/index.md) and its generated pages for names, signatures, and defaults.
- Prefer per-call arguments; change the [global configuration](config.md) only for a policy that should affect later calls.
