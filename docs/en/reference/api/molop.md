# molop

Import these entry points from `molop`. The [Python API guide](../../getting_started/python-api.md)
walks through the first parse. See [AutoParser](autoparser.md) for paths and batch options.

| Task | Public names |
| --- | --- |
| Read files and in-memory data | `AutoParser`, `AutoFileParser`, `AutoMemoryParser`, `AutoTextParser`, `AutoBytesParser`, `AutoParserMemory`, `ParseOptions` |
| Inspect individual and batch results | `Calculation`, `BatchParseResult`, `FileParseOutcome`, `ParseFailure`, `BatchParseError`, `iter_parse_outcomes` |
| Preflight and export | `ExportOutcome`, `ExportReport`, `FileBundle` |
| Work with periodic structures | `PeriodicCell`, `PeriodicStructure`, `PeriodicBond`, `PeriodicTopology`, `PeriodicComponent` |
| Reconstruct periodic bonds | `reconstruct_periodic_bonds`, `PeriodicReconstructionOptions`, `PeriodicReconstructionAttempt`, `PeriodicReconstructionResult` |
| Sample a wavefunction | `ScalarGrid`, `sample_wavefunction` |
| Inspect configuration and version | `molopconfig`, `moloplogger`, `__version__` |

See [periodic structures](../periodic.md) for cell and bond conventions and
[export behavior](../behavior/transforms.md) for the lifetime of an export plan.

::: molop
    options:
      show_if_no_docstring: true
      filters:
        - "!^_"
        - "!^AutoParser$"
        - "!^model_config$"
      inherited_members:
        - check_export
        - format_transform
