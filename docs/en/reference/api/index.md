# API Reference

Use these pages to look up call signatures, defaults and return types. Start with
[parsing](../../guides/parsing.md) or [export](../../guides/conversion.md) for a complete workflow.
A field can be part of the public model even when a particular input leaves it empty.
Check the [format overview](../format_support.md) and [scientific field index](../model_fields.md).

## Key Entry Points

- [AutoParser](autoparser.md)
- [FileBatchModelDisk](filebatchmodeldisk.md) for batches, including
  [`check_export`][molop.io.FileBatchModelDisk.FileBatchModelDisk.check_export] and
  [`format_transform`][molop.io.FileBatchModelDisk.FileBatchModelDisk.format_transform]
- [`PeriodicCell`][molop.PeriodicCell] and [`PeriodicStructure`][molop.PeriodicStructure]
  for periodic systems, including [preflight][molop.PeriodicStructure.check_export]
  and [export][molop.PeriodicStructure.format_transform]
- [`ExportOutcome`][molop.ExportOutcome] for a frame or file,
  [`ExportReport`][molop.ExportReport] for a batch
- [Registry](../../developer/extensions/registry.md)

## Modules

- [molop](molop.md)
- [molop.io](io.md)
- [molop.cli](cli.md)
- [molop.config](../config.md)
- [molop.structure](structure.md)
- [molop.unit](unit.md)
- [molop.utils](utils.md)
- [molop.utils.progressbar](progressbar.md)

## Minimal public workflow

```python
from molop import AutoParser

batch = AutoParser("water_mp2.out", n_jobs=1)
frame = batch[0][-1]
print(frame.energies.total_energy.m_as("hartree"))
```

??? example "Output"

    ```text
    -74.999374598107
    ```
