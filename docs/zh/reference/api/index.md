# API 参考

这里可以查询函数签名、默认值和返回类型。完整流程见[解析文件](../../guides/parsing.md)
和[格式转换](../../guides/conversion.md)。源文件可能只提供模型字段中的一部分，
可结合[格式支持概览](../format_support.md)和[科学字段索引](../model_fields.md)核对。

## 关键入口

- [AutoParser](autoparser.md)
- [FileBatchModelDisk](filebatchmodeldisk.md) 管理批次，提供
  [`check_export`][molop.io.FileBatchModelDisk.FileBatchModelDisk.check_export] 和
  [`format_transform`][molop.io.FileBatchModelDisk.FileBatchModelDisk.format_transform]
- [`PeriodicCell`][molop.PeriodicCell] 和 [`PeriodicStructure`][molop.PeriodicStructure]
  表示周期体系，支持[预检][molop.PeriodicStructure.check_export]和[写出][molop.PeriodicStructure.format_transform]
- [`ExportOutcome`][molop.ExportOutcome] 记录单帧或单个文件的结果，
  [`ExportReport`][molop.ExportReport] 汇总批次结果
- [Registry](../../developer/extensions/registry.md)

## 模块

- [molop](molop.md)
- [molop.io](io.md)
- [molop.cli](cli.md)
- [molop.config](../config.md)
- [molop.structure](structure.md)
- [molop.unit](unit.md)
- [molop.utils](utils.md)
- [molop.utils.progressbar](progressbar.md)

## 最小公共流程

```python
from molop import AutoParser

batch = AutoParser("water_mp2.out", n_jobs=1)
frame = batch[0][-1]
print(frame.energies.total_energy.m_as("hartree"))
```

??? example "输出"

    ```text
    -74.999374598107
    ```
