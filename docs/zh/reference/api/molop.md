# molop

下表列出的名称都可以从 `molop` 直接导入。[Python API 初体验](../../getting_started/python-api.md)
介绍首次解析的步骤。路径和批量解析参数见 [AutoParser](autoparser.md)。

| 任务 | 公开名称 |
| --- | --- |
| 读取文件和内存数据 | `AutoParser`、`AutoFileParser`、`AutoMemoryParser`、`AutoTextParser`、`AutoBytesParser`、`AutoParserMemory`、`ParseOptions` |
| 查看单次计算和批次结果 | `Calculation`、`BatchParseResult`、`FileParseOutcome`、`ParseFailure`、`BatchParseError`、`iter_parse_outcomes` |
| 预检与写出 | `ExportOutcome`、`ExportReport`、`FileBundle` |
| 处理周期结构 | `PeriodicCell`、`PeriodicStructure`、`PeriodicBond`、`PeriodicTopology`、`PeriodicComponent` |
| 重建周期键 | `reconstruct_periodic_bonds`、`PeriodicReconstructionOptions`、`PeriodicReconstructionAttempt`、`PeriodicReconstructionResult` |
| 采样波函数 | `ScalarGrid`、`sample_wavefunction` |
| 查看配置与版本 | `molopconfig`、`moloplogger`、`__version__` |

晶胞和跨胞键的约定见[周期结构](../periodic.md)。转换计划的有效范围见[转换行为](../behavior/transforms.md)。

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
