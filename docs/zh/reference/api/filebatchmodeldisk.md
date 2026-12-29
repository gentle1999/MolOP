# FileBatchModelDisk

`FileBatchModelDisk` 是 `AutoParser` 返回的批次容器，保存成功解析的文件，并提供批量过滤、摘要、
frame 选择、格式转换和图像预览操作。

解压[上手示例包](../../../assets/examples/quickstart.zip)，在包含 `jobs/` 的目录中汇总 8 份计算输出。

```python
from molop import AutoParser

batch = AutoParser("jobs/*", n_jobs=1)
summary = batch.to_summary_df(brief=False, flatten_columns=True, n_jobs=1)
print(summary.shape)
```

??? example "完整表格结果"

    ```text
    (8, 70)
    ```

    [Notebook 02](../../examples/02-batch-summary-filter-select.ipynb) 会自动渲染这次调用产生的
    完整 HTML DataFrame，不临时截取部分列。

`batch.filter_state("ts")` 返回包含候选帧的文件批次。
`batch.filter_state("ts", mode="frame")` 直接返回原帧列表，见[按状态筛选](../../guides/filtering.md#ts-frames)。

`check_export` 返回 `ExportReport`，每个输入文件对应一条结果。在同一批次上调用
`format_transform(report)` 执行计划。输出路径和部分失败的处理见[转换行为](../behavior/transforms.md)。

::: molop.io.FileBatchModelDisk.FileBatchModelDisk
    options:
      inherited_members:
        - check_export
        - format_transform
      show_if_no_docstring: true
      filters:
        - "!^_"
      docstring_style: null
