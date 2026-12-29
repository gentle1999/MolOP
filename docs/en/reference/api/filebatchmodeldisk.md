# FileBatchModelDisk

`FileBatchModelDisk` is the collection returned by `AutoParser`. It keeps successfully parsed files
and provides batch-level filtering, summaries, frame selection, conversion, and image previews.

Extract the [quickstart archive](../../../assets/examples/quickstart.zip) and run this example from the directory containing `jobs/` to summarize all eight calculations.

```python
from molop import AutoParser

batch = AutoParser("jobs/*", n_jobs=1)
summary = batch.to_summary_df(brief=False, flatten_columns=True, n_jobs=1)
print(summary.shape)
```

??? example "Complete table result"

    ```text
    (8, 70)
    ```

    [Notebook 02](../../examples/02-batch-summary-filter-select.ipynb) renders the complete HTML
    DataFrame from this call without selecting a temporary subset of columns.

`batch.filter_state("ts")` returns a batch of files with candidates.
`batch.filter_state("ts", mode="frame")` returns the matching original frames as a list.
See [filtering by state](../../guides/filtering.md#ts-frames).

`check_export` returns an `ExportReport` with one outcome per input file.
Use the same batch to call `format_transform(report)`. For output paths and
partial failures, see [export behavior](../behavior/transforms.md).

::: molop.io.FileBatchModelDisk.FileBatchModelDisk
    options:
      inherited_members:
        - check_export
        - format_transform
      show_if_no_docstring: true
      filters:
        - "!^_"
      docstring_style: null
