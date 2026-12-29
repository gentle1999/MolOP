# AutoParser

`AutoParser` 是解析化学文件的主要入口。它会展开路径和 glob，根据扩展名候选及文件内容探测
reader，并返回包含成功解析文件的 `FileBatchModelDisk`。

```python
from molop import AutoParser

batch = AutoParser("water_mp2.out", n_jobs=1)
print(len(batch), batch[0].detected_format_id)
```

??? example "输出"

    ```text
    1 orcaout
    ```

扩展名如 `.out` 存在歧义时使用 `parser_detection="orcaout"`。路径规范化、frame 选择和失败文件
处理见[解析文件](../../guides/parsing.md)。

用 `AutoParser("results/*.out", sidecars=True)` 为每份日志自动查找附加文件。
也可以直接传入 `sidecars="job.fchk"` 或 `sidecars=["job.hess", "job.json"]`。
[附加文件的选择规则](../../guides/parsing.md)按输入格式区分。

使用 `return_report=True` 获取 batch 和逐路径报告。路径展开后按绝对路径去重并排序，
`input_index` 是排序后的序号。未匹配的 glob 产生零条记录；显式缺失路径产生一条 `missing`。

```python
from pathlib import Path
from molop import AutoParser

report = AutoParser(
    ["water_mp2.out", "missing.out", "water_mp2.out"],
    only_last_frame=True,
    return_report=True,
)

for outcome in report.outcomes:
    print(Path(outcome.file_path).name, outcome.status)
```

??? example "输出"

    ```text
    missing.out missing
    water_mp2.out ok
    ```

outcome 状态包括 `ok`、`empty`、`missing`、`skipped`、`unsupported`、`mismatch` 和 `error`。
reader warning 与可序列化失败信息保留在各 outcome 中；`report.batch` 仍是只包含成功文件的
`FileBatchModelDisk`。

如果不需要构造成功文件集合，可以使用顶层迭代接口逐条消费结果：

```python
from pathlib import Path
from molop import iter_parse_outcomes

for outcome in iter_parse_outcomes(["water_mp2.out", "missing.out", "water_mp2.out"], n_jobs=1):
    print(outcome.input_index, Path(outcome.file_path).name, outcome.status)
```

??? example "输出"

    ```text
    0 water_mp2.out ok
    1 missing.out missing
    2 water_mp2.out ok
    ```

本例使用 `n_jobs=1`，输出顺序固定。并行解析时按完成顺序返回。
`input_index` 表示按调用顺序展开路径后的索引。重复路径有各自的索引和结果。
提前停止迭代时，关闭迭代器可释放工作进程。设置 `fail_fast=True` 后，首个非 `ok` 结果
会触发 `BatchParseError` 并取消剩余工作。

::: molop.AutoParser
