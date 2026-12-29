# 格式转换与信息保留

在[格式转换能力矩阵](../conversion_matrix.md)中查找目标格式的必需信息、可选信息和可补充参数。
写出器读取所选帧和本次参数。仅凭源文件的扩展名无法判断转换能否成功。

## 返回值

| 调用对象 | `check_export(...)` | `format_transform(...)` |
| --- | --- | --- |
| 帧或独立的 [PeriodicStructure](../periodic.md) | `ExportOutcome` | 一段文本或一个 `FileBundle` |
| 文件 | 所选帧共用一个 `ExportOutcome` | 一个结果，指定 `embed_in_one_file=False` 时返回列表 |
| 批次 | 每个文件一条结果，汇总为 `ExportReport` | 以源路径为键、各文件的转换结果为值的字典 |

直接调用 `format_transform("xyz")` 会先预检再渲染。需要先查看转换计划时，将预检结果原样传给同一对象的
`format_transform`。写入磁盘后仍会返回渲染内容。传入 `return_report=True` 可改为获取诊断结果，
并通过 `outcome.value` 或 `report.outputs` 读取成功转换的内容。

## 预检、预览与写出

将[水分子计算样例](../../../assets/examples/water_mp2.out)下载到当前目录。
下例先规划输出路径，预览时渲染坐标，写盘时复用结果。预检时目标目录可以尚未创建。

```python
from pathlib import Path
from molop import AutoParser

batch = AutoParser("water_mp2.out", n_jobs=1)
check = batch.check_export("xyz", output_dir="structures", n_jobs=1)
if not check.ok:
    raise ValueError(check.failures[0].failure.message)

preview = batch.format_transform(check)
print(check.outcomes[0].status, preview[batch.file_paths[0]].splitlines()[0])
report = batch.format_transform(check, write_to_disk=True, return_report=True)
print(report.outcomes[0].status, Path("structures/water_mp2.xyz").is_file())
```

??? example "输出"

    ```text
    ready 3
    written True
    ```

`ready` 表示预检通过。分子图重建、波函数采样或渲染仍可能失败。可逐项检查
`failure`、`missing`、`warnings` 和 `writer_modes`。批次中某个文件转换失败时，
其他文件仍可能写出。输出路径冲突则可能阻止整个批次写出。用 `report.failures` 查看失败项。

转换计划持有源数据的引用。复用时会检查相关字段，并对受影响的帧重新预检，包括只影响诊断信息的变化。
如果外部代码可能通过未追踪的数组视图修改数据，请在 `check_export` 时传入 `strict=True`，
分块读取相关数组并核对内容。原预检对象记录的是当时的诊断信息，当前结果请查看执行时返回的报告。
详见[修改数据后复用计划](../../guides/conversion.md#refresh)。

## 选帧与路径

- `frame=-1` 默认选择保留下来的末帧。文件和批次还接受 `"all"`、从零开始的索引或有序的索引序列。
  默认的 `embed_in_one_file=True` 在格式支持时合并写出多帧。设为 `False` 可逐帧输出。
- `format_transform` 默认使用 `write_to_disk=False`。如需写盘，预检时给帧或文件传入 `file_path`，
  给批次传入 `output_dir`，或在预检时指定 `write_to_disk=True`。预检时显式指定 `False`
  会跳过路径规划。只有执行时传入 `write_to_disk=True` 才会创建输出。
- 直接按格式名批量写出普通文件时，`output_dir` 必须已存在。CLI 会创建 `--output-dir`。
  没有指定目标时，磁盘输入通常写到源文件旁。自动命名只替换最后一个后缀，
  例如 `name.hash.log` 变为 `name.hash.xyz`。
- [VASP 输入目录](../formats/vaspinp.md)返回以成员文件名为键的 `FileBundle`。
  `file_path` 指定计算目录。多帧写出需设置 `embed_in_one_file=False`。
  更改目标路径、选帧或写出参数时需重新创建计划。

## 信息保留范围

XYZ 保存元素和位置。保存分子键可选择 SDF、SMILES 或 CML。若写出依赖推断的分子图，请核对键级。
POSCAR、XDATCAR 和 CP2K 输入不保存跨胞键。需保留周期拓扑时，请单独保存[周期结构](../periodic.md)。
保存科学字段和来源位置的方法见[序列化](serialization.md)，默认参数和错误处理见 [API 契约](../../developer/contracts/api.md)。
