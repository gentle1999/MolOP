# 常见问题

解压[上手示例包](../../assets/examples/quickstart.zip)，在包含 `jobs/` 的目录中复现下列问题。
排查时先设置 `n_jobs=1`，便于按顺序查看每份文件的诊断。

## `AutoParser` 返回空批次或漏掉文件

先检查通配符。`jobs/*.*` 只匹配带点的文件名，会漏掉 VASP 的 `OUTCAR`。
下面再加入一个不存在的路径，查看解析报告如何区分这两种情况。

```python
from pathlib import Path

from molop import AutoParser

partial = AutoParser("jobs/*.*", n_jobs=1)
report = AutoParser(["jobs/*", "missing.out"], n_jobs=1, return_report=True)
batch = report.batch
print(len(partial), len(batch), (batch - partial).file_names)
for item in report.failures:
    print(Path(item.file_path).name, item.status)
```

??? example "输出，不含日志"

    ```text
    7 8 ['OUTCAR']
    missing.out missing
    ```

通配符没有匹配的路径不会出现在报告中。直接指定的路径不存在时，状态为 `missing`。
文件存在但仍然失败时，[查看解析报告](parsing.md#outcomes)，检查文件是否为空、被截断或只是调度器日志。

## 扩展名与内容不一致

这 5 个 `.out` 分别来自不同程序。先查看自动识别结果，确认格式后再用 `parser_detection` 单独复查。

```python
outputs = batch.filter_value("format", ".out", n_jobs=1)
print([job.detected_format_id for job in outputs])
xtb = AutoParser("jobs/xtb_opt.out", parser_detection="xtbout", n_jobs=1)
print(xtb.file_names)
```

??? example "输出"

    ```text
    ['cp2kout', 'psi4out', 'pyscfout', 'orcaout', 'xtbout']
    ['xtb_opt.out']
    ```

[格式支持概览](../reference/format_support.md)列出了已注册的 ID 和扩展名。
显式指定格式会缩小候选范围，无法补全缺失的源文件内容。

## 结果字段是 `None`

两份 Gaussian 日志的末帧都含有坐标，只有铜配合物的末帧提供振动数据。

```python
for job in batch.filter_by_codec_id("g16log", n_jobs=1):
    print(job.filename, job[-1].vibrations is None)
```

??? example "是否缺少振动数据"

    ```text
    cu_ts.log False
    mn_complex_sp.log True
    ```

`None` 表示当前帧缺少该性质的结构化值。请核对计算任务、输出区段和所选帧。
`only_extract_structure=True` 会跳过许多计算结果。终止或收敛记录缺失时，`is_normal` 可能为 `None`。
单点计算即使成功，缺少优化记录时 `is_optimized` 也会返回 `False`。

## 写入输出目录失败

按格式名批量写出 XYZ 时，先创建目标目录。用不同的目录存放输入和输出，以免产生同名冲突。

```python
directory = Path("diagnostics")
directory.mkdir(parents=True, exist_ok=True)
outputs = batch.format_transform(
    "xyz", output_dir=directory, write_to_disk=True, n_jobs=1
)
print(len(outputs), (directory / "OUTCAR.xyz").is_file())
```

??? example "输出文件数和 VASP 结构是否已写出"

    ```text
    8 True
    ```

CLI 会按需创建 `--output-dir`。Python 中也可以把新目录传给 `batch.check_export`，
在[写盘时复用计划](conversion.md#reuse)。使用 `write_to_disk=False` 只在内存中预览。

## SDF、SMILES 或 CML 转换失败

预检时不会重建分子图。先检查转换报告，再访问 `frame.rdmol` 查看原帧的恢复结果。
以下用锰配合物演示成功时的状态。

```python
frame = batch["jobs/mn_complex_sp.log"][-1]
result = frame.format_transform("sdf", return_report=True)
print(result.status)
if result.failure:
    print(result.failure.message)
print(frame.rdmol is not None)
print(frame.topology_reconstruction_status)
```

??? example "输出"

    ```text
    rendered
    True
    succeeded
    ```

如果状态为 `failed` 或 `suspicious_fallback`，请[查看诊断](structure-recovery.md)，
核对电荷、多重度和几何。若聚合物延伸到相邻晶胞，还需查看[跨晶胞成键](structure-recovery.md#periodic)。

## 导入 RDKit 和 Open Babel 时发生原生崩溃

如果先导入 Open Babel，再导入 RDKit，可能触发原生 segmentation fault。使用 MolOP 时先导入
MolOP；如果代码需要直接导入两个原生库，请先加载 RDKit：

```python
import molop
from rdkit import Chem
from openbabel import pybel
```

MolOP 会在加载依赖 Open Babel 的模块前先初始化 RDKit。修改导入顺序后应重启 Python 进程；
第一次发生冲突后，无法在同一进程内修复原生库状态。

## 提交可复现问题

提供 MolOP 与 Python 版本、最小复现文件、完整命令或 Python 代码、`parser_detection`、
`n_jobs`、完整错误文本，以及预期字段对应的源文件行。在
[GitHub Issues](https://github.com/gentle1999/MolOP/issues) 提交。
