# 解析文件

解压[上手示例包](../../assets/examples/quickstart.zip)，在包含 `jobs/` 和 `extras/` 的目录启动 Python。
`jobs/` 中有两份 Gaussian 日志、五份来自不同程序的 `.out` 和一份没有扩展名的 `OUTCAR`。

## 解析整个目录

```python
from molop import AutoParser

batch = AutoParser("jobs/*", n_jobs=1)
for job in batch:
    print(job.filename, job.detected_format_id, len(job))
```

??? example "文件名、识别格式和帧数"

    ```text
    OUTCAR vaspout 2
    cp2k_water.out cp2kout 1
    cu_ts.log g16log 13
    mn_complex_sp.log g16log 1
    psi4_water.out psi4out 6
    pyscf_water.out pyscfout 7
    water_mp2.out orcaout 1
    xtb_opt.out xtbout 1
    ```

`AutoParser` 返回的 `FileBatchModelDisk` 仅包含成功解析且至少有一帧的文件。
`"jobs/*"` 能匹配 `OUTCAR`，`"jobs/*.*"` 会漏掉它。

## 路径、通配符与内存输入

多个输入可以一起传入。`xtb_opt.out` 同时匹配前两项，MolOP 按绝对路径排序并去重。

```python
from pathlib import Path

subset = AutoParser(["jobs/xtb_opt.out", "jobs/*.out", Path("jobs/OUTCAR")], n_jobs=1)
print(len(subset), subset.file_names.count("xtb_opt.out"))
```

??? example "文件数和 xTB 文件出现的次数"

    ```text
    6 1
    ```

按路径查询已解析的文件时可以用字符串或 `Path`。批次支持交集 `&` 和差集 `-`，
会保留左侧批次的文件顺序。例如 `batch[::-1] - Path("jobs/OUTCAR")` 会将其余文件按倒序排列。
单独读取一份文件时，`AutoFileParser` 直接返回文件对象。已知内容时可以用文本或字节入口。

```python
from molop import AutoBytesParser, AutoFileParser, AutoTextParser

path = Path("jobs/xtb_opt.out")
disk = AutoFileParser(path)
text = AutoTextParser(path.read_text(encoding="utf-8"), parser_detection="xtbout")
raw = AutoBytesParser(path.read_bytes(), parser_detection="xtbout")
print([len(job[-1].atoms) for job in (disk, text, raw)])
```

??? example "三种入口读取的原子数"

    ```text
    [13, 13, 13]
    ```

`AutoMemoryParser` 同时接受文本和 bytes，字符串始终按内容处理。读取路径请用磁盘入口。

## 选择帧

```python
job = batch["jobs/cu_ts.log"]
print(len(job), job[0].frame_id, job[-1].frame_id)

finals = AutoParser("jobs/*", only_last_frame=True, n_jobs=1)
print(len(finals), sum(len(item) for item in finals))
```

??? example "铜配合物的总帧数与首末帧编号，以及只保留末帧后的文件数与帧数"

    ```text
    13 0 12
    8 8
    ```

设置 `only_last_frame=True` 时，MolOP 先识别文件格式，再保留最后一帧。这一帧的
`frame_id` 为 0。对于支持来源定位的格式，开启 `capture_source_evidence=True` 后，
可以用 `file_frame_index` 查看它在原文件中的序号，从 0 开始。
选择帧时可以使用 Python 或 NumPy 整数，传入布尔掩码会触发 `TypeError`。

`job.file_size` 返回原始字节数，释放文本后仍可查询。对于字符串或文本流，
MolOP 按所选编码计算字节数。MolOP 会自动识别 UTF-8 文件开头的字节顺序标记（BOM）。
文件大小和整份文件的哈希值包含 BOM，解码后的文本和帧范围从 BOM 之后开始。

## 一起读取日志和附加文件 {#sidecars}

默认只读指定文件。把 `sidecars=True` 传给 `AutoFileParser`、`AutoParser` 或
`iter_parse_outcomes`，就会在每份日志旁查找对应的附加文件。也可以把 `sidecars`
设为一个文件名、`Path` 或路径列表，明确选择要读的文件。相对路径以各自主文件所在的目录为准。

示例包中的 `extras/geo.out` 是 CP2K 优化日志，`extras/geo-pos-1.xyz` 记录对应的坐标。
开启自动查找后，可以按字段查询来源。

```python
pair = AutoFileParser("extras/geo.out", sidecars=True)
calc = pair.calculation
print([source.kind for source in calc.sources])
print([source.kind for source in calc.sources_for("coords")])
print([(frame.frame_id, len(frame.atoms)) for frame in pair])
```

??? example "来源、帧号与原子数"

    ```text
    ['cp2kout', 'cp2k_positions']
    ['cp2k_positions']
    [(0, 3), (1, 3), (2, 3)]
    ```

| 主文件 | 自动查找规则 |
| --- | --- |
| [Gaussian 日志](../reference/formats/g16log.md) | 选取一份同名波函数文件，依次优先使用 [FCHK](../reference/formats/g16fchk.md)（`.fchk`、`.fch`、`.fck`）、[Molden](../reference/formats/molden.md)、[WFN](../reference/formats/wfn.md)。 |
| [Q-Chem 日志](../reference/formats/qchemout.md) | 优先读取同名的 [Q-Chem FCHK](../reference/formats/qchemfchk.md)（`.fchk`、`.fch`、`.fck`）。找不到检查点时，依次查找 Molden、WFN。 |
| [Psi4 日志](../reference/formats/psi4out.md) | 优先读取同名的 [Psi4 FCHK](../reference/formats/psi4fchk.md)（`.fchk`、`.fch`、`.fck`）。找不到检查点时，依次查找 Molden、WFN。 |
| [PySCF 日志](../reference/formats/pyscfout.md) | 优先读取同名的 Molden 文件，其次是 WFN。还可同时读取同名的 Cube 文件。 |
| [ORCA 日志](../reference/formats/orcaout.md) | 分别查找同名的 [`.hess`](../reference/formats/orcahess.md) 和 [`.engrad`](../reference/formats/engrad.md)。波函数依次优先使用 [`orca_2json` 的分子导出](../reference/formats/orcajson.md)、Molden、WFN。 |
| [xTB 和 g-xTB 日志](../reference/formats/xtbaux.md) | 按任务和 `--namespace` 查找文件，例如 `hessian`、`vibspectrum`、`g98.out` 和 `molden.input`。一份日志拼接多次运行时，加上 `only_last_frame=True`。 |
| [CP2K Quickstep 日志](../reference/formats/cp2kout.md) | 读取 `PROJECT-pos-1.xyz`，按步号、能量与原子顺序匹配连续的力计算步骤。`PROJECT` 取自日志中的项目名。 |

Gaussian、Q-Chem、Psi4、PySCF、ORCA、xTB 和 g-xTB 日志还可各配一份同名的 [Cube 网格](../reference/formats/cube.md)，扩展名为 `.cube` 或 `.cub`。
xTB 设置了 `--namespace` 时，按该名称查找。文件名不同时可传 `sidecars="density.cube"`。
读取后用 `job[-1].grid` 访问采样值。

多个任务共用目录时，建议显式选择文件，例如 `sidecars="job.fchk"` 或
`sidecars=["water.hess", "water.molden.input"]`。显式选择会关闭自动查找。
`AutoMemoryParser` 只读取传入的内容。命令行对应的选项是 `--sidecars` 和可重复的 `--sidecar PATH`。

CP2K 的位置轨迹为每个匹配的帧提供坐标。可用 `sidecars="geo-pos-2.xyz"` 指定其他轨迹。
其他读取器将附加文件的数据补充到最后一帧。读取器核对双方都提供的原子顺序、坐标和计算结果，发现冲突会报告文件名和原因。
`capture_source_evidence=True` 同时记录每份附加文件的 SHA-256，主文件的哈希值和原文位置仍只对应主文件。
`only_extract_structure=True` 跳过性质文件。xTB 主输出缺少坐标时仍可从附加文件补齐几何。

常用选项都能直接传给解析函数，例如 `source_decode_errors="surrogateescape"`。
需要在多次调用中复用同一组设置时，可构造 `ParseOptions` 并传给 `parse_options`。

## 按计算查看结果和来源

`job.calculation` 直接引用已解析的帧，查询时不会重读文件或复制矩阵。
`calc.input` 给出首阶段保留的计算设置，`calc.stages` 按原文件顺序列出各阶段，
`calc.frames` 包含保留的帧。最后一个阶段没有可用帧时，`calc.results` 为 `None`。
多阶段任务可逐个查看 `stage.input` 和 `stage.results`。

用 `calc.sources_for("wavefunction.coefficients")` 查询轨道系数的来源，
或用 `calc.sources_for("vibrations.frequencies", frame=0)` 指定帧。
返回值只包含提供该项数据的文件。字段缺失时返回空元组。
仅用于核对的项目列在各来源的 `checked_fields` 中。

如果同一批输入包含日志和附加文件，`batch.calculations` 把日志实际读取的附加文件归入相应计算。
仅文件主名相同的独立任务各自保留。原始 `batch` 仍按文件索引。

## 自动与显式格式检测

默认 `parser_detection="auto"` 根据扩展名选择候选 reader，并用内容探测排除不匹配项。
扩展名和格式 ID 均不区分大小写。若显式指定了未知 ID，解析器会报告不支持该格式，
不会再按扩展名自动选择。扩展名含义不明确时，可以指定格式 ID。

```python
gaussian = AutoParser("jobs/*.log", parser_detection="g16log", n_jobs=1)
print(gaussian.file_names)
```

??? example "已知两份日志均来自 Gaussian"

    ```text
    ['cu_ts.log', 'mn_complex_sp.log']
    ```

可用格式 ID 见[格式支持概览](../reference/format_support.md)。

## 并行与结构优先

```python
structures = AutoParser("jobs/*", n_jobs=2, only_extract_structure=True)
print(len(structures), len(structures["jobs/cu_ts.log"][-1].atoms))
```

??? example "文件数与铜配合物的原子数"

    ```text
    8 46
    ```

`AutoParser` 和所有 batch 操作默认使用 `n_jobs=-1`。MolOP 会将它解析为当前进程可用 CPU 与
全局 `molopconfig.max_jobs` 上限中较小的值。默认 `max_jobs=None` 时，会跟随系统能够暴露的
调度器/容器配额和 CPU affinity；需要进程级上限时设置正整数。传入正整数 `n_jobs` 可指定
worker 数量；小批量或排查问题时使用 `n_jobs=1`。CLI 的 parse 和操作命令也都独立默认使用
`-1`。

文件解析使用完整的 `effective_max_jobs` 上限。可能调用 MolGR 的操作还需遵守额外的
CPU 上限，详见[批量并行](batch.md#parallel)。

`only_extract_structure=True` 会跳过非结构结果，不适合提取能量或热化学。

## 发现失败文件 {#outcomes}

下面把整个批次和一个故意缺失的路径一起交给 `AutoParser`。
`report.batch` 保留 8 份成功解析的文件，失败记录指出缺失的路径。

```python
report = AutoParser(["jobs/*", "missing.out"], return_report=True, n_jobs=1)
print(len(report.outcomes), len(report.batch))
for item in report.failures:
    print(Path(item.file_path).name, item.status)
```

??? example "输出，省略日志"

    ```text
    9 8
    missing.out missing
    ```

每个展开并去重后的路径对应一项结果。没有匹配的 glob 不产生结果。
查看 `report.failures`，有失败详情时可读取 `item.failure.message`。
命令行可用 `molop parse "jobs/*" --report`。

若无需保留整个批次，可用 `from molop import iter_parse_outcomes` 导入流式解析入口。
迭代器保留重复路径。并行执行时结果可能乱序，可用 `item.input_index` 对应输入位置。
设置 `fail_fast=True` 后，遇到第一项失败结果就抛出 `BatchParseError`。
其他排查方法见[常见问题](troubleshooting.md)。

## 深入了解

- [读取计算结果](results.md)
- [批量汇总](batch.md)
- [格式支持概览](../reference/format_support.md)
- [来源证据与序列化](../reference/behavior/serialization.md)
