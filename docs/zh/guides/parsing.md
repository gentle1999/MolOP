# 解析文件

用 `AutoParser` 读取单个文件、glob 或混合路径列表。

如果只处理单个文件，不需要 batch 准备或 worker 调度，可使用 `AutoFileParser`：

```python
from molop import AutoFileParser

parsed_file = AutoFileParser("water_mp2.out")
print(parsed_file.filename, len(parsed_file), parsed_file.detected_format_id)
```

该接口会根据扩展名和源内容自动检测格式，返回值本身就是 file 级对象。

## 最短示例

```python
from molop import AutoParser

batch = AutoParser("water_mp2.out", n_jobs=1)
for parsed_file in batch:
    print(parsed_file.filename, len(parsed_file), parsed_file.detected_format_id)
```

返回的 `FileBatchModelDisk` 只包含成功解析且至少有一个 frame 的文件。
对共享样例，输出为：

??? example "输出"

    ```text
    water_mp2.out 1 orcaout
    ```

如果调用方已经持有源内容，可以直接使用内存入口，不需要创建临时文件：

```python
from molop import AutoBytesParser, AutoTextParser

xyz = "3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n"
parsed_text = AutoTextParser(xyz, parser_detection="xyz")
raw_bytes = xyz.encode("utf-8")
parsed_bytes = AutoBytesParser(raw_bytes, parser_detection="xyz")
```

`AutoMemoryParser` 同时接受文本和 bytes。传入其中的字符串始终按文本处理，不会当作路径；路径请使用
`AutoFileParser`。

## 输入方式

```python
one = AutoParser("calculation.log")
many = AutoParser("results/*.out")
mixed = AutoParser([
    "gaussian/*.log",
    "orca/job.out",
    "structures/*.xyz",
])
```

glob 由 MolOP 展开，不需要在 shell 中预先展开。输入会转成绝对路径、去重并排序。

用字符串或 `pathlib.Path` 可以查询单个文件，也可以用 `&` 取交集、用 `-` 取差集。
例如，`batch[::-1] - Path("results/skipped.log")` 会保留其余文件的倒序。
取交集和分组时，各组内的文件也会保留选定顺序。

## 选择 frame

```python
parsed_file = batch[0]
first = parsed_file[0]
final = parsed_file[-1]

print([(frame.frame_id, len(frame.atoms)) for frame in parsed_file])
```

??? example "输出"

    ```text
    [(0, 3)]
    ```

只关心最终结果且希望降低内存占用时：

```python
batch = AutoParser("results/*.log", only_last_frame=True)
```

设置 `only_last_frame=True` 时，MolOP 先识别文件格式，再保留最后一帧。这一帧的
`frame_id` 为 0。对于支持来源定位的格式，开启 `capture_source_evidence=True` 后，
可以用 `file_frame_index` 查看它在原文件中的序号，从 0 开始。
选择帧时可以使用 Python 或 NumPy 整数，传入布尔掩码会触发 `TypeError`。

`parsed_file.file_size` 返回原始字节数，释放文本后仍可查询。对于字符串或文本流，
MolOP 按所选编码计算字节数。MolOP 会自动识别 UTF-8 文件开头的字节顺序标记（BOM）。
文件大小和整份文件的哈希值包含 BOM，解码后的文本和帧范围从 BOM 之后开始。

## 一起读取日志和附加文件

默认只读指定文件。把 `sidecars=True` 传给 `AutoFileParser`、`AutoParser` 或
`iter_parse_outcomes`，就会在每份日志旁查找对应的附加文件。也可以把 `sidecars`
设为一个文件名、`Path` 或路径列表，明确选择要读的文件。相对路径以各自主文件所在的目录为准。

例如，同一目录里有 `water.out` 和 `water.hess` 时，可以把 Hessian 读到计算的最后一帧。

```python
from molop import AutoFileParser

job = AutoFileParser("water.out", sidecars=True)
calc = job.calculation
print([source.kind for source in calc.sources])
print([source.kind for source in calc.sources_for("hessian")])
print(calc.results.hessian.shape)
```

??? example "输出示例"

    ```text
    ['orcaout', 'orcahess']
    ['orcahess']
    (9, 9)
    ```

| 主文件 | 自动查找规则 |
| --- | --- |
| [Gaussian 日志](../reference/formats/g16log.md) | 选取一份同名波函数文件，依次优先使用 [FCHK](../reference/formats/g16fchk.md)（`.fchk`、`.fch`、`.fck`）、[Molden](../reference/formats/molden.md)、[WFN](../reference/formats/wfn.md)。 |
| [Q-Chem 日志](../reference/formats/qchemout.md) | 优先读取同名的 [Q-Chem FCHK](../reference/formats/qchemfchk.md)（`.fchk`、`.fch`、`.fck`）。找不到检查点时，依次查找 Molden、WFN。 |
| [Psi4 日志](../reference/formats/psi4out.md) | 优先读取同名的 [Psi4 FCHK](../reference/formats/psi4fchk.md)（`.fchk`、`.fch`、`.fck`）。找不到检查点时，依次查找 Molden、WFN。 |
| [PySCF 日志](../reference/formats/pyscfout.md) | 优先读取同名的 Molden 文件，其次是 WFN。还可同时读取同名的 Cube 文件。 |
| [ORCA 日志](../reference/formats/orcaout.md) | 分别查找同名的 [`.hess`](../reference/formats/orcahess.md) 和 [`.engrad`](../reference/formats/engrad.md)。波函数依次优先使用 [`orca_2json` 的分子导出](../reference/formats/orcajson.md)、Molden、WFN。 |
| [xTB 和 g-xTB 日志](../reference/formats/xtbaux.md) | 按任务和 `--namespace` 查找文件，例如 `hessian`、`vibspectrum`、`g98.out` 和 `molden.input`。一份日志拼接多次运行时，加上 `only_last_frame=True`。 |

以上日志还可各配一份同名的 [Cube 网格](../reference/formats/cube.md)，扩展名为 `.cube` 或 `.cub`。
xTB 设置了 `--namespace` 时，按该名称查找。文件名不同时可传 `sidecars="density.cube"`。
读取后用 `job[-1].grid` 访问采样值。

多个任务共用目录时，建议显式选择文件，例如 `sidecars="job.fchk"` 或
`sidecars=["water.hess", "water.molden.input"]`。显式选择会关闭自动查找。
`AutoMemoryParser` 只读取传入的内容。命令行对应的选项是 `--sidecars` 和可重复的 `--sidecar PATH`。

附加文件只补充最后一帧。读取器核对双方都提供的原子顺序、坐标和计算结果，发现冲突会报告文件名和原因。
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
orca = AutoParser("job.out", parser_detection="orcaout")
xtb = AutoParser("xtb.out", parser_detection="xtbout")
fchk = AutoParser("molecule.fchk", parser_detection="g16fchk")
```

可用格式 ID 见[格式支持概览](../reference/format_support.md)。

## 并行与结构优先

```python
batch = AutoParser("results/*")

structures = AutoParser(
    "results/*.log",
    n_jobs=-1,
    only_extract_structure=True,
)
```

`AutoParser` 和所有 batch 操作默认使用 `n_jobs=-1`。MolOP 会将它解析为当前进程可用 CPU 与
全局 `molopconfig.max_jobs` 上限中较小的值。默认 `max_jobs=None` 时，会跟随系统能够暴露的
调度器/容器配额和 CPU affinity；需要进程级上限时设置正整数。传入正整数 `n_jobs` 可指定
worker 数量；小批量或排查问题时使用 `n_jobs=1`。CLI 的 parse 和操作命令也都独立默认使用
`-1`。

文件解析本身不使用 MolGR 安全上限：`AutoParser` 仍使用完整的 `effective_max_jobs`。只有进入
MolGR 的分子图相关操作才使用更严格的可用 CPU 三分之二上限。

`only_extract_structure=True` 会跳过非结构结果，不适合提取能量或热化学。

## 发现失败文件

```python
from pathlib import Path
from molop import AutoParser

inputs = sorted(Path("results").glob("*.out"))
batch = AutoParser(inputs, n_jobs=1)
parsed = {Path(path).resolve() for path in batch.file_paths}
failed = [path for path in inputs if path.resolve() not in parsed]

for path in failed:
    print("未加入 batch:", path)
```

全部成功时没有输出；失败时每个遗漏路径一行，例如：

??? example "存在遗漏文件时的输出"

    ```text
    未加入 batch: results/truncated.out
    ```

不存在、格式不支持或没有可用 frame 的文件不会进入 batch，并会写入 MolOP 日志。排查时先用
`n_jobs=1`，再按[常见问题](troubleshooting.md)检查扩展名、编码和格式 ID。

## 深入了解

- [读取计算结果](results.md)
- [批量汇总](batch.md)
- [格式支持概览](../reference/format_support.md)
- [Source evidence 与序列化](../developer/contracts/api.md)
