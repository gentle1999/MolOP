# 格式转换与导出

把选定 frame 渲染为文本，或批量写成结构文件和下一步计算输入。

## 先预览，不写盘

```python
from molop import AutoParser

batch = AutoParser("water_mp2.out", n_jobs=1)
rendered = batch.format_transform("xyz", frame=-1, write_to_disk=False)
print(rendered[batch[0].file_path])
```

??? example "输出"

    ```text
    3
    comment charge 0 multiplicity 1
    O               1.7849140000      1.2624220000      0.5119850000
    H               2.6482370000      1.0729290000      0.1316310000
    H               1.1831680000      1.2568160000     -0.2388350000
    ```

返回值是 `{源文件绝对路径: 渲染结果}`。`write_to_disk=False` 时不会创建文件。

## 检查缺项和信息损失

示例中的 ORCA 日志有坐标，可以生成 XYZ。写出 WFN 还需要基组、轨道系数和占据数。

```python
check = batch.check_export("wfn")
for item in check.failures:
    print(", ".join(item.missing))

report = batch.format_transform("xyz", return_report=True)
print(report.outcomes[0].status, len(report.outputs))
```

??? example "输出"

    ```text
    wavefunction.basis, wavefunction.coefficients, wavefunction.occupations
    rendered 1
    ```

- 只需要诊断时，用 `check_export`。它调用目标格式的写出器，随即丢弃文本，不创建文件或目录。
  传入 `file_path`、`output_dir` 或 `write_to_disk=True` 还会检查计划路径是否冲突。
- 需要转换结果时，直接传 `return_report=True`，一次渲染就能得到文本和诊断。
  单帧和单文件返回一个结果，文本在 `item.value`。批量报告的 `outputs` 只包含成功的转换。
- `item.failure.hint` 可提示如何补齐缺项，例如用 `sidecars=True` 读取匹配的附加文件。
  `item.warnings` 中的 `fields` 列出已知会丢失或用零占位的数据。警告不影响 `item.ok`。

## 批量写盘

```python
from pathlib import Path

Path("structures").mkdir(exist_ok=True)
batch.format_transform(
    "xyz",
    output_dir="structures",
    frame=-1,
    write_to_disk=True,
)
```

??? example "生成文件"

    ```text
    structures/
      water_mp2.xyz
    ```

`output_dir` 必须已经存在。输出名称保留文件主名并替换最后一个后缀。
如果输出会覆盖输入文件，或多个输出指向同一文件，MolOP 会在写入前抛出
`FileExistsError`。同格式转换时请指定其他目录。来自不同目录的同名文件应分批写到不同目录。
已有的其他目标文件仍可能被替换。

## 选择 frame

列表中的顺序就是输出顺序。例如，`frame=[-1, 0]` 先写末帧，再写首帧。
单独写文件时，文件名使用原帧编号。合并写入时可重复选择同一帧。
转换为多任务输入时，GJF 使用 `--Link1--` 分隔任务，ORCA 使用 `$new_job`。

```python
final_only = batch.format_transform("xyz", frame=-1)
all_in_one = batch.format_transform("xyz", frame="all", embed_in_one_file=True)
one_per_frame = batch.format_transform("xyz", frame="all", embed_in_one_file=False)
print(len(final_only), len(all_in_one), len(one_per_frame))
```

??? example "输出"

    ```text
    1 1 1
    ```

`embed_in_one_file=False` 返回字符串列表；写盘时生成带 frame 标识的多个文件，具体命名由
writer 决定。写入第一份文件前，MolOP 会检查同一来源的全部所选帧，确认输出非空且
可以编码。合并写出 SMILES 或 SDF 时，若有帧无法得到可用的分子图，整份输出会失败。
要检查各帧结果，可设置 `embed_in_one_file=False` 和 `write_to_disk=False`。
返回列表会在分子图缺失的帧位置保留空字符串。

## 可用目标

| 格式 ID | 典型用途 | 主要信息层级 |
| --- | --- | --- |
| `xyz` | 坐标交换、可视化 | 元素、坐标、电荷/多重度注释 |
| `sdf` | 分子图和属性交换 | 原子、键、坐标 |
| `smi` | SMILES 数据集 | 分子图，不保留 3D 坐标 |
| `gjf` | Gaussian 下一步输入 | 坐标、charge/multiplicity、route/link0 |
| `orcainp` | ORCA 下一步输入 | 坐标、关键词、资源和 `%block` |
| `qcheminp` | Q-Chem 下一步输入 | 坐标、`rem` 关键词和 `sections` 附加段 |
| `psi4inp` | Psi4 下一步输入 | 坐标、`options` 设置和 Psithon 调用 |
| [`molden`](../reference/formats/molden.md) | 轨道可视化 | 坐标、高斯基组、轨道系数、自旋和占据数 |
| [`wfn`](../reference/formats/wfn.md) | 波函数分析 | 笛卡尔高斯原函数和展开后的轨道系数 |
| [`cube`](../reference/formats/cube.md) | 实空间网格 | 几何、网格向量、单通道或多通道采样值 |
| `cml` | XML 化学结构交换 | 分子图和坐标 |
| `fakeg` | Gaussian-like 文本 | 用于兼容性展示，不是 Gaussian 原始输出 |

精确 reader/writer 状态见[格式支持概览](../reference/format_support.md)。

## 导出波函数

有完整基组、轨道系数和占据数时，用 `frame.format_transform("molden")` 或
`frame.format_transform("wfn")` 获取文本。默认保留已读入的全部轨道。
一个文件只能保存一个波函数。一次导出多帧时，传入 `frame="all", embed_in_one_file=False`。
写盘时会保护主文件和已读取的附加文件。输出与输入重名时，请用 `file_path` 或批量参数 `output_dir` 指定其他路径。

```bash
molop parse ion.fchk format-transform --format wfn --occupied-only --output-dir orbitals
```

??? example "生成文件"

    ```text
    orbitals/ion.wfn
    ```

## 生成下一步输入

同一组坐标可以写成 Gaussian、ORCA、[Q-Chem](../reference/formats/qcheminp.md) 或
[Psi4](../reference/formats/psi4inp.md) 输入。同时指定 `method` 和 `basis_set` 新建计算，`task` 默认为 `sp`。

```python
from molop import AutoMemoryParser

frame = AutoMemoryParser("2\nhydrogen\nH 0 0 0\nH 0 0 0.74\n")[0]
for target in ("gjf", "orcainp", "qcheminp", "psi4inp"):
    text = frame.format_transform(target, method="HF", basis_set="def2-SVP", task="opt+freq")
    jobs = AutoMemoryParser(text)
    print(target, [t.task_type for f in jobs for t in f.task_requests])
```

??? example "写出后读回的任务"

    ```text
    gjf ['opt', 'freq']
    orcainp ['opt', 'freq']
    qcheminp ['opt', 'freq']
    psi4inp ['opt', 'freq']
    ```

| `task` | Gaussian | ORCA | Q-Chem | Psi4 |
| --- | --- | --- | --- | --- |
| `sp` | `SP` | `SP` | `SP` | `energy` |
| `gradient` | `Force` | `EnGrad` | `FORCE` | `gradient` |
| `opt` | `Opt` | `Opt` | `OPT` | `optimize` |
| `freq` | `Freq` | `Freq` | `FREQ` | `frequency` |
| `opt+freq` | `Opt Freq` | `Opt Freq` | `OPT` → `@@@` → `FREQ` | `optimize` → `frequency` |

Gaussian 和 ORCA 的 `B3LYP` 默认定义有差别。若希望 ORCA 使用 Gaussian 的定义，请指定
[`B3LYP/G`](https://www.faccts.de/docs/orca/6.1/manual/contents/modelchemistries/DensityFunctionalTheory.html)。
直接指定 `B3LYP` 会采用目标程序的默认值，`check_export` 会给出 `method_variant` 提示。

通用设置还支持 `HF`、`RHF`、`UHF`、`BLYP`、`BP86`、`PBE`、`PBE0`、`M06`、`M06-2X` 和 `MP2`。
基组可选 `STO-3G`、`3-21G`、常用的 `6-31G` 和 `6-311G` 变体、`def2-SVP` 到 `def2-QZVPP`、
`cc-pV[D,T,Q]Z` 及对应的 `aug-` 基组。MolOP 转换输入语法。实际可用的方法、导数和元素范围由计算程序决定。

新任务沿用几何、电荷和自旋多重度，后两项可用 `charge` 和 `multiplicity` 覆盖。
原任务的关键词、检查点、资源、溶剂模型和约束等设置需要重新指定。
使用原生语法时，Gaussian 的 `route_section` 和 ORCA 的 `keywords` 会替代通用设置。
Q-Chem 可以通过 `rem` 和 `sections` 添加额外设置，Psi4 可以通过 `options` 设置选项。
读取多任务输入后，用 `frame="all"` 写出完整任务链。跨程序转换遇到无法保留的虚原子、幽灵原子、
点电荷或原子级设置时，`check_export()` 会提示你在目标程序的输入中显式指定几何。

```python
from pathlib import Path

Path("gaussian_inputs").mkdir(exist_ok=True)
batch.format_transform(
    "gjf",
    output_dir="gaussian_inputs",
    write_to_disk=True,
    route_section="#p B3LYP/6-31G(d) opt",
    link0_commands={"nprocshared": "8"},
)
```

```python
Path("orca_inputs").mkdir(exist_ok=True)
batch.format_transform(
    "orcainp",
    output_dir="orca_inputs",
    write_to_disk=True,
    keywords="B3LYP def2-SVP Opt",
    maxcore=2000,
)
print("gaussian_inputs/water_mp2.gjf")
print("orca_inputs/water_mp2.inp")
```

??? example "生成文件"

    ```text
    gaussian_inputs/water_mp2.gjf
    orca_inputs/water_mp2.inp
    ```

writer 特定参数会随格式变化；CLI 可通过补全或格式页面查看。

## CLI

```bash
mkdir -p structures
molop -q parse "results/*.out" \
  format-transform --format xyz --output-dir structures --frame -1
```

??? example "生成文件"

    ```text
    structures/water_mp2.xyz
    ```

## 信息边界

XYZ 和 SMILES 无法承载完整能量、热化学、振动或 NMR 容器。SDF 可嵌入部分逐原子 QM 属性，
但普通 `format_transform("sdf")` 不等于无损序列化全部计算结果。需要完整数据交换时使用模型
序列化契约，而不是结构格式。

## 下一步

- [导出结构和下一步输入](../tutorials/export-inputs.md)
- [结构恢复](structure-recovery.md)
- [精确转换行为](../reference/behavior/transforms.md)
