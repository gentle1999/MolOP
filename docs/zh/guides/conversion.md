# 格式转换与导出

解压[上手示例包](../../assets/examples/quickstart.zip)，在包含 `jobs/` 的目录运行下列示例。
先把 8 个任务的末帧导出为 XYZ，再检查其中哪些可以直接写成 POSCAR。

每种写出器都检查所选帧的数据和调用时传入的参数。相同格式的两个文件所能写出的内容也可能不同。

先在[格式转换能力矩阵](../reference/conversion_matrix.md)中选择输出格式和写出方式，查看必需字段、可选字段及转换时可传入的参数。

## 先预览，不写盘

```python
from pathlib import Path

from molop import AutoMemoryParser, AutoParser

batch = AutoParser("jobs/*", n_jobs=1)
rendered = batch.format_transform("xyz", frame=-1, write_to_disk=False, n_jobs=1)
xtb_path = batch["jobs/xtb_opt.out"].file_path
print(len(rendered))
print(rendered[xtb_path].splitlines()[:2])
```

??? example "输出"

    ```text
    8
    ['13', 'comment charge 0 multiplicity 2']
    ```

批量转换返回以源文件绝对路径为键的字典。单帧或单文件直接返回渲染结果。
例如，XYZ 返回文本，VASP 输入目录返回按文件名索引的 `FileBundle`，
其中文本文件保存为 `str`，可选的 POTCAR 保存为 `bytes`。`write_to_disk=False` 时不会创建文件。
在 Python 中，`write_to_disk`、`embed_in_one_file`、`return_report` 和轨道写出的
`occupied_only` 都接受布尔值。传入字符串 `"False"` 会报错。

## 检查缺项和信息损失

POSCAR 需要晶胞。对整批文件调用 `check_export`，分别查看通过预检的文件和第一份失败记录。

```python
poscar = batch.check_export("poscar", n_jobs=1)
print(len(poscar.outcomes), len(poscar.failures))
print([Path(item.file_path).name for item in poscar.outcomes if item.ok])
print(poscar.failures[0].missing)
```

??? example "输出"

    ```text
    8 6
    ['OUTCAR', 'cp2k_water.out']
    ('cell',)
    ```

VASP 和 CP2K 的末帧都有晶胞。其他 6 份文件仍然可以写出 XYZ。
换成 WFN 时，写出器检查的是基组、轨道系数和占据数。单有轨道能级无法恢复波函数。

- 只想知道输入是否齐全时，用 `check_export`。它检查字段和参数，生成转换计划。
  这一步不会重建分子图、采样波函数、渲染文本或创建文件。
  传入 `file_path`、`output_dir` 或 `write_to_disk=True` 还会检查路径冲突、
  已有目标文件的类型和写权限，以及临时文件所在目录的访问权限。
- 需要转换结果时，直接传 `return_report=True`，一次渲染就能得到文本和诊断。
  单帧和单文件的渲染结果在 `item.value`。批量报告的 `outputs` 只包含成功的转换。
- `item.failure.hint` 可提示如何补齐缺项，例如用 `sidecars=True` 读取匹配的附加文件。
  `item.warnings` 中的 `fields` 列出已知会丢失或用零占位的数据。警告不影响 `item.ok`。

按输出目的判断缺项是否可以补齐。下表中的字段来自 `item.missing`。

| 缺项 | 排查和处理 |
| --- | --- |
| `atoms`、`coords` | 日志可能只打印元素表或外部文件名。确认几何属于同一次计算后，用 `AutoFileParser(path, sidecars=True)` 读取。 |
| `graph` | 查看 `item.failure.hint` 和 `frame.topology_reconstruction_diagnostics`。检查坐标、电荷、自旋以及一个晶胞是否包含完整分子。 |
| `cell`、`pbc` | POSCAR 和 XDATCAR 需要三条晶格矢量。可传入已知的 `cell=PeriodicCell(...)`。生成 CP2K Quickstep 孤立分子输入时，可指定计算盒子和 `pbc=(False, False, False)`。 |
| `wavefunction.*` | 写轨道需要基组、系数和占据数。只有能级时，可以读取配套波函数文件。若只需几何，用 `format_transform("molden", structure_only=True)`。 |
| `incar`、`kpoints` | 生成 VASP 输入目录可传 `incar=` 和 `kpoints=`。若 INCAR 已设置 `KSPACING`，则省略 `kpoints=`。 |
| `grid` | 默认写出需要网格原点、步进向量和采样值。可传 `grid=ScalarGrid(...)`。有高斯基组、系数和占据数时，可用 `field="electron_density"` [计算密度网格](../reference/formats/cube.md#sampling)。 |

## 预检、预览与写盘 {#reuse}

可以直接调用 `batch.format_transform("xyz")`。MolOP 会先按当前帧和参数做一次预检，通过后立即转换。
如果需要先查看缺项、决定是否执行，或者想把预览结果写盘，再显式调用 `check_export`。

`check.ok` 表示已满足写出器能提前检查的条件。成图失败、采样溢出等问题要等到执行时才能发现。
下面先预检整批输入，再在内存中生成 XYZ。所有文件都生成成功后，才将结果写入 `converted-xyz`。

```python
check = batch.check_export("xyz", output_dir="converted-xyz", frame=-1, n_jobs=1)
preview = batch.format_transform(check, return_report=True) if check.ok else check
if preview.ok:
    report = batch.format_transform(check, write_to_disk=True, return_report=True)
    print(report.outcomes[0].status, len(report.outputs))
else:
    for item in preview.failures:
        print(item.file_path, item.failure.message)
```

??? example "写盘状态和文件数"

    ```text
    written 8
    ```

目录中会有 `converted-xyz/OUTCAR.xyz`、`converted-xyz/xtb_opt.xyz` 等 8 个文件。

单帧和单文件也可以这样用，预检时把 `output_dir` 换成 `file_path`。
把**原始检查报告**传回同一对象，首次调用 `format_transform(check)` 才会计算和渲染。
输入没变时，预览后再写盘会复用已有结果，省去重复校验、成图和网格采样。
可以省去预览，直接调用 `format_transform(check, write_to_disk=True)`。

批量处理大网格或长轨迹时，`check` 会引用写出所需的原数据，并在执行后缓存渲染结果。
即使已写盘，`preview` 和 `report` 也会保留输出内容。如果只需要成功数或输出路径，
可以把每批的处理放进一个函数，只返回这些信息，避免在下一批继续持有上一批的对象。
若只需逐个处理文件，可用[流式解析](parsing.md#outcomes)减少同时保留的输入。

写盘前仍会核对文件系统。若检查后目标文件被创建、修改或替换，写盘会失败。
直接按格式名批量写出 XYZ 时，`output_dir` 必须已经存在。输出名称保留文件主名并替换最后一个后缀。
如果输出会覆盖输入文件，或多个输出指向同一文件，MolOP 会在写入前抛出
`FileExistsError`。同格式转换时请指定其他目录。来自不同目录的同名文件应分批写到不同目录。
已有的其他目标文件仍可能被替换。

## 修改数据后复用计划 {#refresh}

转换计划保留原始数据的引用。默认情况下，MolOP 追踪可能影响输出内容或诊断信息的字段。以量化计算结果写出普通 XYZ 为例，
下表中的修改都发生在两次调用 `format_transform(check)` 之间。

| 对同一帧的修改 | 再次执行 XYZ 计划时的行为 |
| --- | --- |
| 改变计算方法 `method` | 复用原结果。XYZ 只需要几何和相关的注释信息。 |
| 替换已有的 `forces` 数组 | 复用原结果。提示仍然是 XYZ 不保留受力，数组中的数值无关。 |
| 把已有的 `forces` 设为 `None` | 重新预检，去掉关于受力的提示。写出的文本可以相同。 |
| 修改 `coords` 中的坐标 | 重新预检并生成新的坐标文本。 |

批量转换只重新预检依赖发生变化的选中帧。合并文件时，写出器还会核对各帧能否放在一起。
两种检查模式使用相同的字段范围。即使启用严格模式，XYZ 也不会扫描受力或轨道系数数组。

如果其他代码会通过 `np.asarray` 得到的共享视图修改数组，请在**创建计划时**传 `strict=True`。
下例读回刚才预览的 xTB 结构，再通过共享视图修改第一个原子的横坐标。第二次预览会读到新值。

```python
import numpy as np

frame = AutoMemoryParser(rendered[xtb_path])[0]
strict_plan = frame.check_export("xyz", strict=True)
before = frame.format_transform(strict_plan)
np.asarray(frame.coords.m)[0, 0] += 2.0
after = frame.format_transform(strict_plan, return_report=True)
print(after.status, before != after.value)
```

??? example "输出"

    ```text
    rendered True
    ```

原报告 `strict_plan.ok` 记录首次预检结果。要判断修改后的数据能否写出，
请查看 `after.ok` 和 `after.failure`。预检失败时，修复数据后可继续使用原计划。
若要另选帧、更换目标路径或改传其他参数，请新建计划。
两种检查方式的开销见 [`check_export` 的接口说明](../developer/contracts/api.md#check_export)。

## 选择 frame

列表中的顺序就是输出顺序。例如，`frame=[-1, 0]` 先写末帧，再写首帧。
单独写文件时，文件名使用原帧编号。合并写入时可重复选择同一帧。
转换为多任务输入时，GJF 使用 `--Link1--` 分隔任务，ORCA 使用 `$new_job`。

```python
final_only = batch.format_transform("xyz", frame=-1, n_jobs=1)
all_in_one = batch.format_transform("xyz", frame="all", n_jobs=1)
one_per_frame = batch.format_transform(
    "xyz", frame="all", embed_in_one_file=False, n_jobs=1
)
ts_path = batch["jobs/cu_ts.log"].file_path
print(len(AutoMemoryParser(final_only[ts_path])))
print(len(AutoMemoryParser(all_in_one[ts_path])))
print(len(one_per_frame[ts_path]))
```

??? example "输出"

    ```text
    1
    13
    13
    ```

`cu_ts.log` 的末帧单独写成一份结构。选择全部帧时，默认得到一份含 13 帧的 XYZ 轨迹，也可以拆成 13 份文本。

设置 `embed_in_one_file=False` 后，每个源文件对应一组文本或文件集合。
批量返回值仍是字典，例如 `one_per_frame[batch[0].file_path]` 是第一个源文件的结果列表。
写盘时为每个所选帧生成独立输出。写入第一份文件前，MolOP 会检查同一来源的全部所选帧，确认输出非空且
可以编码。合并写出 SMILES 或 SDF 时，若有帧无法得到可用的分子图，整份输出会失败。
要检查各帧结果，可设置 `embed_in_one_file=False` 和 `write_to_disk=False`。
返回列表会在分子图缺失的帧位置保留空字符串。

## 可用目标

| 格式 ID | 典型用途 | 主要信息层级 |
| --- | --- | --- |
| `xyz` | 坐标交换、可视化 | 元素、坐标、电荷/多重度注释 |
| [`sdf`](../reference/formats/sdf.md) | 分子图和属性交换 | 原子、键以及已有的坐标或 SD 属性 |
| [`smi`](../reference/formats/smi.md) | SMILES 数据集 | 默认保留显式氢，省略 3D 坐标。用 `keep_hydrogens=False` 压缩普通氢 |
| `gjf` | Gaussian 下一步输入 | 坐标、charge/multiplicity、route/link0 |
| `orcainp` | ORCA 下一步输入 | 坐标、关键词、资源和 `%block` |
| `qcheminp` | Q-Chem 下一步输入 | 坐标、`rem` 关键词和 `sections` 附加段 |
| `psi4inp` | Psi4 下一步输入 | 坐标、`options` 设置和 Psithon 调用 |
| [`cp2kinp`](../reference/formats/cp2kinp.md) | CP2K 输入或几何模板 | 新建 Quickstep 任务需要坐标、盒子、边界条件和计算设置，几何模板可省略盒子 |
| [`poscar`](../reference/formats/poscar.md) | VASP 结构 | 晶胞、坐标和选择性弛豫标记 |
| [`incar`](../reference/formats/incar.md) | VASP 计算控制 | `incar` 映射或文本，无需几何 |
| [`kpoints`](../reference/formats/kpoints.md) | VASP 采样 | `kpoints` 网格、采样点或文本，无需几何 |
| [`vaspinp`](../reference/formats/vaspinp.md) | VASP 输入目录 | POSCAR、INCAR、KPOINTS 或 `KSPACING`，可选本地 POTCAR |
| [`xdatcar`](../reference/formats/xdatcar.md) | VASP 轨迹 | 晶胞和逐帧坐标 |
| [`molden`](../reference/formats/molden.md) | 轨道、振动或结构可视化 | 波函数、振动模式或显式指定的纯几何 |
| [`wfn`](../reference/formats/wfn.md) | 波函数分析 | 笛卡尔高斯原函数和展开后的轨道系数 |
| [`cube`](../reference/formats/cube.md) | 实空间网格 | 已有网格或从波函数计算的采样值 |
| [`cml`](../reference/formats/cml.md) | XML 化学结构交换 | 分子图、氢原子数、支持的立体化学和可选坐标 |
| `fakeg` | Gaussian-like 文本 | 用于兼容性展示，不是 Gaussian 原始输出 |

精确 reader/writer 状态见[格式支持概览](../reference/format_support.md)。

## 导出波函数

示例包的 `extras/ion.fchk` 含有完整的轨道数据。下面只导出占据轨道。

有完整基组、轨道系数和占据数时，用 `frame.format_transform("molden")` 或
`frame.format_transform("wfn")` 获取文本。默认保留已读入的全部轨道。
一个文件只能保存一个波函数。一次导出多帧时，传入 `frame="all", embed_in_one_file=False`。
写盘时会保护主文件和已读取的附加文件。输出与输入重名时，请用 `file_path` 或批量参数 `output_dir` 指定其他路径。

```bash
molop -q --max-jobs 1 parse extras/ion.fchk \
  format-transform --format wfn --occupied-only --output-dir orbitals
```

??? example "生成文件"

    ```text
    orbitals/ion.wfn
    ```

## 生成下一步输入

将锰配合物的末帧写成 Gaussian、ORCA、[Q-Chem](../reference/formats/qcheminp.md) 或
[Psi4](../reference/formats/psi4inp.md) 输入。同时指定 `method` 和 `basis_set` 新建计算，`task` 默认为 `sp`。

```python
complex_frame = batch["jobs/mn_complex_sp.log"][-1]
for target in ("gjf", "orcainp", "qcheminp", "psi4inp"):
    text = complex_frame.format_transform(
        target, method="HF", basis_set="def2-SVP", task="opt+freq"
    )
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

为收敛的分子优化任务批量准备新输入。用 `periodic_structure` 排除带晶胞的结构，
再为剩下的 Psi4 和 xTB 任务分别指定 Gaussian 和 ORCA 的原生关键词。

```python
optimized = batch.filter_state("opt", n_jobs=1)
molecules = optimized.filter_custom(
    lambda job: getattr(job[-1], "periodic_structure", None) is None, n_jobs=1
)
print(molecules.file_names)
```

??? example "选中的文件"

    ```text
    ['psi4_water.out', 'xtb_opt.out']
    ```

```python
Path("gaussian_inputs").mkdir(exist_ok=True)
molecules.format_transform(
    "gjf",
    output_dir="gaussian_inputs",
    write_to_disk=True,
    n_jobs=1,
    route_section="#p B3LYP/def2SVP opt",
    link0_commands={"nprocshared": "8"},
)

Path("orca_inputs").mkdir(exist_ok=True)
molecules.format_transform(
    "orcainp",
    output_dir="orca_inputs",
    write_to_disk=True,
    n_jobs=1,
    keywords="B3LYP def2-SVP Opt",
    maxcore=2000,
)
for directory in ("gaussian_inputs", "orca_inputs"):
    for path in sorted(Path(directory).iterdir()):
        print(path.as_posix())
```

??? example "生成文件"

    ```text
    gaussian_inputs/psi4_water.gjf
    gaussian_inputs/xtb_opt.gjf
    orca_inputs/psi4_water.inp
    orca_inputs/xtb_opt.inp
    ```

各格式支持的参数可在 CLI 补全或对应格式页中查看。

## CLI

筛选过渡态候选文件，把它的 13 帧写成一条 XYZ 轨迹。

```bash
molop -q --max-jobs 1 parse "jobs/*" filter-state --state ts \
  format-transform --format xyz --output-dir converted-trajectories --frame all
```

??? example "生成文件"

    ```text
    converted-trajectories/cu_ts.xyz
    ```

## 信息边界

XYZ 和 SMILES 会省略大部分计算结果。用 RDKit 写 SDF 时，可通过 `embed_populations=True`、
`embed_bond_orders=True` 或 `embed_nmr=True` 嵌入所需的数据。
高分子体系写到 POSCAR 或 XDATCAR 时保留几何，但会丢失跨晶胞键。
需要保留晶胞偏移和键级时，请保存[周期结构 JSON](../reference/periodic.md)。
计算结果字段的保存方式见[模型序列化](../reference/behavior/serialization.md)。

## 下一步

- [导出结构和下一步输入](../tutorials/export-inputs.md)
- [结构恢复](structure-recovery.md)
- [精确转换行为](../reference/behavior/transforms.md)
