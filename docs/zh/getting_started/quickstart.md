# 5 分钟上手

把 Gaussian、ORCA、xTB、Psi4、PySCF、CP2K 和 VASP 的 8 份输出放进同一个批次。
先汇总能量，筛选过渡态候选，再按结构数据分别导出 XYZ、SDF 和 POSCAR。

## 准备

1. 按[安装指南](installation.md)安装 MolOP。
2. 下载[上手示例包](../../assets/examples/quickstart.zip)，解压到空目录。
3. 在包含 `jobs/` 的目录中运行 `python quickstart.py`，或启动 Python，依次运行下列代码。

`jobs/` 中是已有的计算输出和日志摘录，无需安装这些计算程序。
[样例说明](../../assets/examples/SOURCE.txt)列出了文件来源。下方输出省略了进度条。

示例包还提供 `python_api.py`、`cli.sh`、`concepts.py` 和 `substitution.py`，
分别对应 [Python API](python-api.md)、[CLI](cli.md)、[核心概念](concepts.md)和[取代基替换](../guides/substituent-replacement.md)。
`extras/` 中的轨迹、波函数和聚乙炔晶胞供[工作流](../guides/index.md)使用。

## 读取混合格式的文件

`AutoParser` 展开通配符并逐个识别文件。遍历 `batch` 时，每个 `job` 对应一个文件，
`len(job)` 是帧数，`job[-1]` 是最后一帧。样例文件较少，以下代码用 `n_jobs=1` 在单个进程中运行。

```python
from pathlib import Path

from rdkit import Chem

from molop import AutoParser


batch = AutoParser("jobs/*", n_jobs=1)
for job in batch:
    energies = getattr(job[-1], "energies", None)
    total = energies.total_energy if energies is not None else None
    value = f"{total.m_as('hartree'):.6f}" if total is not None else "-"
    print(job.filename, job.detected_format_id, len(job), value)
```

??? example "文件名、格式、帧数和末帧能量（hartree）"

    ```text
    OUTCAR vaspout 2 -0.707792
    cp2k_water.out cp2kout 1 -17.217682
    cu_ts.log g16log 13 -1614.783250
    mn_complex_sp.log g16log 1 -2182.472195
    psi4_water.out psi4out 6 -74.965901
    pyscf_water.out pyscfout 7 -74.965901
    water_mp2.out orcaout 1 -74.999375
    xtb_opt.out xtbout 1 -25.324457
    ```

5 个 `.out` 文件分别来自 5 种程序，都能用同一个字段读取能量。缺少能量时，代码会打印 `-`。
这些计算的体系和方法不同，不能根据总能量直接比较稳定性。

## 汇总全部帧

```python
summary = batch.to_summary_df(
    frame="all",
    brief=False,
    flatten_columns=True,
    n_jobs=1,
)
summary.to_csv("summary.csv", index=False)
print(summary.shape)
```

??? example "输出"

    ```text
    (32, 70)
    ```

`summary.csv` 中每帧占一行，共 32 行。`brief=False` 会包含能量、振动和热化学等扩展字段。
如果只需要每个文件的最后一帧，把 `frame="all"` 改为 `frame=-1`，本例会得到 8 行。

## 按虚频筛选文件

用 `filter_state("no-img")` 选出有频率结果且没有虚频的文件。上一步的逐帧汇总表已经记录了
`Status.IsTS`，可以直接按这一列筛选过渡态候选，用路径和帧号取回对应的振动数据。

```python
no_imag = batch.filter_state("no-img", n_jobs=1)
print(no_imag.file_names)

ts_rows = summary.loc[
    summary["Status.IsTS"].eq(True), ["DiskStorage.FilePath", "General.FrameID"]
]
for path, frame_id in ts_rows.itertuples(index=False, name=None):
    frame = batch[path][frame_id]
    modes = frame.vibrations
    frequencies = modes.frequencies.m_as("cm^-1")
    print(frame.filename, frame_id, frequencies[modes.imaginary_idxs])
```

??? example "筛选结果与候选帧的虚频（cm⁻¹）"

    ```text
    ['psi4_water.out', 'pyscf_water.out']
    cu_ts.log 12 [-246.2736]
    ```

Psi4 和 PySCF 的水分子计算都没有虚频。`cu_ts.log` 中编号为 12 的帧有一个虚频，
频率为 −246.2736 cm⁻¹。确认过渡态还需检查虚频位移和反应路径，详见[过渡态分析](../tutorials/transition-states.md)。

## 分组预检并批量导出

用 `&` 取出候选行对应的文件，用 `-` 取出剩余文件。每份候选文件的全部帧写成一条 XYZ 轨迹，
便于查看优化过程。
其余文件取末帧，有晶胞的写成 POSCAR，分子结构写成带键级的 SDF。

```python
ts = batch & ts_rows["DiskStorage.FilePath"]
others = batch - ts
groups = others.groupby(
    lambda job: "poscar" if getattr(job[-1], "periodic_cell", None) else "sdf",
    n_jobs=1,
)
if ts:
    groups["xyz"] = ts

for fmt, files in groups.items():
    frames = "all" if fmt == "xyz" else -1
    plan = files.check_export(fmt, frame=frames, output_dir="structures", n_jobs=1)
    if not plan.ok:
        for item in plan.failures:
            print(item.file_path, item.failure.message)
        continue
    outputs = files.format_transform(plan, write_to_disk=True)
    print(fmt, len(outputs))
```

??? example "输出格式和文件数"

    ```text
    poscar 2
    sdf 5
    xyz 1
    ```

`check_export` 预检每组数据和输出路径，`format_transform` 复用计划写入 `structures/`。
`OUTCAR.poscar` 和 `cp2k_water.poscar` 保留了晶格矢量。`cu_ts.xyz` 包含日志中的 13 帧，
可用分子查看器播放优化轨迹。换用自己的文件时，注意 POSCAR 按三维周期结构读取，需先核对周期方向。

## 读回 SDF 并检查配位键

再次读取输出目录，按识别出的格式选取 SDF。用 `rdmol` 访问 RDKit 分子图，统计配位键。

```python
restored = AutoParser("structures/*", n_jobs=1)
molecules = restored.filter_by_codec_id("sdf", n_jobs=1)
for job in molecules:
    frame = job[0]
    bonds = frame.rdmol.GetBonds()
    dative = sum(b.GetBondType() == Chem.BondType.DATIVE for b in bonds)
    print(job.filename, frame.formula, len(frame.atoms), len(bonds), dative)
```

??? example "文件名、分子式、原子数、总键数和配位键数"

    ```text
    mn_complex_sp.sdf C12H15MnO3P+ 32 36 8
    psi4_water.sdf H2O 3 2 0
    pyscf_water.sdf H2O 3 2 0
    water_mp2.sdf H2O 3 2 0
    xtb_opt.sdf C5H4N3O 13 14 0
    ```

    ![锰配合物的原始坐标、按距离确定的连接关系和 MolGR 恢复的分子图](../../assets/examples/mn_complex_graph_reconstruction.svg)

    从左到右依次为原始坐标、按距离确定的连接关系和写入 SDF 的分子图。三幅图都保留了全部氢原子。

锰配合物保留了全部 32 个原子，包括 15 个氢。36 条键中有 8 条 Mn–C 配位键，
由 MolGR 根据坐标、电荷和自旋多重度[恢复分子图](../guides/structure-recovery.md)时推断。

想用同一结构生成衍生物，可以继续[把磷上的甲基换成乙基](../guides/substituent-replacement.md)，
再检查替换前后的配位键。

## 生成下一步计算的输入文件

用前面筛出的两份无虚频结构，分别准备 ORCA 单点计算输入。调用时通过 `keywords` 指定方法、基组和任务。

```python
Path("inputs").mkdir(exist_ok=True)
inputs = no_imag.format_transform(
    "orcainp",
    keywords="B3LYP def2-SVP SP",
    output_dir="inputs",
    write_to_disk=True,
    n_jobs=1,
)
print(sorted(p.name for p in Path("inputs").glob("*.inp")))
```

??? example "生成的输入文件"

    ```text
    ['psi4_water.inp', 'pyscf_water.inp']
    ```

两个输入文件分别使用 Psi4 和 PySCF 的末帧坐标。MolOP 只写出文件，运行计算前请核对参数。

## 换成自己的文件

将 `jobs/*` 换成自己的路径或通配符。每批文件使用独立的输出目录，读回时就不会混入上一次的结果。
导出前可在[格式转换能力矩阵](../reference/conversion_matrix.md)中查看每种格式需要哪些数据和参数。

- [Python API 初体验](python-api.md)介绍可选结果的读取方式。
- [Notebook 02](../examples/02-batch-summary-filter-select.ipynb)展示完整的批量汇总表和筛选过程。
- [格式转换与导出](../guides/conversion.md)介绍如何查看预检报告、预览内容和批量写盘。
- [CLI 初体验](cli.md)介绍如何在命令行中处理计算输出。
