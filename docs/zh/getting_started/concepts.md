# 核心概念

[上手示例包](../../assets/examples/quickstart.zip)里的 8 个文件来自 7 种程序，共有 32 帧。
在包含 `jobs/` 的目录启动 Python，按顺序运行下列代码。
也可以在该目录直接运行 `python concepts.py`。

## 批次、文件与帧

```text
AutoParser("jobs/*")
└── batch
    ├── OUTCAR             → [0] [1]
    ├── cp2k_water.out     → [0]
    ├── cu_ts.log          → [0] [1] … [12]
    ├── mn_complex_sp.log  → [0]
    ├── psi4_water.out     → [0] [1] … [5]
    ├── pyscf_water.out    → [0] [1] … [6]
    ├── water_mp2.out      → [0]
    └── xtb_opt.out        → [0]
```

```python
from molop import AutoParser

batch = AutoParser("jobs/*", n_jobs=1)
job = batch["jobs/cu_ts.log"]
frame = job[-1]

print(len(batch), sum(len(item) for item in batch))
print(job.detected_format_id, len(job))
print(frame.frame_id, frame.coords.shape)
```

??? example "输出"

    ```text
    8 32
    g16log 13
    12 (46, 3)
    ```

- **Batch** 保存解析成功的文件。按路径或位置取出文件，筛选会返回新批次。
- **File** 对应一个源文件。`cu_ts.log` 有 13 帧，`mn_complex_sp.log` 只有 1 帧。
- **Frame** 保存一次结构和结果快照。`frame.coords` 的每行对应一个原子的三个坐标分量。

`[-1]` 取保留的最后一帧。一次计算可能包含多个阶段，例如 `psi4_water.out` 先优化后计算频率。
用 `job.calculation.stages` 查看阶段，按任务选择需要的帧。
`AutoFileParser(path)` 可直接返回单个文件对象。要跟踪未能加入批次的文件，
用 `AutoParser(..., return_report=True)` 查看[逐项报告](../guides/parsing.md#outcomes)。

## 扩展名与格式

文件名和内容共同决定读取格式。可以按扩展名筛选，也可以按实际识别的格式筛选。

```python
outputs = batch.filter_value("format", ".out", n_jobs=1)
gaussian = batch.filter_by_codec_id("g16log", n_jobs=1)
print([item.detected_format_id for item in outputs])
print(gaussian.file_names)
```

??? example "输出"

    ```text
    ['cp2kout', 'psi4out', 'pyscfout', 'orcaout', 'xtbout']
    ['cu_ts.log', 'mn_complex_sp.log']
    ```

`.out` 在这里对应五种格式。已知一组输入属于同一种格式时，可以传入 `parser_detection` 指定读取器。
[格式说明](../reference/format_support.md)列出了各格式能读取的字段。

## 可选结果与缺失值

```python
for item in batch:
    modes = item[-1].vibrations
    if modes is not None:
        print(item.filename, modes.num_imaginary)
```

??? example "含频率结果的末帧"

    ```text
    cu_ts.log 1
    psi4_water.out 0
    pyscf_water.out 0
    ```

只有 3 个末帧提供频率数据。`0` 表示计算了频率且没有虚频，其余 5 个末帧的 `vibrations` 为 `None`。
能量、轨道、布居也要分别检查，详见[读取计算结果](../guides/results.md)。

## 分子图与周期结构

锰配合物的日志提供坐标。访问 `rdmol` 时，MolOP 可以用 MolGR 从坐标恢复分子图。
源文件已经给出分子图时会沿用该图。含晶胞的帧还可以提供独立的 `periodic_structure` 快照。

```python
complex_frame = batch["jobs/mn_complex_sp.log"][-1]
mol = complex_frame.rdmol
if mol is not None:
    print(mol.GetNumAtoms(), mol.GetNumBonds())
    print(complex_frame.topology_reconstruction_status)

for item in batch:
    cell = getattr(item[-1], "periodic_cell", None)
    if cell is not None:
        print(item.filename, round(cell.volume.m_as("angstrom**3"), 1))
```

??? example "分子图和晶胞体积（Å³）"

    ```text
    32 36
    succeeded
    OUTCAR 82.0
    cp2k_water.out 504.0
    ```

恢复失败时 `rdmol` 可能为 `None`，`suspicious_fallback` 表示候选图需要复核。
[周期结构](../reference/periodic.md)的单个晶胞可能只含分子片段。
跨胞键记录在 `periodic_topology` 中，包含目标原子所在晶胞的平移量。

## 汇总与格式转换

`batch.to_summary_df()` 默认取每个文件的末帧，得到 8 行。`frame="all"` 得到 32 行。
转换时，[目标格式的写出器](../reference/conversion_matrix.md)检查所选帧和调用参数。
例如，以下两帧都有坐标，只有一帧提供了写出 POSCAR 需要的晶胞。

```python
for name in ("jobs/OUTCAR", "jobs/mn_complex_sp.log"):
    plan = batch[name][-1].check_export("poscar")
    print(name, plan.ok, plan.missing)
```

??? example "预检结果"

    ```text
    jobs/OUTCAR True ()
    jobs/mn_complex_sp.log False ('cell',)
    ```

`check_export` 只做预检。把通过的计划交回同一帧的 `format_transform(plan)` 可以
[复用预检结果](../guides/conversion.md#reuse)。直接调用 `format_transform("poscar")`
会先预检再渲染。Python 默认返回内存中的结果，指定 `write_to_disk=True` 才会写盘。

## 下一步

- [Python API 初体验](python-api.md)
- [CLI 初体验](cli.md)
- [工作流概览](../guides/index.md)
