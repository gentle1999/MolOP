# Python API 初体验

从[上手示例包](../../assets/examples/quickstart.zip)中的 8 份输出筛选已收敛的优化任务，
比较优化帧和末帧，再将选中的结果保存为 CSV。解压后，在包含 `jobs/` 的目录启动 Python，
按顺序运行以下代码。已经完成[5 分钟上手](quickstart.md)的读者可以直接使用原目录。
也可以在该目录直接运行 `python python_api.py`。

## 从文件路径到批次

`AutoParser` 接受路径、通配符或两者组成的列表。这里的两条规则都会匹配 5 份 `.out`，
MolOP 按绝对路径去重，解析报告中每个文件只出现一次。

```python
from molop import AutoParser

report = AutoParser(["jobs/*", "jobs/*.out"], return_report=True, n_jobs=1)
batch = report.batch
print(len(report.outcomes), len(batch), sum(len(job) for job in batch))
```

??? example "解析结果数、成功文件数、总帧数"

    ```text
    8 8 32
    ```

省略 `return_report=True` 时直接返回 `batch`。如果文件数少于预期，可以在
[解析报告](../guides/parsing.md#outcomes)中查看失败的路径和原因。

## 按路径取文件，按索引取帧

在混合批次中可以直接用路径取出 VASP 的 `OUTCAR`。比较同一次计算中首帧与末帧的总能量，
用 Pint 的 `m_as` 将能量差换算成 eV。

```python
job = batch["jobs/OUTCAR"]
first, last = job[0], job[-1]
delta = last.energies.total_energy - first.energies.total_energy
print(job.detected_format_id, len(job), last.coords.shape)
print(round(delta.m_as("eV"), 3))
```

??? example "输出"

    ```text
    vaspout 2 (3, 3)
    -0.5
    ```

两帧各有 3 个原子。末帧总能量比首帧低 0.5 eV。换成其他文件前，
请先检查 `frame.energies` 和 `frame.energies.total_energy` 是否有值。

## 检查可选结果

读取每个末帧的虚频数和布居分析方案。各类计算提供的字段不同，使用前先检查容器。

```python
for job in batch:
    frame = job[-1]
    modes = frame.vibrations
    populations = frame.charge_spin_populations
    count = modes.num_imaginary if modes is not None else None
    names = populations.population_names if populations else []
    print(job.filename, count, names)
```

??? example "文件名、虚频数和布居方案"

    ```text
    OUTCAR None []
    cp2k_water.out None ['mulliken_charges', 'hirshfeld_charges']
    cu_ts.log 1 ['mulliken_charges', 'apt_charges']
    mn_complex_sp.log None ['mulliken_charges']
    psi4_water.out 0 []
    pyscf_water.out 0 ['meta_lowdin_charges']
    water_mp2.out None ['mulliken_charges', 'lowdin_charges']
    xtb_opt.out None ['mulliken_charges']
    ```

`None` 表示这一帧没有频率结果，`0` 表示有频率结果且虚频数为零。
例如 `cu_ts.log` 有一个虚频，`mn_complex_sp.log` 只有单点计算结果。

## 筛选文件并定位优化帧

```python
normal = batch.filter_state("normal", n_jobs=1)
optimized = normal.filter_state("opt", n_jobs=1)
print(len(batch), len(normal), len(optimized))
for job in optimized:
    best = job.closest_optimized_frame
    print(job.filename, best.frame_id, job[-1].frame_id)
```

??? example "各批次的文件数，以及优化帧和末帧的编号"

    ```text
    8 7 3
    OUTCAR 1 1
    psi4_water.out 4 5
    xtb_opt.out 0 0
    ```

筛选返回新的批次，原批次仍有 8 个文件。Psi4 在编号为 4 的帧完成优化，
编号为 5 的帧记录频率结果。`filter_state("opt")` 选择文件，文件中的其余帧也会保留。
只需要所有已收敛的帧时，可以用 `normal.filter_state("opt", mode="frame")` [按帧筛选](../guides/filtering.md)。

## 保存筛选结果

将这 3 个文件的所有帧写入同一张表。用 `DiskStorage.FilePath` 和 `General.FrameID`
定位上一步的优化帧。

```python
table = optimized.to_summary_df(
    frame="all", brief=False, flatten_columns=True, n_jobs=1
)
table.to_csv("python-optimized.csv", index=False)
print(len(table))
```

??? example "输出"

    ```text
    9
    ```

`python-optimized.csv` 包含 2 帧 VASP、6 帧 Psi4 和 1 帧 xTB 结果。
[CLI 初体验](cli.md)用命令行完成同一筛选。

## 下一步

- [核心概念](concepts.md)
- [读取计算结果](../guides/results.md)
- [批量汇总](../guides/batch.md)
