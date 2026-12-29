# MolOP (Molecule OPerator)

[中文](https://github.com/gentle1999/MolOP/blob/main/README.zh.md) |
[English](https://github.com/gentle1999/MolOP/blob/main/README.md)

[![PyPI](https://img.shields.io/pypi/v/molop.svg)](https://pypi.org/project/molop/)
[![Python](https://img.shields.io/pypi/pyversions/molop.svg)](https://pypi.org/project/molop/)
[![Typing: Typed](https://img.shields.io/badge/typing-typed-blue.svg)](https://typing.python.org/en/latest/spec/distributing.html#packaging-type-information)
[![Status](https://img.shields.io/pypi/status/molop.svg)](https://pypi.org/project/molop/)
[![Wheel](https://img.shields.io/pypi/wheel/molop.svg)](https://pypi.org/project/molop/)
[![Downloads](https://img.shields.io/pypi/dm/molop.svg)](https://pypi.org/project/molop/)
[![CI](https://github.com/gentle1999/MolOP/actions/workflows/ci.yaml/badge.svg?branch=main)](https://github.com/gentle1999/MolOP/actions/workflows/ci.yaml)
[![Docs](https://github.com/gentle1999/MolOP/actions/workflows/docs-deploy.yml/badge.svg?branch=main)](https://gentle1999.github.io/MolOP/)
[![License](https://img.shields.io/github/license/gentle1999/MolOP.svg)](https://github.com/gentle1999/MolOP/blob/main/LICENSE)
[![Last commit](https://img.shields.io/github/last-commit/gentle1999/MolOP.svg)](https://github.com/gentle1999/MolOP/commits/main/)
[![Issues](https://img.shields.io/github/issues/gentle1999/MolOP.svg)](https://github.com/gentle1999/MolOP/issues)
[![Stars](https://img.shields.io/github/stars/gentle1999/MolOP.svg)](https://github.com/gentle1999/MolOP/stargazers)
[![Forks](https://img.shields.io/github/forks/gentle1999/MolOP.svg)](https://github.com/gentle1999/MolOP/network/members)

MolOP 是面向计算化学文件的 Python 3.10+ 库和命令行工具。它根据文件名和内容选择读取器，
把数据组织成 batch、file 和 frame。你可以用同一套接口筛选结果、汇总计算数据，
在不同程序间转换结构。

## 安装

```bash
pip install molop
```

`pip install molop` 安装的是已发布的版本，用法见[稳定版文档](https://gentle1999.github.io/MolOP/latest/)。
本页和下文链接的指南跟随 `main` 分支，部分功能可能尚未发布。

验证安装：

```bash
python -c "import molop; print(molop.__version__)"
molop --help
```

`molop --help` 应列出 `parse` 命令。

<details>
<summary>验证输出形状</summary>

```text
<version>
Usage: molop [OPTIONS] COMMAND [ARGS]...
...
  parse       Parse files into a FileBatchModelDisk state, then run...
```

</details>

## 统一读取不同量化软件文件

下载[上手示例包](https://gentle1999.github.io/MolOP/main/assets/examples/quickstart.zip)，解压到空目录。
在包含 `jobs/` 的目录中依次运行下列 Python 示例。命令行示例也在这个目录中执行。

`jobs/` 里有 7 种程序的 8 份计算输出。用一个通配符读取全部文件，按识别出的格式统计文件数和帧数。

```python
from molop import AutoParser

batch = AutoParser("jobs/*", n_jobs=1)
groups = batch.groupby(lambda job: job.detected_format_id, n_jobs=1)
for fmt, jobs in sorted(groups.items()):
    print(fmt, len(jobs), sum(len(job) for job in jobs))
```

<details>
<summary>格式、文件数和帧数（省略进度条）</summary>

```text
cp2kout 1 1
g16log 2 14
orcaout 1 1
psi4out 1 6
pyscfout 1 7
vaspout 1 2
xtbout 1 1
```

</details>

其中 5 个文件都以 `.out` 结尾，来自 5 种不同的程序。MolOP 会结合文件名和内容识别格式。
每个 `job` 对应一个文件，`job[-1]` 是它的最后一帧。

## 常用任务

### 批量导出 CSV

```python
summary = batch.to_summary_df(frame="all", brief=False, flatten_columns=True, n_jobs=1)
summary.to_csv("summary.csv", index=False)
print(summary.shape)
```

<details>
<summary>行数和列数</summary>

```text
(32, 70)
```

</details>

`summary.csv` 中每帧占一行，列名标明单位，例如 `Energy.total_energy.hartree`。
只想保留每个文件的末帧时，改用 `frame=-1`，本例会得到 8 行。
[Notebook 02](https://gentle1999.github.io/MolOP/main/examples/02-batch-summary-filter-select/) 展示完整汇总表。

### 筛选并导出过渡态候选的轨迹

CLI 默认按文件筛选。下面的命令选出含过渡态候选帧的文件，再把文件中的全部 13 帧写成一条 XYZ 轨迹。

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  filter-state --state ts \
  format-transform --format xyz --frame all --output-dir structures
```

<details>
<summary>生成文件</summary>

```text
structures/cu_ts.xyz
```

</details>

### 检查虚频并生成反应前后体候选

在 Python 中用 `mode="frame"` 直接取出候选帧。示例中只有一帧符合条件。
用它的文件路径从原批次取回整条轨迹，绘制动图，再沿虚频振动模式的两个方向生成候选结构。

```python
ts_frames = batch.filter_state("ts", mode="frame", n_jobs=1)
ts_frame = ts_frames[0]
trajectory = batch[ts_frame.file_path]
modes = ts_frame.vibrations
frequency = modes.frequencies.m_as("cm^-1")[modes.imaginary_idxs[0]]
print(trajectory.filename, ts_frame.frame_id, f"{frequency:.4f} cm^-1")

trajectory.draw_animation(file_path="trajectory.gif", duration=120, size=(640, 480))
pre_path, post_path = ts_frame.save_pre_post_ts("ts-endpoints", format="sdf")
```

<details>
<summary>文件名、帧编号和虚频</summary>

```text
cu_ts.log 12 -246.2736 cm^-1
```

</details>

查看 `trajectory.gif` 和 `ts-endpoints/` 下的两个 SDF 文件。候选结构尚未优化，
继续计算前请核对虚频位移和反应路径。详见[过渡态分析](https://gentle1999.github.io/MolOP/main/tutorials/transition-states/)。

## 支持范围

| 任务 | MolOP 可以做什么 |
| --- | --- |
| 整理计算结果 | 关联日志和伴随文件，按文件或帧筛选，汇总能量、热化学、振动、轨道和计算状态。 |
| 转换结构与轨迹 | 读写分子结构、周期晶胞和多帧轨迹，按目标格式的能力保留成键、立体化学和晶格信息。 |
| 准备计算输入 | 结合结构和计算参数，为 Gaussian、ORCA、Q-Chem、Psi4、CP2K 和 VASP 生成输入文件。 |
| 分析和修改结构 | 从坐标重建分子图和跨晶胞成键，检查键级与配位环境，替换取代基。 |
| 处理波函数和网格 | 读写基组、分子轨道和实空间网格，或从波函数采样电子密度。 |
| 分析反应路径 | 筛选过渡态候选，绘制轨迹和振动动图，生成反应前后体候选结构。 |

[格式支持概览](https://gentle1999.github.io/MolOP/main/reference/format_support/) 列出每种格式的读写范围。
能否写出目标格式取决于源帧已有的数据和调用时补充的参数。
[格式转换能力矩阵](https://gentle1999.github.io/MolOP/main/reference/conversion_matrix/) 列出必需字段、可选字段和可补充的参数。

MolOP 负责准备输入和分析结果。量子化学计算由相应的计算程序执行。

## 文档

- [5 分钟上手](https://gentle1999.github.io/MolOP/main/getting_started/quickstart/)
- [读取计算结果](https://gentle1999.github.io/MolOP/main/guides/results/)
- [批量汇总](https://gentle1999.github.io/MolOP/main/guides/batch/)
- [过滤与选择](https://gentle1999.github.io/MolOP/main/guides/filtering/)
- [格式转换与导出](https://gentle1999.github.io/MolOP/main/guides/conversion/)
- [可选的结构恢复与分子图可视化](https://gentle1999.github.io/MolOP/main/guides/structure-recovery/)
- [过渡态分析与动图](https://gentle1999.github.io/MolOP/main/tutorials/transition-states/)
- [贡献指南](https://gentle1999.github.io/MolOP/main/developer/contributing/)

## 开发

```bash
git clone https://github.com/gentle1999/MolOP.git
cd MolOP
uv sync
make check
```

开发约束和测试门禁见文档站点的“开发者”区域。

## 引用与许可证

如果 MolOP 对研究有帮助，请引用：

> MolOP (Molecule OPerator), <https://github.com/gentle1999/MolOP>

本项目采用 [MIT 许可证](https://github.com/gentle1999/MolOP/blob/main/LICENSE)。
