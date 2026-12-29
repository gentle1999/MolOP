# MolOP

MolOP 是面向计算化学文件的 Python 库和命令行工具。它读取分子和周期结构、
计算输入与输出、波函数及网格，自动识别格式，并统一整理为 `batch -> file -> frame` 对象模型。

MolOP 不运行量子化学计算；它负责读取计算结果、批量筛选与汇总、结构转换和后续自动化处理。

## 数据流概览

```mermaid
flowchart TB
    subgraph inputs["不同来源与文件格式"]
        direction TB
        qm["量化软件输出<br/>Gaussian / ORCA / CP2K / VASP / xTB / ..."]
        qminput["量化计算输入<br/>Gaussian / ORCA / Q-Chem / Psi4 / CP2K"]
        structure["结构文件<br/>XYZ / SDF / SMILES / CML / POSCAR / XDATCAR"]
        fields["波函数和网格<br/>Molden / WFN / Cube"]
        future["后续新增格式<br/>注册新的 reader"]
    end

    parser["MolOP AutoParser<br/>根据文件名和内容选择读取器"]
    batch["FileBatchModelDisk<br/>batch -> file -> frame<br/>统一科学结果容器"]

    subgraph tasks["统一的下游处理"]
        direction TB
        results["读取能量、振动、轨道等结果"]
        summary["完整表格汇总与批量筛选"]
        export["结构和输入文件转换与导出"]
        modify["恢复分子图与替换取代基"]
        workflow["自定义分析与自动化流程"]
    end

    qm --> parser
    qminput --> parser
    structure --> parser
    fields --> parser
    future --> parser
    parser --> batch
    batch --> results
    batch --> summary
    batch --> export
    batch --> modify
    batch --> workflow
```

<div class="grid cards" markdown>

-   :material-download: **第一次使用**

    安装并完成一个可运行示例。

    [安装与验证](getting_started/installation.md){ .md-button }

-   :material-language-python: **使用 Python**

    读取结果、汇总表格和导出结构。

    [5 分钟上手](getting_started/quickstart.md){ .md-button }

-   :material-console: **使用 CLI**

    用一条命令串联解析、筛选和导出。

    [CLI 初体验](getting_started/cli.md){ .md-button }

-   :material-book-open-variant: **查找精确说明**

    查询格式、字段、配置和 API 成员。

    [参考](reference/index.md){ .md-button }

</div>

## 最短可运行流程

下载并解压[上手示例包](../assets/examples/quickstart.zip)，在包含 `jobs/` 的目录中运行 Python。
从 7 种程序的计算输出中选出优化收敛的文件。

```python
from molop import AutoParser

batch = AutoParser("jobs/*", n_jobs=1)
optimized = batch.filter_state("opt", n_jobs=1)
print(len(batch), sum(len(job) for job in batch))
print(optimized.file_names)
```

??? example "文件数、总帧数和筛选结果"

    ```text
    8 32
    ['OUTCAR', 'psi4_water.out', 'xtb_opt.out']
    ```

这 3 份文件分别来自 VASP、Psi4 和 xTB。用 [Python API](getting_started/python-api.md) 或
[CLI](getting_started/cli.md) 可以将它们的全部 9 帧汇总到同一张表。

## 按任务进入

| 目标 | 推荐入口 |
| --- | --- |
| 读取单个文件或一批文件 | [解析文件](guides/parsing.md) |
| 读取能量、热化学、振动、轨道或 NMR | [读取计算结果](guides/results.md) |
| 生成 CSV/JSON 汇总表 | [批量汇总](guides/batch.md) |
| 筛选正常结束、优化结果或过渡态 | [过滤与选择](guides/filtering.md) |
| 导出 XYZ、SDF 或量化计算输入 | [格式转换与导出](guides/conversion.md) |
| 查看写出所需字段及可补充的参数 | [格式转换能力矩阵](reference/conversion_matrix.md) |
| 从坐标恢复分子图 | [结构恢复](guides/structure-recovery.md) |
| 指定连接键并生成衍生物 | [取代基替换](guides/substituent-replacement.md) |
| 检查晶胞或重建跨晶胞的成键关系 | [周期结构与跨晶胞成键](reference/periodic.md) |
| 一次生成 POSCAR、INCAR 和 KPOINTS | [VASP 输入目录](reference/formats/vaspinp.md) |
| 排查格式、路径或原生库问题 | [常见问题](guides/troubleshooting.md) |
| 调整日志、并行度和结构恢复策略 | [配置](reference/config.md) |

## 支持范围

MolOP 可读取 Gaussian、ORCA、Psi4、PySCF、Q-Chem、xTB、g-xTB、CP2K 和 VASP 的计算结果，
并为 Gaussian、ORCA、Psi4、Q-Chem、CP2K 和 VASP 准备输入。结构与电子数据格式包括
XYZ、SDF/MOL、SMILES、CML、POSCAR、XDATCAR、Molden、WFN 和 Cube。
各格式支持的字段见[格式支持概览](reference/format_support.md)。

## 核心数据模型

```text
输入路径或 glob -> AutoParser -> batch -> file -> frame
                                      |       |
                                  批量操作   单次结构与结果
```

需要理解对象层级、frame 选择和惰性结构恢复时，阅读[核心概念](getting_started/concepts.md)。

## 下一步

[安装并验证 MolOP](getting_started/installation.md) 后，跟随[5 分钟上手](getting_started/quickstart.md)批量处理 7 种程序的 8 份计算输出。
