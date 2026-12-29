# Gaussian 风格文本写出

<!-- format-support:fakeg -->

| 项目 | 值 |
| ---- | -- |
| 格式 ID | `fakeg` |
| 扩展名 | `.fakeg` |
| 读取 | 否 |
| 写入 | 是 |
| 注册角色 | 文件写出、单帧写出 |
| 数据层级 | 几何、电荷、多重度以及可选的计算结果 |

`fakeg` 根据帧中已有的数据生成 Gaussian 风格的文本，适合人工检查和兼容性测试。
每帧需要元素、笛卡尔坐标、电荷和自旋多重度。电荷和多重度必须来自帧，
写出时不接受 `charge=` 和 `multiplicity=`。能量、频率和热化学结果均可选。
文件头和终止行由 MolOP 合成，不能据此判断 Gaussian 是否运行过。

用 `AutoFileParser(path)` 重新打开 `.fakeg` 文件时，MolOP 通过 `g16log` 读取
已写出的几何结构、频率和能量等数据。格式 ID `fakeg` 仅用于写出。

合成的 `SCF Done` 行只使用 `energies.reference_energy`。如果日志只提供总能量，
MolOP 会省略这一行。导出报告会提示未保留的能量字段和来源标签。

`job[-1].format_transform("fakeg")` 和 `job.format_transform("fakeg", frame=-1)`
都生成包含文件头的完整单帧文本。传入 `frame="all"` 可以写出整个轨迹。

将 [Gaussian 水分子示例](../../../assets/examples/water_opt_freq.log) 下载到当前目录。

```python
from molop import AutoParser

gaussian_log = AutoParser(
    "water_opt_freq.log",
    parser_detection="g16log",
    n_jobs=1,
)[0]
rendered = gaussian_log.format_transform("fakeg", frame="all")
print(type(rendered).__name__)
```

??? example "输出类型"

    ```text
    str
    ```

`format_transform("fakeg", frame="all")` 写出每个选中的帧，包括优化结束后重复打印几何的归档帧。
传入索引列表时，`format_transform()` 和 `render_fakeg()` 都保留给定顺序和重复项。
例如，`frame=[2, 0, 2]` 会写出三帧，即使三帧都包含频率。

对 `g16log` 读取的文件，`job.render_fakeg()` 默认使用 `frame="all"`。合并同一体系的优化轨迹时，
这个入口只汇总有能量的优化步和所有频率帧。需要逐帧回读时，请使用上面的格式转换入口。

仅有坐标的多帧文件按所选顺序逐帧生成独立的 Link1 任务，保留各帧的电荷和多重度。
所选帧的原子序列、电荷、多重度或 Link0 指令不同时，也按独立任务写出。每帧都需要实际坐标。
同一体系的优化和频率轨迹中，如果相邻帧的标题、计算路线或程序版本发生变化，
写出器会另起一个 Link1 任务，保留新一段的文件头。

热化学修正量和电子能量与热修正的和按 Hartree/粒子写出。汇总表中，
`E (Thermal)` 使用 kcal/mol，熵和定容热容使用 cal/(mol·K)。
温度、压力和各项能量可以单独写出。汇总表中的缺项用星号占位，回读后仍然缺失。

当源文件明确标记虚频时，`MolOP imaginary modes:` 一行记录这些模式在当前频率块中的编号，
从 1 开始。MolOP 回读时据此识别舍入为零的虚频。其他读取器可能忽略这一扩展行。

对于 `g16log` 读取的帧，`frame.component_tree` 是帧中当前字段的快照。
修改帧后，先前保存的组件树仍保留原值，`render_fakeg()` 和 `format_transform("fakeg")`
使用修改后的字段。需要核对原文时，请保留日志文件。

| 能力 | 支持程度 | 可渲染内容 | 边界 |
| ---- | -------- | ---------- | ---- |
| <!-- feature-area:Gaussian-like file and frame writers -->Gaussian 风格文本写出 | 部分支持 | 文件和单帧均可生成 `.fakeg`。 | 只保留可写出的字段，无法逐字还原原始日志。 |
| <!-- feature-area:Structure and SCF energy rendering -->结构与能量写出 | 部分支持 | 从坐标和能量字段渲染归一化 orientation 与 SCF-cycle 文本。 | 渲染结果是语义化 Gaussian-like 文本，不是原始 log 文本。 |
| <!-- feature-area:Vibrational frequency rendering -->振动数据写出 | 部分支持 | 频率、约化质量、力常数、红外强度、拉曼活性、退偏比和位移。 | 暂不支持 VCD 和 ROA。 |
| <!-- feature-area:Thermochemistry rendering -->热化学数据写出 | 部分支持 | temperature、correction、energy、entropy、heat capacity、mass、inertia 和转动/振动 metadata。 | 这是归一化的热力学摘要，不是完整 Gaussian thermochemistry pretty-printer。 |
| <!-- feature-area:Reparseable frequency and thermochemistry output -->重新读取生成文本 | 已支持 | 渲染出的频率和热力学内容可以再次解析回帧字段。 | Round trip 证明的是支持的语义字段，不表示与 Gaussian 原始输出逐字等价。 |

## fakeG 能力覆盖矩阵

写出器根据帧字段生成支持的区段。组件树中可供检查的字段有些不会写入输出文件。

| fakeG 能力 | 数据来源 | 结构化重建 | 再解析 | 原文保真 | 当前边界 |
| ---------- | -------- | ---------- | ------ | -------- | -------- |
| 文件写出器 | 所选帧 | 支持 | 部分 | 不支持 | 按选帧顺序输出，每帧分别读取结构和计算结果。 |
| 单帧写出器 | 单帧 | 支持 | 部分 | 不支持 | `frame.format_transform("fakeg")` 生成可由 `g16log` 读回的完整单帧文本。 |
| `frame.render_fakeg()` | G16Log 帧 | 支持 | 部分 | 不支持 | 仅返回该帧的正文片段。 |
| 帧选择 | `frame` | 支持 | 不适用 | 不适用 | 支持整数、整数序列和 `"all"`。`format_transform()` 默认选最后一帧。 |
| 分离输出 | `embed_in_one_file=False` | 支持 | 部分 | 不支持 | `format_transform("fakeg")` 为每帧生成带独立文件头的文本，可用 `g16log` 读取。`render_fakeg()` 返回各帧的正文片段。 |
| 文件 header | version、options、keywords、title | 支持 | 部分 | 不支持 | 重建 Gaussian-like banner、Link0、route 和 title；缺失 route 时使用 `#p fakeg`。 |
| shared-memory CPU 行 | `%nprocshared` | 支持 | 部分 | 不支持 | 复用 Gaussian Link0 parser；非纯数字值只生成泛化说明。 |
| `Symbolic Z-matrix` header | 首个 frame 的 atoms/coords/charge/multiplicity | 支持 | 支持 | 不支持 | 名称仿照 Gaussian，但当前实际输出 Cartesian 原子坐标，不重建原始 Z-matrix。 |
| input/standard orientation | atoms、coords、standard_coords | 支持 | 支持 | 不支持 | 按字段分别写出可用的输入方向和标准方向坐标，统一换算为 Å，保留 6 位小数。 |
| SCF energy | `energies.reference_energy` | 支持 | 支持 | 不支持 | 统一生成 `SCF Done: E(SCF)` 和单 cycle 描述；不保留 functional label、cycle 数或 convergence 过程。 |
| post-HF energy | MP2-MP5、CCSD、CCSD(T) 字段 | 不支持 | 不支持 | 不支持 | 当前不会为这些字段生成对应 Gaussian post-HF energy 行。 |
| 总自旋 | `total_spin` | 支持 | 部分 | 不支持 | 可以写出并回读 `S**2` 和随附的 `S`，不重建自旋污染诊断。 |
| 分子轨道和布居 | `molecular_orbitals`、`charge_spin_populations` | 不支持 | 不适用 | 不支持 | 省略分子轨道表和布居表。 |
| 偶极矩、极化率和多极矩 | `polarizability` | 不支持 | 不适用 | 不支持 | 省略电响应表。 |
| harmonic frequencies | `vibrations.frequencies` | 支持 | 支持 | 不支持 | 每批最多三 mode，统一使用 `A` symmetry label；不保留原始 symmetry assignment。 |
| reduced mass / force constant / IR | `vibrations` 对应数组 | 支持 | 支持 | 不支持 | 只在字段存在时输出；固定格式和精度。 |
| 振动位移 | `vibration_modes`、atoms | 支持 | 支持 | 不支持 | 完整频率块按原子写出位移向量，保留 6 位小数。存在方向变换矩阵时，写出器把输入方向的向量旋转到标准方向。回读时只做逆旋转，不平移向量。 |
| 拉曼 | `raman_activities`、`raman_depolarization_ratios*` | 支持 | 支持 | 不支持 | P、U 退偏比分别保留原标签。原文未指明偏振约定时，fakeG 用无标签的 `Depolar --` 行保留退偏比。 |
| thermochemistry header | temperature、pressure | 支持 | 支持 | 不支持 | 只输出已有值，不推断缺失条件。 |
| mass、惯性矩和转动/振动温度 | `thermal_informations` | 支持 | 支持 | 不支持 | 采用 Gaussian-like 固定标签和精度，不复现原始表格布局。 |
| ZPVE / thermal corrections | ZPVE、TCE、TCH、TCG | 支持 | 支持 | 不支持 | 单位和值来自规范化容器。 |
| U0 / UT / H / G | thermal summary 字段 | 支持 | 支持 | 不支持 | 生成 Gaussian parser 可再次识别的 summary 行。 |
| entropy / heat capacity | `S`、`C_V` | 支持 | 支持 | 不支持 | 输出规范化 total value 和 thermochemistry 表头，不重建各分量。 |
| 笛卡尔力 | `forces` | 不支持 | 不适用 | 不支持 | 省略逐原子力表。优化收敛摘要仍可包含最大力和均方根力。 |
| 笛卡尔 Hessian | `hessian` | 不支持 | 不适用 | 不支持 | 省略笛卡尔二阶导数矩阵。 |
| 优化收敛 | `geometry_optimization_status` | 部分 | 支持 | 不支持 | 单帧和多帧文件都按写出顺序生成步号，并写出已有的最大力、均方根力、最大位移和均方根位移。缺失的阈值用星号占位，未知的收敛状态标为 `N/A`。 |
| 多帧优化 | `geometry_optimization_status` 和能量 | 支持 | 支持 | 不支持 | `render_fakeg()` 默认汇总有能量的优化步。格式转换及显式索引列表保留所有选中帧。 |
| 频率帧 | 含 `vibrations` 的帧 | 支持 | 支持 | 不支持 | 保留每次频率计算在轨迹中的位置和振动数据。 |
| runtime | `cpu_time`、`wall_time`、`running_time` | 部分 | 部分 | 不支持 | 单帧将 CPU 值写为 `Job cpu time`、墙钟值写为 `Elapsed time`，缺失的时间类型不写出；`running_time` 是墙钟时间别名。CPU 估算值附带 `MolOP CPU time source` 标记，重新解析时保留 `cpu_time_source` 和 `cpu_time_num_processes`；多帧文件正文移除逐帧时间行及标记。 |
| termination | renderer 合成 | 支持 | 支持 | 不支持 | 多帧 optimization/frequency 段后写入 `Normal termination`，不代表原文件实际正常结束。 |
| 渲染整棵组件树 | 帧字段快照 | 部分 | 部分 | 不支持 | 没有文本表示的节点不输出内容。 |
| 指定 component node | `component_tree.render_node(name)` | 支持 | 不适用 | 不支持 | 可渲染如 `l716.forceconstants`、`l716.vibration.mode[0]`、temperature 等节点。 |
| fakeG 再解析 | 生成的 Gaussian-like 文本 | 部分 | 支持 | 不适用 | 已验证 structure、optimization frame、frequency 和 thermochemistry；不保证所有源字段 round-trip。 |
| 原始 Gaussian log 复现 | 原始 log | 不支持 | 不适用 | 不支持 | 不保留原始 link 顺序、迭代细节、banner、诊断、时间戳或字节级排版。 |

fakeG 的设计目标是为测试和下游兼容生成“足够像 Gaussian 且可被 MolOP 再解析”的文本。
它不应作为 Gaussian 计算成功、原始终止状态或完整 provenance 的证据。

## 数据来源与写出约定

<!-- parsing-basis:start -->

下表说明文件中的信息如何对应 MolOP 数据。公共单位、编号和缺失值说明见
[数据容器与跨 QM 语义](../data_model.md)。

参考资料：[公共数据约定](../data_model.md); [Gaussian 输出读取](g16log.md)。

| 属性 | 文件标记或数据来源 | 读取或写出约定 |
| ---- | ------------------ | -------------- |
| <!-- parsing-basis:Gaussian-like file and frame writers -->Gaussian 风格文本写出 | `MolOP render_fakeg`、`selected parsed frames`、`synthetic Gaussian-like labels` | 标题和终止行由渲染器合成。读回结果只代表实际写入的数据。 |
| <!-- parsing-basis:Structure and SCF energy rendering -->结构与能量写出 | 帧中的 `atoms`、`coords`、`energies.reference_energy` / `total_energy` | 由现有字段生成 Å 坐标和 Eh 能量；规范小数位与标签是写出策略，不是恢复原始精度。 |
| <!-- parsing-basis:Vibrational frequency rendering -->振动数据写出 | `Vibrations` 中的频率、质量、力常数、红外、拉曼和位移字段 | 每组最多三个模式，按已有属性逐行写出。小数值必要时使用科学计数法，保留虚频的负号。 |
| <!-- parsing-basis:Thermochemistry rendering -->热化学数据写出 | `ThermalInformations` 中的总量、修正量和条件，以及优化收敛字段 | 按 Gaussian 风格单位与标签格式化已有热力学和收敛量；缺失值不成为新观测，模板文本不构成源程序熵模型依据。 |
| <!-- parsing-basis:Reparseable frequency and thermochemistry output -->重新读取生成文本 | `render_fakeg()` 生成的频率与热化学区段 | 生成文本可由 Gaussian log 读取器读取频率和热化学字段；仅保留已写出的数据，不保证恢复完整原始日志或所有属性。 |

<!-- parsing-basis:end -->
