# Gaussian-like 渲染器

<!-- format-support:fakeg -->

| 项目 | 值 |
| ---- | -- |
| 格式 ID | `fakeg` |
| 扩展名 | `.fakeg` |
| 读取 | 否 |
| 写入 | 是 |
| Registry 角色 | 文件 writer |
| 数据层级 | 已解析 Gaussian 输出数据 |

`fakeg` 将已解析的 Gaussian 输出数据渲染为 Gaussian-like 文本，适合人工检查、
兼容性测试和下游工具衔接。它不是 Gaussian log 的逐字复现器。

用 `AutoFileParser(path)` 重新打开 `.fakeg` 文件时，MolOP 通过 `g16log` 读取
已写出的几何结构、频率和能量等数据。格式 ID `fakeg` 仅用于写出。

`format_transform("fakeg")` 遵循通用转换默认值 `frame=-1`；需要全文件
Gaussian-like 渲染时传入 `frame="all"`。

```python
from molop import AutoParser

gaussian_log = AutoParser(
    "calculation.log",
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

`G16LogFile.render_fakeg()` 默认使用 `frame="all"`。合并同一体系的优化轨迹时，
这个入口只汇总有能量的优化步和所有频率帧。需要逐帧回读时，请使用上面的格式转换入口。

仅有坐标的多帧文件按所选顺序逐帧生成独立的 Link1 任务，保留各帧的电荷和多重度。
所选帧的原子序列、电荷、多重度或 Link0 指令不同时，也按独立任务写出。每帧都需要实际坐标。
同一体系的优化和频率数据仍按下表中的分组规则写出。

热化学修正量和电子能量与热修正的和按 Hartree/粒子写出。汇总表中，
`E (Thermal)` 使用 kcal/mol，熵和定容热容使用 cal/(mol·K)。
温度、压力和各项能量可以单独写出。汇总表中的缺项用星号占位，回读后仍然缺失。

当源文件明确标记虚频时，`MolOP imaginary modes:` 一行记录这些模式在当前频率块中的编号，
从 1 开始。MolOP 回读时据此识别舍入为零的虚频。其他读取器可能忽略这一扩展行。

每次访问 `frame.component_tree` 都会生成当前帧的快照。修改帧后，已经保存的组件树
保留原值，`render_fakeg()` 和 `format_transform("fakeg")` 使用修改后的字段。

| 能力 | 支持程度 | 可渲染内容 | 边界 |
| ---- | -------- | ---------- | ---- |
| <!-- feature-area:File-level Gaussian-like writer -->Gaussian 风格文本写出 | 部分支持 | 从已解析 Gaussian 输出数据写出 `.fakeg` 文件。 | 只支持文件级渲染；不提供帧级 fakeG writer；选中帧遵循 `frame`；不保证逐字复现 Gaussian log。 |
| <!-- feature-area:Structure and SCF energy rendering -->结构与能量写出 | 部分支持 | 从坐标和能量字段渲染归一化 orientation 与 SCF-cycle 文本。 | 渲染结果是语义化 Gaussian-like 文本，不是原始 log 文本。 |
| <!-- feature-area:Vibrational frequency rendering -->振动数据写出 | 部分支持 | 频率、约化质量、力常数、红外强度、拉曼活性、退偏比和位移。 | 暂不支持 VCD 和 ROA。 |
| <!-- feature-area:Thermochemistry rendering -->热化学数据写出 | 部分支持 | temperature、correction、energy、entropy、heat capacity、mass、inertia 和转动/振动 metadata。 | 这是归一化的热力学摘要，不是完整 Gaussian thermochemistry pretty-printer。 |
| <!-- feature-area:Reparseable frequency and thermochemistry output -->重新读取生成文本 | 已支持 | 渲染出的频率和热力学内容可以再次解析回帧字段。 | Round trip 证明的是支持的语义字段，不表示与 Gaussian 原始输出逐字等价。 |

## fakeG 能力覆盖矩阵

下表区分“从结构化字段重新生成”和“沿用 component 的 raw 文本”。只有前者才表示
fakeG 可以脱离原始 Gaussian log 合成该区段。

| fakeG 能力 | 数据来源 | 结构化重建 | 再解析 | 原文保真 | 当前边界 |
| ---------- | -------- | ---------- | ------ | -------- | -------- |
| Registry 文件 writer | 带坐标的 file 模型 | 支持 | 部分 | 不支持 | 注册为 file writer，扩展名 `.fakeg`；rich output 取决于输入 frame 是否已有 Gaussian 结果字段。 |
| Registry frame writer | 单个 frame | 不支持 | 不适用 | 不适用 | `frame.format_transform("fakeg")` 明确报错；registry 未注册 fakeG frame writer。 |
| `frame.render_fakeg()` | G16Log frame | 支持 | 部分 | 不支持 | 模型方法可直接渲染单 frame，与 registry frame writer 是不同接口。 |
| 帧选择 | `frame` | 支持 | 不适用 | 不适用 | 支持整数、整数序列和 `"all"`。`format_transform()` 默认选最后一帧。 |
| 分离输出 | `embed_in_one_file=False` | 支持 | 部分 | 不支持 | `format_transform("fakeg")` 为每帧生成带独立文件头的文本，可用 `g16log` 读取。`render_fakeg()` 返回各帧的正文片段。 |
| 文件 header | version、options、keywords、title | 支持 | 部分 | 不支持 | 重建 Gaussian-like banner、Link0、route 和 title；缺失 route 时使用 `#p fakeg`。 |
| shared-memory CPU 行 | `%nprocshared` | 支持 | 部分 | 不支持 | 复用 Gaussian Link0 parser；非纯数字值只生成泛化说明。 |
| `Symbolic Z-matrix` header | 首个 frame 的 atoms/coords/charge/multiplicity | 支持 | 支持 | 不支持 | 名称仿照 Gaussian，但当前实际输出 Cartesian 原子坐标，不重建原始 Z-matrix。 |
| input/standard orientation | atoms、coords、standard_coords | 支持 | 支持 | 不支持 | 按字段分别写出可用的输入方向和标准方向坐标，统一换算为 Å，保留 6 位小数。 |
| SCF energy | `energies.reference_energy` | 支持 | 支持 | 不支持 | 统一生成 `SCF Done: E(SCF)` 和单 cycle 描述；不保留 functional label、cycle 数或 convergence 过程。 |
| post-HF energy | MP2-MP5、CCSD、CCSD(T) 字段 | 不支持 | 不支持 | 不支持 | 当前不会为这些字段生成对应 Gaussian post-HF energy 行。 |
| 总自旋 | `total_spin` | 支持 | 部分 | 不支持 | 可以写出并回读 `S**2` 和随附的 `S`，不重建自旋污染诊断。 |
| MO 和 population | `molecular_orbitals`、`charge_spin_populations` | Raw/不支持 | 不保证 | 不支持 | 没有字段驱动的规范化 renderer；解析树存在 raw component 时可能沿用原片段。 |
| dipole / polarizability / multipoles | `polarizability` | Raw/不支持 | 不保证 | 不支持 | component tree 可携带 raw 文本，但从纯模型字段不能完整合成 response 区段。 |
| harmonic frequencies | `vibrations.frequencies` | 支持 | 支持 | 不支持 | 每批最多三 mode，统一使用 `A` symmetry label；不保留原始 symmetry assignment。 |
| reduced mass / force constant / IR | `vibrations` 对应数组 | 支持 | 支持 | 不支持 | 只在字段存在时输出；固定格式和精度。 |
| 振动位移 | `vibration_modes`、atoms | 支持 | 支持 | 不支持 | 完整频率块按原子写出位移向量，保留 6 位小数。存在方向变换矩阵时，写出器把输入方向的向量旋转到标准方向。回读时只做逆旋转，不平移向量。 |
| 拉曼 | `raman_activities`、`raman_depolarization_ratios*` | 支持 | 支持 | 不支持 | P、U 退偏比分别保留原标签。原文未指明偏振约定时，fakeG 用无标签的 `Depolar --` 行保留退偏比。 |
| thermochemistry header | temperature、pressure | 支持 | 支持 | 不支持 | 只输出已有值，不推断缺失条件。 |
| mass、惯性矩和转动/振动温度 | `thermal_informations` | 支持 | 支持 | 不支持 | 采用 Gaussian-like 固定标签和精度，不复现原始表格布局。 |
| ZPVE / thermal corrections | ZPVE、TCE、TCH、TCG | 支持 | 支持 | 不支持 | 单位和值来自规范化容器。 |
| U0 / UT / H / G | thermal summary 字段 | 支持 | 支持 | 不支持 | 生成 Gaussian parser 可再次识别的 summary 行。 |
| entropy / heat capacity | `S`、`C_V` | 支持 | 支持 | 不支持 | 输出规范化 total value 和 thermochemistry 表头，不重建各分量。 |
| Cartesian forces | `forces` | Raw/不支持 | 不保证 | 不支持 | 无字段驱动的 force table renderer；有原 component raw 文本时可能保留片段。 |
| Cartesian Hessian | `hessian` | Raw/不支持 | 不保证 | 不支持 | 无字段驱动的完整 second-derivative renderer。 |
| optimization convergence | `geometry_optimization_status` | 部分 | 支持 | 不支持 | 文件级多帧渲染会生成 step number、四项 convergence；单 frame 主要依赖 component 内容。 |
| 多帧优化 | `geometry_optimization_status` 和能量 | 支持 | 支持 | 不支持 | `render_fakeg()` 默认汇总有能量的优化步。格式转换及显式索引列表保留所有选中帧。 |
| 频率帧 | 含 `vibrations` 的帧 | 支持 | 支持 | 不支持 | 保留每次频率计算在轨迹中的位置和振动数据。 |
| runtime | `cpu_time`、`wall_time`、`running_time` | 部分 | 部分 | 不支持 | 单帧将 CPU 值写为 `Job cpu time`、墙钟值写为 `Elapsed time`，缺失的时间类型不写出；`running_time` 是墙钟时间别名。CPU 估算值附带 `MolOP CPU time source` 标记，重新解析时保留 `cpu_time_source` 和 `cpu_time_num_processes`；多帧文件正文移除逐帧时间行及标记。 |
| termination | renderer 合成 | 支持 | 支持 | 不支持 | 多帧 optimization/frequency 段后写入 `Normal termination`，不代表原文件实际正常结束。 |
| component tree 全树渲染 | parsed/synthetic components | 部分 | 部分 | 不支持 | 有专用 renderer 的节点从 payload 生成；其他节点可能返回 `raw_text`。 |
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
| <!-- parsing-basis:File-level Gaussian-like writer -->Gaussian 风格文本写出 | `MolOP render_fakeg`; `selected parsed frames`; `synthetic Gaussian-like labels` | 这是 MolOP 的仅写出格式，标题与终止文本由渲染器生成；生成的正常终止行不能独立证明运行过 Gaussian。 |
| <!-- parsing-basis:Structure and SCF energy rendering -->结构与能量写出 | 帧中的 `atoms`、`coords`、`energies.reference_energy` / `total_energy` | 由现有字段生成 Å 坐标和 Eh 能量；规范小数位与标签是写出策略，不是恢复原始精度。 |
| <!-- parsing-basis:Vibrational frequency rendering -->振动数据写出 | `Vibrations` 中的频率、质量、力常数、红外、拉曼和位移字段 | 每组最多三个模式，按已有属性逐行写出。小数值必要时使用科学计数法，保留虚频的负号。 |
| <!-- parsing-basis:Thermochemistry rendering -->热化学数据写出 | `ThermalInformations` 中的总量、修正量和条件，以及优化收敛字段 | 按 Gaussian 风格单位与标签格式化已有热力学和收敛量；缺失值不成为新观测，模板文本不构成源程序熵模型依据。 |
| <!-- parsing-basis:Reparseable frequency and thermochemistry output -->重新读取生成文本 | `render_fakeg()` 生成的频率与热化学区段 | 生成文本可由 Gaussian log 读取器读取频率和热化学字段；仅保留已写出的数据，不保证恢复完整原始日志或所有属性。 |

<!-- parsing-basis:end -->
