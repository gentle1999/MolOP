# Gaussian 输入

<!-- format-support:gjf -->

| 项目 | 值 |
| ---- | -- |
| 格式 ID | `gjf` |
| 扩展名 | `.gjf`, `.gif`, `.com`, `.gau`, `.gjc` |
| 读取 | 是 |
| 写入 | 是 |
| 注册角色 | 读取、文件写出、单帧写出 |
| 数据层级 | 坐标和计算设置 |

MolOP 可以读写 Link0、计算路线、标题、分子规格、Link1 任务和附加区段。
从已有帧创建计算输入时，需要元素、坐标、电荷和自旋多重度。
缺少电荷或多重度时，可以在写出时传入 `charge=` 或 `multiplicity=`。

下载 [ORCA 水分子示例](../../../assets/examples/water_mp2.out)，在同一目录中运行以下代码，
查看 Gaussian 输入文件的前四行。

```python
from molop import AutoParser

frame = AutoParser("water_mp2.out", n_jobs=1)[0][-1]
rendered = frame.format_transform(
    "gjf",
    link0_commands={"nprocshared": "16", "mem": "32GB"},
    route_section="#p wb97xd/def2tzvp opt freq",
    title_card="optimization and frequency",
    coords_type="cartesian",
    chk=True,
)
print("\n".join(rendered.splitlines()[:4]))
```

??? example "渲染结果前缀"

    ```text
    %nprocshared=16
    %mem=32GB
    %chk=optimization and frequency.chk
    #p wb97xd/def2tzvp opt freq
    ```

## 选择计算路线和几何来源

- 可以传入原生 `route_section`，也可同时指定 `method` 和 `basis_set` 新建任务。
  新任务的 `task` 默认为 `"sp"`。新任务会清除继承的检查点指令和附加区段，
  需要的 Link0 设置请重新指定。
- 没有传入新设置时，写出器可复用帧中的 Gaussian 计算路线。缺少路线或只含 `#p`
  等标记时，写出模式为 `template`。可用 `frame.check_export("gjf").writer_modes`
  查看模式，提交计算前请补全路线。写出器不检查具体 Gaussian 版本的兼容性。
- `molecule_specifications=` 可提供含电荷和多重度的 Gaussian 分子规格。
  显式指定 `Geom=Check` 或 `Geom=Checkpoint` 时，坐标来自检查点，仍需提供电荷和多重度。
  `Geom=AllCheck` 还会从检查点获取标题和电子态。这几种路线不能与
  `molecule_specifications` 中的显式坐标或 `add_gjf_connectivity=True` 同用。

用显式坐标替换分子规格时，写出器会移除继承的检查点几何选项。
如果用帧中的笛卡尔坐标新建分子规格，从 `keywords` 提取的路线也会移除这一选项。
当 `qm_software` 为 Gaussian，或者程序名为空且 `keywords` 以 `#` 开头时，才会提取路线。
`Guess=Read` 等其他指令仍可能需要检查点。

| 特性 | 支持程度 | 支持范围 | 明确边界 |
| ---- | -------- | -------- | -------- |
| <!-- feature-area:Fixture parse/render inventory -->输入结构与写出 | 部分支持 | 读取和规范化写出 Link0、Route、标题、分子规格及附加区段。 | 未识别的选项可保留原文，但不保证所有 Gaussian 输入语法及版本兼容性。 |
| <!-- feature-area:Route semantics -->Route 计算设置 | 部分支持 | `model_chemistry` 记录模型化学，其他共享字段记录任务类型、色散、溶剂化、布居请求和 HF 处理。 | `functional` 只为 DFT/hybrid/double-hybrid 语义填充；未识别的 Gaussian 方法关键字可能保留为 raw 或非结构化。 |
| <!-- feature-area:Molecule specification -->分子规格 | 部分支持 | Cartesian、整数 Cartesian、Z-matrix 变量、free delimiters、fragments 和非法 domain 诊断。 | 只支持下表列出的分子规格语法；未覆盖所有 ONIOM/MM 扩展。 |
| <!-- feature-area:Additional sections -->附加输入区段 | 部分支持 | 连接表、ModRedundant、GIC、NBO、结构化渲染和混合区段诊断。 | 混合 GIC/ModRedundant 区段按设计回退到 unknown，并保留诊断。 |
| <!-- feature-area:Link1, includes, and writer options -->Link1、外部引用与写出选项 | 部分支持 | Link1 使用原文精确 span，并校验空行；支持 Geom=AllCheck 和转换时 checkpoint 传播。 | `@include` 涉及多个 source artifact，当前单 artifact `SourceSpan` 无法无歧义表达，因此 parser 以 `MOL.PARSE.GJF_INCLUDE_PROVENANCE_UNSUPPORTED` 明确拒绝；并非所有 Gaussian writer 选项都已覆盖。 |

新建任务可传入 `method`、`basis_set` 和 `task`，详见[通用计算设置](../../guides/conversion.md)。
例如 `method="PBE0", basis_set="def2-TZVP", task="gradient"` 会生成
`#p PBE1PBE/Def2TZVP Force`。读取 `Force` 时，公共任务类型为 `gradient`，
原关键词仍在 `source_keywords` 中。显式的 `charge` 和 `multiplicity` 只影响这次输出。

## 连接表

`Geom=Connectivity` 指定的连接表保存在 `frame.gaussian_connectivity` 中。
`atoms` 记录原子的元素顺序，`bonds` 是从零开始的 `(i, j, order)` 元组序列。
原文件的编号从 1 开始，每对原子只需在一端列出一次。

在电荷、自旋和原子价态足以确定完整图时，`topology_reconstruction_status`
为 `"provided"`。分数键级、未确定的原子电荷或不完整的价态只保留在原连接表中。
例如 `1.5` 不会自动解释为芳香键。

`add_gjf_connectivity=False` 是默认值，已有的原生连接段会保留。设为 `True`
时，写出器优先使用显式连接段或键级完整的已存表，统一写出一个路由选项和一份表。
没有可用表时才尝试从分子图生成。替换分子规格时请同时提供匹配的连接表，
或提供能生成连接表的结构。连接表本身无法表达配位方向、氢数或立体构型。

## Gaussian 输入能力覆盖矩阵

下表中的“原文保真”表示能否在解析后保持原始顺序、空白、换行和 token 表示重新输出，
不等同于结构化字段是否保存了同一计算含义。

| Gaussian 输入能力 | 解析 | 结构化语义 | 规范化渲染 | 原文保真 | 当前边界 |
| ----------------- | ---- | ---------- | ---------- | -------- | -------- |
| Link0 `%key=value` | 支持 | 部分 | 支持 | 不支持 | 保存为有序 `GJFLink0Command`；CPU 和 memory 可投影为资源请求，其他 key 不做专用校验。 |
| `%chk` / `%oldchk` 渲染覆盖 | 不适用 | 支持 | 支持 | 不适用 | `chk`、`old_chk` 在临时 Link0 副本末尾追加，不替换或去重已有同名指令。 |
| 单行和多行 route section | 支持 | 部分 | 支持 | 不支持 | route 会归一化为以 `#` 开头的文本；原始折行、空白和 token 大小写不保证保留。 |
| method / functional / basis | 部分 | 部分 | 支持 | 不适用 | 识别 HF、DFT/hybrid/double-hybrid、部分 post-HF 和常见基组；词表外内容仍保留在 route，但可能没有结构化字段。 |
| OPT / FREQ / SP / IRC / scan 等任务 | 部分 | 部分 | 支持 | 不适用 | 常见 job type 和已覆盖参数进入 `task_requests`；Gaussian 全部任务组合未穷举。 |
| `Opt(...)` 选项 | 部分 | 部分 | 支持 | 不适用 | 覆盖 TS、CalcFC、ReadFC、ModRedundant、MaxCycles、coordinate system 等已建模选项。 |
| `Freq(...)` 选项 | 部分 | 部分 | 支持 | 不适用 | 覆盖 anharmonic、projected、hindered rotor、VCD/ROA/Raman、温压和 atom selector 等已识别选项；不执行任务兼容性检查。 |
| TD、SCRF、Pop、Geom 选项 | 部分 | 部分 | 支持 | 不适用 | 已识别选项进入对应语义容器；未识别参数仍在 raw route 中。 |
| title card | 支持 | 支持 | 支持 | 不支持 | 最多五行；模型会清理规定的非法字符，空标题渲染时使用文件名或 `title`。 |
| 电荷与自旋多重度 | 支持 | 支持 | 支持 | 不支持 | 单 fragment 和多 fragment charge/multiplicity 均有结构化模型，输出统一使用规范空白。 |
| 笛卡尔坐标 | 支持 | 支持 | 支持 | 不支持 | 支持整数、小数、科学计数法和冻结标记 `-1`、`0`。默认写出六位小数，若会损失精度则使用至多 15 位有效数字。 |
| [坐标单位](https://theochem.mercer.edu/chm295/g09ur/k_units.htm) | 支持 | 支持 | 支持 | 不支持 | 模型用 Å 和度表示分子几何。写出时按目标 Route 的 `Units` 换算距离和角度，例如 `Units=(AU,Rad)` 使用 bohr 和弧度。附加输入区的数值不会随 Route 自动换算。 |
| atom label、atom type、原子电荷和参数 | 部分 | 部分 | 部分 | 不支持 | 保存 Gaussian atom specification 的 label、type、charge、`(...)` 参数和 frozen tag；未覆盖所有 ONIOM/MM 扩展语法。 |
| dummy atom 和 ghost atom | 部分 | 部分 | 部分 | 不支持 | 输入中保留 `X`、`X1`、`Bq` 和 `He-Bq` 等中心，真实原子和坐标数组排除这些中心。此时不支持在笛卡尔坐标和内坐标之间自动转换。 |
| 数值 Z-matrix | 支持 | 支持 | 支持 | 不支持 | 支持普通 dihedral 和尾部 `0/1` alternate-angle 标记，并校验长度、角度和引用 domain。 |
| Z-matrix 变量 | 部分 | 部分 | 部分 | 不支持 | 带标签或无标签的变量区段可用 `R 1.2` 或 `R=1.2` 赋值。变量在解析时替换为数值，写出时不恢复原变量名。 |
| free-format 坐标分隔符 | 部分 | 部分 | 支持 | 不支持 | 已覆盖逗号、tab 和 `/` 等形式；输出统一为空格分隔。 |
| 笛卡尔坐标与内坐标互转 | 不适用 | 支持 | 部分 | 不适用 | 转换含虚原子或幽灵原子的结构会抛出 `ValueError`。生成 Z 矩阵时，若坐标被冻结或参考原子共线，请保留笛卡尔坐标。 |
| 多片段分子 | 部分 | 支持 | 支持 | 不支持 | 每个原子须声明 `Fragment=n`，片段编号从 1 开始且连续。片段交错时保留原子顺序，Z 矩阵可以跨片段引用原子。 |
| [检查点几何](https://gaussian.com/geom/) | 支持 | 部分 | 部分 | 不支持 | `Geom=AllCheck` 省略标题、电荷、多重度和坐标。`Geom=Check` 或 `Geom=Checkpoint` 保留标题、电荷和多重度，省略坐标。MolOP 不读取外部二进制检查点。 |
| `Geom=Connectivity` | 支持 | 部分 | 支持 | 不支持 | 保留原子对和键级。写出时规范化编号、顺序和数字格式。 |
| ModRedundant | 部分 | 部分 | 支持 | 不支持 | 支持已识别的行结构；复杂或未知命令可能作为 unknown/raw additional section。 |
| GIC | 部分 | 部分 | 支持 | 不支持 | 解析 label、options、function、arguments 和 standalone action；不声明完整 Gaussian GIC grammar。 |
| `$NBO ... $END` | 部分 | 部分 | 支持 | 不支持 | 保存 header、commands 和 footer；NBO 命令内容不做进一步语义验证。 |
| Gen/GenECP、自定义基组和其他附加输入 | 部分 | 不支持 | Raw | 部分 | route 可识别 `Gen` / `GenECP`；具体基组/ECP 文本通常作为 unknown additional section 保存和输出。 |
| 混合或未知 additional section | 支持 | 不支持 | Raw | 部分 | 混合 GIC/ModRedundant 会降级为 unknown 并产生 diagnostic；raw 内容可输出但不解释。 |
| `--Link1--` 多任务 | 支持 | 支持 | 支持 | 部分 | 使用精确 source span 分帧并要求 separator 前有空行；文件 writer 使用规范 separator 合并 frame。 |
| Link1 checkpoint 传播 | 不适用 | 部分 | 支持 | 不适用 | 批量/多帧写出可生成 `%chk` / `%oldchk` 链；文件命名和输出目录遵循通用转换参数。 |
| `@include` | 不支持 | 不支持 | 不支持 | 不支持 | 因缺少多 artifact provenance 模型，disk 和 memory parser 都明确拒绝，不递归读取 include。 |
| 从通用坐标 frame 构建 GJF | 不适用 | 部分 | 支持 | 不适用 | 从 `atoms`、`coords`、charge、multiplicity 构建单 fragment Cartesian molecule block；计算 route 应由调用方提供。 |
| Gaussian 版本和关键词兼容性 | 不支持 | 不支持 | 不支持 | 不适用 | `qm_software_version` 记为 `Any`，不判断 route 是否被特定 Gaussian 版本接受。 |

当前 GJF writer 是 **canonical writer**：适合构建和规范化 Gaussian 输入，不是
**source-preserving editor**。需要只修改一个字段且保持其余输入逐字不变时，不应依赖
`parse -> render` 作为无损编辑流程。

## 属性来源与读取约定

<!-- parsing-basis:start -->

下表说明文件中的信息如何对应 MolOP 数据。公共单位、编号和缺失值说明见
[数据容器与跨 QM 语义](../data_model.md)。

参考资料：[Gaussian 输入格式](https://gaussian.com/input/)。

| 属性 | 文件标记或数据来源 | 读取或写出约定 |
| ---- | ------------------ | -------------- |
| <!-- parsing-basis:Fixture parse/render inventory -->输入结构与写出 | `%Link0`; `# route`; `title`; `charge/multiplicity`; `molecule and trailing sections` | 读取 Link0、Route、标题、电荷、多重度、分子规格和附加区段；写出时规范化空白与坐标格式，不检查 Gaussian 版本兼容性。 |
| <!-- parsing-basis:Route semantics -->Route 计算设置 | `HF/DFT/post-HF method/basis tokens`; `Opt/Freq/TD/SCRF/Pop` | 按有限词表生成方法、任务、资源、激发态、布居和溶剂请求；请求不等于结果，未知选项保留原文。 |
| <!-- parsing-basis:Molecule specification -->分子规格 | `Cartesian or Z-matrix records`; `variables`; `fragment charge/spin pairs` | 保留分子规格、片段、标签、dummy/ghost、冻结标记；仅在支持的内坐标情形生成笛卡尔坐标，长度 Å、角度为度。 |
| <!-- parsing-basis:Additional sections -->附加输入区段 | `Geom=Connectivity`、`ModRedundant/GIC records`、 `$NBO ... $END`、 `trailing blocks` | 将支持的附加节归入类型化输入对象；混合或未识别语法保留为未知并给出诊断，不补造输出属性。 |
| <!-- parsing-basis:Link1, includes, and writer options -->Link1、外部引用与写出选项 | `--Link1--`; `blank-line boundaries`; `%chk/%oldchk`; `@include`; `Geom=AllCheck` | 按原文区间划分步骤；检查点链和输出路径由写出策略决定；不自动展开外部文件；遇到 @include 会报告不支持。 |

<!-- parsing-basis:end -->
