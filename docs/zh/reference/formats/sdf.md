# SDF/MOL

<!-- format-support:sdf -->

| 项目 | 值 |
| ---- | -- |
| 格式 ID | `sdf` |
| 扩展名 | `.sdf`, `.sd`, `.mol` |
| 读取 | 是 |
| 写入 | 是 |
| Registry 角色 | Reader、文件 writer、帧 writer |
| 数据层级 | 读取为坐标；写出要求 graph |

基于 RDKit graph 提取和 strict graph writer 语义的 SDF/MOL 结构读写。

MolOP 用 `MolOP_EXPLICIT_H_COUNT` 数据组记录 `[nH]` 和 `[13CH3]` 等原子上的显式氢数，
保持原子编号不变。回读时先核对元素、同位素、形式电荷和相邻原子编号，再恢复显式氢数
和隐式氢设置。其他软件可能会忽略这项标注。

```python
from molop import AutoParser

frame = AutoParser("molecule.sdf")[0][0]
print(frame.rdmol.GetNumAtoms(), frame.rdmol.GetNumBonds())
```

??? example "输出"

    输出原子数和键数，例如水分子为 `3 2`。

直接转换时，MolOP 沿用读取到的 RDKit 分子图，保留同位素和立体化学信息。
RDKit 写出时会携带分子标题和常规 SD 数据字段。修改结构后重建分子图或切换后端时，
请重新核对这些字段。每条 SDF 记录都以一个 `$$$$` 结束。
单个 MOL 区块可以省略分隔符。多个 MOL 区块连写时如果缺少分隔符，
读取器会报告格式错误，以免漏掉后续结构。

用 `frame.to_population_embedded_SDF_block()` 嵌入布居、键级或 NMR 屏蔽数据时，
MolOP 会先核实分子图的原子顺序。顺序无法确认时，方法会抛出 `ValueError`。
键级按图中已有化学键的顺序写入 `bond.dprop.*` 字段。实测零值写作 `0`，
缺失值写作 `n/a`。读回后可用 RDKit 的 `bond.HasProp(name)` 判断该键是否有观测值。

读取 `atom.dprop.*` 和 `bond.dprop.*` 时，MolOP 会检查整列长度和数值。
若条目数与原子数或键数不符，或含有无法解析的数值、`NaN` 或无穷大，
MolOP 仅在分子上保留原始 SD 字段。默认的 `n/a` 和在列首用方括号声明的缺失标记均有效。
在 `atom.prop.*` 和 `bond.prop.*` 字符串列中，只有条目数比原子数或键数多一项时，
首项才可能是缺失标记。例如，三个原子的 `[H] n/a [Cl-]` 会保留首尾标签，只有中间一项缺失。

使用 `engine="openbabel"` 写出时，MolOP 会把同位素和每个原子上的氢数传给
Open Babel。含配位键的结构使用 V3000，以免把配位键编码计入供体原子的价态。
金属中心的未配对电子数由 `atom.iprop.MOLGR_METAL_UNPAIRED_ELECTRONS`
保存。读取程序若忽略这个字段，就可能漏掉高自旋金属的未配对电子。
直接在 RDKit 与 Open Babel 之间转换时保留原始坐标精度，写入文件后精度取决于输出格式。

部分 Open Babel 版本写出的 SDF 记录可能含有无效的键索引，或遗漏电荷。
MolOP 会回读记录，核对原子种类、同位素、形式电荷、连接关系和自旋计数。
如果核对失败，MolOP 会发出 `UserWarning`，改用 RDKit 写出该分子。
Open Babel 写出时直接抛出的异常仍会传给调用方。

用 RDKit 导出 MolGR 重建的分子图时，MolOP 会保留原始键级。
`atom.prop.MolOP_ATOM_STEREO` 记录重建的立体中心、输入图中的配位立体中心，以及
三维分子图中明确标记的四面体中心。回读时，配体顺序一致才会采用该记录。
对于三维分子图，`MolOP_DOUBLE_BOND_STEREO` 还会记录已标记的双键构型和参考原子。
采用相对顺反标记时，即使没有三维坐标，SDF 和 V3000 拓扑也会记录所选的两个参考原子。
读取时，MolOP 会先核对双键两端的原子和局部配体列表。
如果三维构象与显式标记不一致，MolOP 会同时保留标记与原始坐标。
再次导出 SDF 或 V3000 拓扑时，MolOP 会根据当前分子图更新配位构型和未配对电子数。
其他软件可能忽略这些 SD 字段，仅按坐标判定立体构型。

金属中心的未配对电子数来自 MolGR 的原子属性，计入 `formal_num_radicals`。
孤立原子的未配对电子数或超过两个的未配对电子可能在连接表中丢失，
MolOP 将这些数值写入 `atom.iprop.MOLGR_UNPAIRED_ELECTRON_COUNT`。
设各原子上的未配对电子数之和为 `N`。默认多重度是 `N + 1`。若分子声明了更低的
多重度 `M`，MolOP 在 `MolOP_COUPLED_SPIN` 中写入 `M N`，不改变各原子的电子数。
例如 `1 2` 表示两个未配对电子耦合成单重态。回读时，电子数之和必须吻合，
`M` 必须是正整数，且与 `N + 1` 同奇偶。单独导出的 V3000 拓扑块用同名数据组保存这两个数。
其他软件若丢弃这些属性，回读时立体化学或多重度可能改变。

| 特性 | 支持程度 | 支持范围 | 明确边界 |
| ---- | -------- | -------- | -------- |
| <!-- feature-area:Reader -->读取 | 已支持 | SDF/MOL block 解析为原子、坐标、键、形式电荷、自由基、总电荷和自旋多重度字段。 | 任意 SD 属性不保证往返保留。 |
| <!-- feature-area:Writer graph policy -->分子图与写出 | 已支持 | SDF 文件/帧 writer 要求 graph-capable 输入，默认 strict graph 语义，并支持 RDKit/OpenBabel 渲染后端。 | 当不存在 coords-only SDF writer 时，coords-only override 会被拒绝。 |
| <!-- feature-area:Registry conversion -->格式转换 | 已支持 | 已解析结构可以通过 codec registry 转换为 SDF。 | 转换质量取决于已恢复或已转换的 graph 数据。 |

## 属性来源与读取约定

<!-- parsing-basis:start -->

下表说明文件中的信息如何对应 MolOP 数据。公共单位、编号和缺失值说明见
[数据容器与跨 QM 语义](../data_model.md)。

参考资料：[RDKit 文件接口](https://www.rdkit.org/docs/source/rdkit.Chem.rdmolfiles.html)。

| 属性 | 文件标记或数据来源 | 读取或写出约定 |
| ---- | ------------------ | -------------- |
| <!-- parsing-basis:Reader -->读取 | MOL 计数、原子与键区块；`M CHG`、`M RAD`；`$$$$` 分隔符 | 提取原子、Å 坐标、键、形式电荷/自由基及标题；总电荷求和、多重度=自由基数+1 属于 MolOP 投影，不是自旋观测值；不映射任意 SD 属性。 |
| <!-- parsing-basis:Writer graph policy -->分子图与写出 | 已有或恢复的分子图；RDKit `SDWriter.GetText` / Open Babel SDF 写出接口 | 从带图结构的分子生成，原子/键编码由 RDKit/Open Babel 后端决定；仅坐标输入的拓扑恢复是另一项 MolOP 操作。 |
| <!-- parsing-basis:Registry conversion -->格式转换 | `选定帧的分子图、坐标与写出参数` | 转换依据现有图、坐标及写出参数，不产生新的 QM 属性观测依据。 |

<!-- parsing-basis:end -->
