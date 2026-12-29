# SDF/MOL

<!-- format-support:sdf -->

| 项目 | 值 |
| ---- | -- |
| 格式 ID | `sdf` |
| 扩展名 | `.sdf`, `.sd`, `.mol` |
| 读取 | 是 |
| 写入 | 是 |
| 注册角色 | 读取、文件写出、单帧写出 |
| 数据层级 | 分子图和坐标 |

MolOP 直接读取 SDF/MOL 的原子表和键表。`M  CHG`、`M  RAD` 及对应的
V3000 字段提供形式电荷和局部自旋。单重态 `RAD=1` 与三重态 `RAD=3`
保留不同的多重度。显式零价态会阻止读取器自动补氢。

当共线或重合的坐标无法表示手性和双键构型时，MolOP 会用附加记录保存明确指定的构型。
V2000 原子映射编号超出列宽时，解析会报错。较长编号请使用 V3000。

`MolOP_AROMATIC_BONDS` 按从 1 开始的原子编号记录芳香键两端。连接表可以使用
交替单双键，让其他软件也能读出吡咯氮上的氢。MolOP 会检查当前连接表的芳香性，
仅在记录仍与环结构一致时恢复芳香键。源文件直接写出的单双键仍按原键级读取。

`MolOP_EXPLICIT_H_COUNT` 记录 `[nH]` 和 `[13CH3]` 等原子上的括号氢数，
保持原子编号不变。RDKit 把计数写进连接表的数据组，Open Babel 使用同名 SD 字段，
每行以从 1 开始的原子编号开头。回读时，MolOP 核对元素、同位素、形式电荷、相邻原子
和当前价态，再恢复括号氢数与隐式氢设置。其他软件可能会忽略这项标注。

用 `AutoFileParser("molecule.sdf")[0]` 可以读取文件中的第一条记录。
下面在内存中生成一条乙醇的 SDF 记录，读回后核对分子图。

```python
from molop import AutoTextParser

ethanol = AutoTextParser("CCO ethanol\n", parser_detection="smi")[0]
frame = AutoTextParser(ethanol.format_transform("sdf"))[0]
print(frame.rdmol.GetNumAtoms(), frame.rdmol.GetNumBonds())
```

??? example "输出示例"

    ```text
    3 2
    ```

直接转换时，MolOP 沿用读取到的 RDKit 分子图，保留同位素和立体化学信息。
RDKit 写出时会携带分子标题和常规 SD 数据字段。修改结构后重建分子图或切换后端时，
请重新核对这些字段。每条 SDF 记录都以一个 `$$$$` 结束。
单个 MOL 区块可以省略分隔符。多个 MOL 区块连写时如果缺少分隔符，
读取器会报告格式错误，以免漏掉后续结构。

V2000 和 V3000 的键类型、原子编号必须是完整的整数。键类型 `+2` 表示双键，
`2x` 会触发格式错误。RDKit 写出含氢键的结构时使用 V3000。
如果键型在 SDF 中无法保留，例如 `[Mo]$[Mo]` 中的四重键，`check_export("sdf")`
会指出键编号和类型，写出也会失败。

## 写出分子图和指定属性

帧中已有[完整的分子图](cml.md#graph-inputs)时，写出不要求坐标。
需要推断成键时，帧中必须提供元素、笛卡尔坐标、电荷和自旋多重度。

`frame.format_transform("sdf")` 默认写出分子图及图中已有的 SD 属性。使用 RDKit 时，可按需传入
`embed_populations=True`、`embed_bond_orders=True` 或 `embed_nmr=True`，分别附加帧中已有的
布居、键级或 NMR 屏蔽数据。缺少某项数据时会跳过该项。`to_population_embedded_SDF_block()` 和
`to_population_embedded_SDF_file()` 保留原有用法，默认开启这三项。

如果单个晶胞缺少完整的有限分子图，`check_export("sdf")` 会根据已有的跨胞键报告缺少 `graph`。
若只有坐标和晶胞，`format_transform(check, return_report=True)` 才会搜索周期性接触并报告成图问题。
此时 `to_population_embedded_SDF_block()` 返回空字符串，`to_population_embedded_SDF_file()` 抛出 `ValueError` 并保留目标文件原有的内容。

写入属性前，MolOP 会核对 `source_to_topology_atom_permutation`。无法确认原子顺序时会抛出 `ValueError`。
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
`MolOP_DOUBLE_BOND_STEREO` 记录已标记的双键构型和参考原子。
对于可能出现顺反异构但未指定构型的双键，连接表用交叉双键避免读者依据图形误判。
附加字段区分原图未指定构型（`NONE`）和明确标为未知（`ANY`）的情况。
例如，`CC=C/C=C/C` 中只有第二条双键指定了构型。
采用相对顺反标记时，即使没有三维坐标，SDF 和 V3000 拓扑也会记录所选的两个参考原子。
读取时，MolOP 按双键两端的原子及各自的配体核对记录，允许连接表中的键行重新排序。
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

## 属性来源与读取约定

<!-- parsing-basis:start -->

字段、单位和索引规则见[公共数据模型](../data_model.md)，文件接口见
[RDKit 文档](https://www.rdkit.org/docs/source/rdkit.Chem.rdmolfiles.html)。

| 属性 | 文件标记或数据来源 | 读取或写出约定 |
| ---- | ------------------ | -------------- |
| <!-- feature-area:Reader --><!-- parsing-basis:Reader -->读取 | 原子表、键表、`M  CHG`、`M  RAD` 和 SD 属性 | 读取时汇总形式电荷，按已有的自旋记录确定多重度。普通 SD 属性可用 `frame.rdmol.GetProp(name)` 读取。 |
| <!-- feature-area:Writer graph policy --><!-- parsing-basis:Writer graph policy -->写出 | RDKit 或 Open Babel | 每个分子有一张连接表和一个 `$$$$` 分隔符。用 RDKit 可以附加布居、键级或 NMR 数据。 |
| <!-- feature-area:Registry conversion --><!-- parsing-basis:Registry conversion -->格式转换 | 已有分子图，或帧中的几何结构与电子态 | `check_export` 选择 `graph` 或 `infer`。需要重建时，请检查 `format_transform(check, return_report=True)` 返回的结果。 |

<!-- parsing-basis:end -->
