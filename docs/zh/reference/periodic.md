# 周期结构与跨晶胞成键

同一对原子可以通过不同晶胞像相连。只记录原子编号会把这些近邻合并，算错配位数。
MolOP 在每条周期键上记录终点的晶胞平移。下面用一个只有两个原子的一维晶胞说明如何计算配位数、辨别有限分子和无限链，再把结果写回帧。
也可以直接对照三幅结构图，查看[聚乙炔链](#polyacetylene)、[二维三嗪骨架](#ctf-fum)和[三维联苯网络](#biphenyl-network)如何跨胞连接。

## 从帧取得结构

[CP2K 输入](formats/cp2kinp.md)、[CP2K 输出](formats/cp2kout.md)和 VASP 的
[POSCAR / CONTCAR](formats/poscar.md)、[XDATCAR](formats/xdatcar.md)、
[OUTCAR](formats/vaspout.md)、[vasprun.xml](formats/vasprun.md) 共用这些接口。
声明了 `Lattice` 或 `pbc` 的[扩展 XYZ](formats/xyz.md) 帧也提供这些接口。
普通 XYZ 保持分子帧模型。混合轨迹可用 `getattr(frame, "periodic_cell", None)` 逐帧检查。
晶胞可能随步数改变。对轨迹应逐帧取值。

| 入口 | 返回值 | 使用条件 |
| --- | --- | --- |
| `frame.periodic_cell` | `PeriodicCell`，包含晶格矢量和周期方向 | 缺少晶格矢量时返回 `None`。 |
| `frame.periodic_structure` | `PeriodicStructure`，保存源文件顺序的原子、笛卡尔坐标、晶胞、逐原子属性和周期键 | 缺少晶胞或原子位置时返回 `None`。 |
| `frame.fractional_coords` | 未折回的分数坐标数组 | 缺少晶胞或坐标时返回 `None`。 |
| `frame.periodic_bonds` | 由 `PeriodicBond` 组成的元组 | 读取文件时默认为空元组。 |
| `frame.periodic_topology` | `PeriodicTopology`，按晶胞像区分近邻 | 需要完整结构。指定或推断成键关系前，每个原子各自独立。 |

`frame.cell`、`frame.pbc`、`frame.atoms` 和 `frame.coords` 依旧可读写。
`frame.periodic_cell` 和 `frame.periodic_structure` 每次都从当前帧生成独立快照。
`PeriodicCell` 允许重新赋值并校验新值。`PeriodicStructure` 的字段不能直接重新赋值，
其中的数组和嵌套位点属性仍可原地修改。用 `model_copy(update=...)` 可以在替换字段时重新校验。
快照的改动不会自动写回帧。能量、力、应力和来源记录仍由帧保存。
CP2K 日志中只有晶胞和能量的计算步仍可查晶胞体积，原子位置需从同一步的轨迹取得。

## 构建晶胞和结构

晶胞矩阵 `H = cell.vectors` 的三行依次是 a、b、c。分数坐标 `S` 和笛卡尔坐标 `R` 都按行排列，满足 `R = S @ H`。
`PeriodicStructure(...)` 接受笛卡尔 `coords`，也可用 `from_fractional(...)` 从分数坐标构建。
两种方式都只存一份笛卡尔坐标。裸长度数值按 Å 解释，带单位的长度会换算到 Å。
只有晶胞参数时，可用 `PeriodicCell.from_parameters(lengths=[3, 3, 12], angles=[90, 90, 120])`。
角度默认用度，省略时三个角均为直角。构造出的右手晶胞将 a 置于 x 轴正向，b 置于 xy 平面。
若要保留文件中晶胞的空间朝向，请直接传入三个矢量。

下面的两个碳原子沿 a 方向相距 1 Å。原子 0 在左右两侧各有一个原子 1 的像，因此配位数为 2。

```python
from molop import PeriodicCell, PeriodicStructure

cell = PeriodicCell(
    vectors=[[2, 0, 0], [0, 8, 0], [0, 0, 8]],
    pbc=(True, False, False),
)
s = PeriodicStructure.from_fractional(
    atoms=["C", "C"],
    cell=cell,
    fractional_coords=[[0.05, 0, 0], [0.55, 0, 0]],
    site_properties={"label": ["A", "B"]},
)
chain = s.with_inferred_bonds(cutoff=1.05)
graph = chain.topology
print([(b.j, b.image_shift) for b in graph.neighbors(0)])
print(graph.coordination(0), graph.components[0].kind, graph.dimensionality)
```

??? example "输出"

    ```text
    [(1, (-1, 0, 0)), (1, (0, 0, 0))]
    2 chain 1
    ```

`cell.pbc` 的三个布尔值依次对应 a、b、c。单独构造 `PeriodicCell` 时默认三维周期。
`(False, False, False)` 表示有边界框、三个方向均不重复。`None` 表示周期方向未知。
此时仍可换算坐标和计算晶胞参数，折回、最短像和自动成键则需要先指定周期方向。

| 操作 | 约定 |
| --- | --- |
| `cell.lengths`、`cell.angles`、`cell.volume` | 边长用 Å，角度按 α(b,c)、β(c,a)、γ(a,b) 排列，单位为度。体积取正值，单位为 Å³。 |
| `cell.reciprocal_vectors` | 倒格矢按行排列，满足 `H @ B.T = 2π I`。 |
| `cell.to_fractional(coords)`、`cell.to_cartesian(frac)` | 保留晶胞外的位置，分数坐标无量纲。 |
| `s.distance(i, j)`、`s.displacement(i, j)` | 默认在周期方向寻找最短笛卡尔位移，适用于斜晶胞。传 `mic=False` 可按原坐标计算。 |
| `s.bond_vectors`、`s.bond_lengths` | 按 `s.periodic_bonds` 的顺序返回每条键指向指定晶胞像的向量和长度。一个原子对可以对应多个像。 |
| `cell.minimum_image_with_shift(delta)` | 同时给出最短位移和对应的整数平移，满足 `image = delta + shift @ H`。 |

## 指定跨晶胞键和判断维度

`PeriodicBond` 中的原子索引从 0 开始。键向量为
`R[j] + image_shift @ H - R[i]`。一条键反向时交换两个端点，同时将平移取负。
同一条无向键只存一次，`graph.neighbors(i)` 返回所有从 i 出发的有向键。
同一原子可连接到自身的其他晶胞像，这条键对配位数贡献 2。
非周期方向的平移必须为零，未知周期方向只允许零平移。

沿用上例的 `s`，仅保留跨晶胞的那条键。原子 0 和左侧的原子 1 构成一个有限二聚体。

```python
from molop import PeriodicBond

edge = PeriodicBond(i=0, j=1, image_shift=(-1, 0, 0), bond_order=1)
pair = s.with_bonds([edge])
print(edge.displacement(pair.coords, pair.cell).m_as("angstrom").tolist())
print(pair.topology.coordination(0), pair.topology.components[0].kind)
```

??? example "输出"

    ```text
    [-1.0, 0.0, 0.0]
    1 molecule
    ```

沿键走一圈回到相同原子编号时，若累计平移不为零，就到达了另一个晶胞中的同一原子。
`graph.components` 对每个 `PeriodicComponent` 计算这些平移向量的秩。
`dimensionality` 为 0、1、2、3 分别对应 `molecule`、`chain`、`layer`、`network`。
图的维度取所有分量中的最大值，`component.atom_indices` 列出该分量包含的原子。

对于无限高分子链，单胞只需保存链的一段。上例的两条键连成 A₀ → B₀ → A₁，
走完后沿 a 方向前进一个晶胞。扩胞只会延长这段链，首尾仍然跨胞相接。
对于有限分子，即使一条键跨越了边界，也能沿键平移原子，把整条分子放回连续的坐标空间。
这时可在确认电荷和多重度后用 MolGR 重建有限分子图。直接把无限链的单胞坐标交给
MolGR 会遗漏相邻晶胞中的成键对象。

`s.infer_bonds()` 返回键元组，`s.with_inferred_bonds()` 返回新结构。
默认截断距离为 RDKit 给出的两个原子的共价半径之和乘 `scale`，默认系数为 1.2。给出 `cutoff` 后所有原子对共用这个距离。
搜索会保留截断距离内的不同晶胞像并跳过重合点。推断出的键级均为 1，金属、离子体系和配位化合物需要结合化学环境核对。
已有键级时用 `s.with_bonds(...)` 明确指定。读取拓扑不会触发自动成键。

## 用 MolGR 重建周期键和键级

三幅图中，绿色虚线标出晶胞边界，深色原子属于中心胞，浅色原子属于邻胞。橙色粗线标出跨胞键。
同一条跨胞键在相对的边界上各画一次，`periodic_bonds` 只存一次。点击图片可以放大查看。

### 一维聚乙炔链 {#polyacetylene}

要区分高分子链的单键和双键，先确认周期方向，并在输入中显式列出氢原子。
下面的聚乙炔原胞含两个碳和两个氢。两个碳在胞内相距 1.34 Å，跨胞相距 1.46 Å。
`reconstruct_periodic_bonds()` 自动扩胞，用临时氢原子封端，再把中心胞的成键关系和键级映射回输入结构。

[![聚乙炔的中心胞及左右邻胞。碳 0 与同胞的碳 1 以双键相连，与左侧的碳 1 以单键相连。](../../assets/examples/polyacetylene.svg)](../../assets/examples/polyacetylene.svg)

从中心胞的 C₀ 出发，右上方的 C₁ 在同一胞内，左上方的 C₁ 位于 `−a` 像。
两条键的原子编号都为 `(0, 1)`，平移和键级却不同。[下载聚乙炔坐标](../../assets/examples/polyacetylene.xyz)

```python
from molop import PeriodicCell, PeriodicStructure

polymer = PeriodicStructure(
    cell=PeriodicCell(
        vectors=[[2.425613, 0, 0], [0, 12, 0], [0, 0, 12]],
        pbc=(True, False, False),
    ),
    atoms=["C", "C", "H", "H"],
    coords=[
        [0.25, 6, 6],
        [1.393546, 6.698500, 6],
        [0.276839, 4.915332, 6],
        [1.366707, 7.783169, 6],
    ],
)
result = polymer.reconstruct_periodic_bonds(backend="molgr")
print(result.ok, result.converged)
print([(a.repeats[0], a.offset[0], a.cap_count) for a in result.attempts])
recovered = result.require_success()
print([(b.image_shift, b.bond_order) for b in recovered.topology.neighbors(0) if b.j == 1])
```

??? example "输出"

    ```text
    True True
    [(3, 0.0, 2), (3, 0.5, 4), (5, 0.0, 2), (5, 0.5, 4)]
    [((-1, 0, 0), 1.0), ((0, 0, 0), 2.0)]
    ```

第二行依次列出沿 a 的重复次数、切割面平移的晶胞分数和整个团簇的封端氢数。
切到长键时两端共补 2 个氢，切到短键时共补 4 个氢。两种切法在 3 胞和 5 胞都得到跨胞单键、胞内双键。
临时氢只参加有限团簇计算。回映时用两个端点相对于输入坐标的整数平移之差求 `image_shift`，
因此原子可以位于原胞外，编号和逐原子属性保持原样。

### 二维三嗪骨架 CTF-FUM {#ctf-fum}

[![CTF-FUM 沿 c 轴的投影。两个三嗪环通过三段乙烯基桥连接，两条跨胞双键分别通向 +a 和 −b。](../../assets/examples/ctf-fum.svg)](../../assets/examples/ctf-fum.svg)

沿 **c** 轴看第一层，蓝色 N 和深色碳交替组成三嗪环，白点是氢。两个三嗪环之间有三段 `–CH=CH–` 桥。
其中 `14–17` 的双键在胞内，`13–16` 跨到 `+a`，`12–15` 跨到 `−b`。沿键可以走到 **a**、**b** 两个方向的邻胞。
晶胞沿 **c** 也重复，但层间没有共价键。完整的 48 个原子分属两个 `layer` 分量，每个分量的维度都是 2。

[下载双层坐标](../../assets/examples/ctf-fum.xyz)。坐标取自 Ongari 等人发布的
[Materials Cloud 数据集](https://doi.org/10.24435/materialscloud:5q-jt) 中 `16370N2` 的 CP2K 初始结构，
按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 转为扩展 XYZ。图中键级由 MolGR 重建。

### 三维联苯桥连网络 {#biphenyl-network}

[![四面体碳 0 和 1 由联苯桥连接。绿色虚线表示斜原胞，三条跨胞单键分别通向 −a、−b 和 −c。](../../assets/examples/biphenyl-network.svg)](../../assets/examples/biphenyl-network.svg)

这个理想化模型用联苯桥连接四面体碳。原胞含两个四面体碳、八个苯环和 32 个氢。
白点表示氢原子，原胞和浅色的邻胞片段都画出了 C–H 键。
从碳 0 出发，一座桥通向同胞的碳 1，另外三座桥分别通向碳 1 的 `−a`、`−b`、`−c` 像。
跨胞处都是两个苯环之间的单键，三条平移线性无关，整个结构属于一个 `network` 分量。

[下载三维网络坐标](../../assets/examples/biphenyl-network.xyz)。模型按理想键长构建，未经几何优化。
三份扩展 XYZ 都保留晶胞、周期方向和全部氢原子。把文件保存在当前目录后，运行以下代码即可核对维度和跨胞键数。

```python
from molop import AutoFileParser

for name in ("polyacetylene", "ctf-fum", "biphenyl-network"):
    frame = AutoFileParser(f"{name}.xyz")[0]
    structure = frame.reconstruct_periodic_bonds().require_success()
    kinds = [c.kind for c in structure.topology.components]
    crossing = sum(any(b.image_shift) for b in structure.periodic_bonds)
    print(name, kinds, structure.topology.dimensionality, crossing)
```

??? example "输出"

    ```text
    polyacetylene ['chain'] 1 1
    ctf-fum ['layer', 'layer'] 2 4
    biphenyl-network ['network'] 3 3
    ```

### 参数与写回

`molop.reconstruct_periodic_bonds(polymer, ...)` 与结构方法等价，都返回 `PeriodicReconstructionResult`。
帧上的 `frame.reconstruct_periodic_bonds(...)` 默认只在 `result.ok` 为真时更新 `frame.periodic_bonds`。
传 `inplace=False` 可先查看结果。两种调用都不修改有限分子图、能量或力。

| 可选参数 | 默认值 | 作用 |
| --- | --- | --- |
| `backend`、`molgr_backend` | `"molgr"`、`None` | `backend` 取 `"molgr"`，用 `molgr_backend` 选择 `"cpp"` 或 `"python"`。默认先读取帧设置，再读取全局配置。 |
| `repeats` | `"auto"` | 自动选择覆盖所有中心近邻的最小奇数尺寸。也可给三个正奇数作为起始尺寸，如 `(5, 1, 1)`。非周期方向必须为 1。 |
| `termination` | `"auto"` | 根据已知键级、键长和剩余价态估算封端氢数。`"hydrogen"` 每个断键端点补一个氢，`"none"` 保留开口。 |
| `check_convergence` | `True` | 对延展结构比较不同尺寸和可选切口。设为 `False` 时仅计算初始团簇，仍检查局部周期等价性和化学合理性。 |
| `max_sizes`、`max_atoms` | `3`、`2048` | 两个正整数分别限制尝试的尺寸数和单个团簇的原子总数，后者包含封端氢。 |
| `total_charge`、`spin_multiplicity` | 结构为 `0`、`1`，帧沿用自身值 | 指输入晶胞的整数电荷和正整数自旋多重度。复制 n 份时总电荷为 nQ，假定自旋平行排列，多重度为 1 + n(M − 1)，封端氢保持中性。 |
| `cutoff`、`scale` | `None`、`None` | 默认沿用已有的周期连接，非 1 键级作为约束。没有周期键或指定了任一参数时，按几何重新搜索。`cutoff` 为长度，`scale` 为无量纲正数，规则同 `infer_bonds()`。 |

### 大晶胞的原子数限制

`max_atoms=2048` 是 MolOP 给每次 MolGR 调用设置的预算。输入晶胞、复制的原子和临时封端氢都计入其中。
例如，22 个原子的斜向聚合物链沿三个晶格方向跨胞时，完整的 5 × 5 × 5 扩胞在封端前就有 2750 个原子。

对于中性单重态，若 `repeats="auto"` 下初次计算或首次收敛比较需要的完整扩胞超过预算，
MolOP 会保留整个中心胞，沿化学键逐层加入邻居，补齐同一展开晶胞内的小环及其末端原子，再对边界封端。
每个 `result.attempts` 条目的 `shell_depth` 表示扩展的成键邻居层数。此时 `repeats` 只描述覆盖这些原子的范围，
实际送给 MolGR 的原子数看 `atom_count`，其中有 `cap_count` 个临时氢。

指定 `repeats`、带净电荷或多重度大于 1 时始终使用完整晶胞，`shell_depth` 为 `None`。
如需保留更大的完整扩胞，可根据可用内存提高 `max_atoms`。原胞本身或所需的邻居层超过预算时，计算失败并保留原结构。

### 如何判断结果

完全展开的有限分子只需一次计算。延展结构每次在延展方向的两侧各加一层晶胞，或增加一层成键邻居。
对于能移动切口的周期分量，还会改变截断位置。连续两个尺寸下的所有切口必须给出相同的连接、
键级、形式电荷和未配对电子数。通过时 `result.converged` 为 `True`，未通过为 `False`。
无需比较、关闭比较或在扩胞前失败时为 `None`。是否采用结果以 `result.ok` 为准。

如果两个原子或其周期像相距不超过 0.00001 Å，MolOP 会在调用 MolGR 前报告位点重合，以免回映歧义。
每次回映都检查元素、原子顺序、坐标、反向周期键和内部等价原子，并核对封端氢的连接、
原子价、总电荷和未配对电子数。局部芳香环的键级保留为 1.5。二维或三维骨架的孔道边界有时也会被识别为芳香大环。
若孔道周围的大环至少含 12 个原子，且两个不同的五元或六元芳香环之间有一段 `–CH=CH–`，
MolOP 会用 Kekulé 形式核对这段桥连结构的键级。小环保留芳香性，不同截断方式仍须给出一致的键级。
键长也参与筛查。例如，同一对位点的不同像中，
若高键级的键比低键级的键长了 0.05 Å 以上，MolOP 会拒绝这一分配。下例强制每个断键端点只补一个氢，
在短键处截断时可能把单双键判反。即使某次重建返回了候选，原结构也会保留。

```python
trial = polymer.reconstruct_periodic_bonds(termination="hydrogen")
print(trial.ok, trial.converged, trial.structure == polymer)
print(any(a.bonds for a in trial.attempts), bool(trial.issues))
```

??? example "输出"

    ```text
    False False True
    True True
    ```

失败原因见 `result.issues`。逐项查看 `result.attempts` 中的 `bonds`、`formal_charges`、`radicals`、
`issues` 以及 MolGR 返回的 `diagnostics`。成功时 `result.structure` 包含新周期键，
`result.formal_charges` 和 `result.radicals` 按输入原子顺序排列。`require_success()` 在失败时抛出 `ValueError`。

自动封端针对常见主族共价键。对于 C–C、C–N 和 N–N，程序会比较两端各自到同种元素近邻的距离，
结合剩余价态估算可能的多重键。其他键需要提供已知键级才能按多重键封端。
经验阈值附近、离域体系或断键方式不明确时，可能无法确定唯一键级。
金属配位键和反平行自旋耦合超出了这个模型的表达范围。检查失败时先核对氢原子、周期方向、
连接和电子态。已知键级可通过 `with_bonds(...)` 提供。

## 折回、扩胞和写回帧

本例读取一个 POSCAR，第二个原子的分数坐标超出了原胞。
`frame.infer_periodic_bonds(...)` 会替换当前帧的周期键。`wrap()` 只折回周期方向，并同步调整每条键的平移量，保持键向量不变。

```python
from molop import AutoTextParser

frame = AutoTextParser("""Carbon chain
1
2 0 0
0 8 0
0 0 8
C
2
Direct
0.05 0 0
1.55 0 0
""", parser_detection="poscar")[0]
frame.infer_periodic_bonds(cutoff=1.05)
folded = frame.periodic_structure.wrap()
frame.periodic_structure = folded
print(frame.fractional_coords[:, 0].round(2).tolist())
print([b.image_shift for b in frame.periodic_bonds])
larger = folded.supercell((3, 1, 1))
print(len(larger.atoms), len(larger.periodic_bonds), larger.topology.dimensionality)
```

??? example "输出"

    ```text
    [0.05, 0.55]
    [(-1, 0, 0), (0, 0, 0)]
    6 6 1
    ```

`frame.periodic_structure = folded` 要求元素序列与原帧一致，调用者还需保证同种元素之间的顺序不变。
它不重新计算该帧的能量和力。也可通过 `frame.periodic_cell = cell` 一起替换晶格矢量和周期方向。
直接改动帧的元素、物理坐标、晶胞或周期方向后，旧周期键会失效。单纯换算长度单位会保留这些键。

`supercell((na, nb, nc))` 返回独立结构。先按晶胞像排列，c 方向变化最快，再按原子原顺序排列。
扩胞会复制逐原子数据并重算键的端点和跨胞平移。沿非周期方向复制时，各副本之间默认没有连接。
需要检查新接触时，对扩胞结构重新推断。

## 保存与格式转换

`structure.kind_labels` 保存 CP2K 的原子种类标签。`structure.selective_dynamics` 保存 VASP 的逐原子约束，
每个布尔值表示是否允许沿相应晶格矢量移动。`structure.site_properties` 可添加自定义列，每列按原子顺序提供等长、可用 JSON 表示的值。
也可以传入 NumPy 数组，第一维对应原子。结构会复制输入数据。无序集合和带缺失掩码的数组会被拒绝。

沿用上例的 `larger`，可以将晶胞、坐标、逐原子属性和周期键一起保存为 JSON。长度统一用 Å。

```python
from molop import PeriodicStructure

payload = larger.model_dump_json(round_trip=True)
restored = PeriodicStructure.model_validate_json(payload)
print(restored.topology.coordination(0), restored.topology.components[0].kind)
```

??? example "输出"

    ```text
    2 chain
    ```

需要保留计算结果时，继续使用 `frame.model_dump(round_trip=True)` 和 `type(frame).model_validate(...)`。
帧仍使用原先的扁平字段，`periodic_bonds` 和 `site_properties` 只在非空时写入。
`frame.bonds` 和 `frame.rdmol` 继续表示有限分子图，不会混入跨晶胞键。
转换到 XYZ 等分子格式之前，用 `frame.check_export("xyz")` 查看将丢失的字段。

## 写出并读回周期结构

文件、帧和独立结构都支持 `format_transform` 和 `check_export`。
用 [POSCAR](formats/poscar.md) 保存一个构型，用 [XDATCAR](formats/xdatcar.md) 保存轨迹。
用 [CP2K 输入](formats/cp2kinp.md) 保留单轴周期性。`structure_only=True` 生成几何模板，
运行计算前仍需提供电子结构设置。

沿用开头的 `s` 和 `edge`，将胞内键指定为双键，跨胞键保留单键。三种格式都能读回原子位置。
读回后显式推断周期键，可以检查这条链的连通性。

```python
from molop import AutoTextParser, PeriodicBond

alternating = s.with_bonds([edge, PeriodicBond(i=0, j=1, bond_order=2)])
for target in ("cp2kinp", "poscar", "xdatcar"):
    options = {"structure_only": True} if target == "cp2kinp" else {}
    text = alternating.format_transform(target, **options)
    copy = AutoTextParser(text)[0]
    assert copy.periodic_bonds == ()
    bonds = copy.infer_periodic_bonds(cutoff=1.05)
    print(target, copy.pbc, copy.periodic_topology.dimensionality, [b.bond_order for b in bonds])
print([b.bond_order for b in alternating.periodic_bonds])
```

??? example "输出"

    ```text
    cp2kinp (True, False, False) 1 [1.0, 1.0]
    poscar (True, True, True) 1 [1.0, 1.0]
    xdatcar (True, True, True) 1 [1.0, 1.0]
    [1.0, 2.0]
    ```

POSCAR 和 XDATCAR 读回后三个方向都具有周期性。本例中 b、c 方向的相邻晶胞足够远，
因此链维度仍为 1。若需要原来的边界条件，请先恢复 `copy.pbc = s.pbc`，再推断成键。
几何推断无法恢复指定的双键。要保留每条键的平移、键级和自定义属性，请保存上节的 JSON。
