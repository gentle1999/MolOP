---
template: conversion-matrix.html
hide:
  - toc
---

# 格式转换能力矩阵

**按行找输出格式和写出方式，按列查所需信息。** 带 **+** 的信息可在写出时传入。
例如 POSCAR 的晶胞标为 **必需⁺**，可从帧读取，也可传 `cell=`。
点击格式、标记或参数可查看具体字段和代码。

<!-- conversion-matrix -->

[写出要求与参数（CSV）](../../assets/writer-requirements.csv) · [帧组合试写（CSV）](../../assets/frame-conversion-matrix.csv) · [文件实测（CSV）](../../assets/conversion-matrix.csv) · [格式与扩展名](format_support.md)

## 如何读表

- 主表、`check_export()` 和转换计划的版本追踪共用写出器声明。
  表中列出每种方式可以使用的信息，写出器还会检查数组形状、坐标朝向、参数组合和多帧限制。
- **必需**表示这条写出路径要用到该信息。**可选**表示缺省时仍能写出，已有数据应与其他字段一致。
  **+** 表示写出时可以传入该信息，必需项仍须补齐。末列列出常用参数，点击查看完整的格式专用参数。
  详情用 `/` 分隔不同的补充方式。例如 `method, basis_set / route_section` 表示
  可一起指定方法和基组，也可直接传入 Gaussian 路由段。
- **电子态**指电荷与自旋多重度。**计算设置**包括目标程序的指令或新任务的参数。
  例如分子单点计算可以传 `method="HF", basis_set="sto-3g", task="sp"`。
  **附加设置**包括内存、并行度和附加输入段。**附加信息**包括标题、注释、原子标签或轨道标记。
  可选列中的字段可分别提供，例如写 POSCAR 时可以只传 `title=`，也可以单独指定 `coordinate_mode=`。
  **轨道数据**需要实际的基组展开、核电荷、轨道系数和匹配的坐标朝向。仅有基组名称或轨道能级无法计算密度。
- **已有图**可直接提供 `rdmol` 或 `omol`。用键表 `bonds` 时，还需元素和逐原子的形式电荷
  `formal_charges`、未成对电子数 `formal_num_radicals`。
  **重建图**依赖元素、坐标和电子态，写出后请核对连接关系和键级。
  处理跨晶胞的高分子时，先看[周期拓扑](periodic.md#polyacetylene)。原生输入段、外部几何引用等特殊情况见[各目标格式的源帧要求](#requirements)。
- **单帧**直接写一个对象，**文件**示例选取末帧。示例代码可在源码仓库根目录运行。
  **帧组合试写**仅向写出器提供列出的属性，不传文件路径或来源格式。缺项是本次写出首先遇到的问题，补充后请重新预检。
  选择**仅传参数**，可查看空帧能否写出。例如 `incar=` 和 `kpoints=` 分别能提供对应文件的全部内容。
- **文件实测**用于对照具体样例。14 份 xTB 日志中，9 份末帧有坐标，5 份没有完整坐标表。
  配套文件是补充字段的一种来源。详情单列 `sidecars=True` 补齐数据后的结果。

表中的实测结果来自内存中的实际写出。只需快速预检时，运行文件示例到 `check_export` 即可。
继续执行 `format_transform(check, return_report=True)` 才能复现实测结果。
例如，含高分子重复单元的 POSCAR 在转为 SDF 时可以通过预检，实际写出时却可能无法重建
有限分子图，报告会将 `graph` 列为缺项。

## 用自己的文件预检

以下示例只提供氢分子的原子和位置。把 `job` 换成 `AutoFileParser(path)` 的返回值即可检查自己的文件。

```python
from molop import AutoMemoryParser

job = AutoMemoryParser("2\nhydrogen\nH 0 0 0\nH 0 0 .74\n")
for target in ("xyz", "poscar", "molden"):
    check = job[-1].check_export(target)
    print(target, check.ok, check.writer_modes, check.missing)
print(job[-1].check_export("molden", structure_only=True).ok)
```

??? example "预检结果"

    ```text
    xyz True ('geometry',) ()
    poscar False ('cell',) ('cell',)
    molden False ('orbitals',) ('wavefunction.basis', 'wavefunction.coefficients', 'wavefunction.occupations')
    True
    ```

当 `check.ok` 为 `False` 时，查看 `check.failure.hint`。预检通过后，调用 `job[-1].format_transform(check)`
执行计划。重建分子图、采样和渲染均在执行时进行。多帧合并和输出路径的限制见[精确转换行为](behavior/transforms.md)。

### 查询写出器的声明

`check.writer_modes` 给出本次选中的方式，`check.writer_requirements` 包含对应的声明。
还没有选定帧时，用 `get_writer_requirements()` 查看目标格式的全部方式。

复用计划时，MolOP 按本次参数和帧中可用的表示选择要检查的字段。
例如，已有网格的 Cube 写出通常不读取轨道系数。若改用轨道采样，系数就会影响结果。
有些字段只影响提示，例如 XYZ 会提示受力数据丢失。它们不会因此成为表中的必需项。
具体例子见[修改数据后复用计划](../guides/conversion.md#refresh)。

```python
from molop.io.codec_registry import get_writer_requirements

for mode in get_writer_requirements("cube"):
    print(mode.name, mode.required_fields, mode.required_args)

mode, = get_writer_requirements("poscar")
print(mode.optional_fields, mode.allowed_args)
```

??? example "字段名与写出参数"

    ```text
    grid ('atoms', 'coords', 'grid') ()
    orbital ('atoms', 'coords', 'orbitals') ('field', 'orbitals')
    density ('atoms', 'coords', 'orbitals', 'occupations') ('field',)
    spin ('atoms', 'coords', 'orbitals', 'occupations') ('field',)
    ('selective_dynamics', 'metadata') ('cell', 'coordinate_mode', 'title')
    ```

`required_fields` 和 `optional_fields` 对应表中的信息列。`mode.required` 和 `mode.optional` 中的每项
用 `attributes` 列出帧属性，`alternatives` 列出其他表示方式。`arguments` 列出能补充该项信息的参数，
`argument_groups` 说明哪些参数可组合使用。
例如 Cube 的 `orbitals` 列指基组、系数和核电荷，而同名参数 `orbitals=0` 指定要采样的轨道编号。

### 转换时补入晶胞或计算参数

下面用同一个对象写出三种格式。它只提供元素和坐标，符合写出器的鸭子类型要求。XYZ 可直接写出，POSCAR 需要补入晶胞，新建 ORCA 单点任务还要给出电子态和计算设置。这些参数只用于相应的调用。

```python
from types import SimpleNamespace
from molop import PeriodicCell
from molop.io.codec_registry import write_frame

sites = SimpleNamespace(atom_symbols=["H", "H"], coords=[[0, 0, 0], [0, 0, 0.74]])
xyz = write_frame("xyz", sites)
box = PeriodicCell(vectors=[[10, 0, 0], [0, 10, 0], [0, 0, 10]])
poscar = write_frame("poscar", sites, cell=box)
settings = dict(charge=0, multiplicity=1, method="HF", basis_set="sto-3g", task="sp")
orca = write_frame("orcainp", sites, **settings)
assert set(vars(sites)) == {"atom_symbols", "coords"}
```

示例中的晶胞仅用于演示。实际计算应使用所研究体系的晶胞或计算盒。已有 MolOP 帧时，可先调用
`check = frame.check_export("orcainp", **settings)`，通过后再调用 `frame.format_transform(check)`。
已有标量网格也可以用 `grid=` 传入，见 [Cube 写出与采样](formats/cube.md#sampling)。

## 各目标格式的源帧要求 { #requirements }

下表中的几何指按 `atoms` 或 `atom_symbols` 排列的有限笛卡尔坐标 `coords`，形状为 N×3。普通数组按 Å 解释，带长度单位的 Pint 数组会自动换算。振动、轨道或网格指定 `orientation="standard"` 时使用 `standard_coords`。分子输入需要电荷和自旋多重度，新计算可用 `charge` 和 `multiplicity` 明确指定。目标程序的结构化指令可以复用，其他程序的自由文本关键词不能直接照搬。

| 目标 | 各写出方式的必需信息 | 格式限制与例外 |
| --- | --- | --- |
| [`xyz`](formats/xyz.md){ #to-xyz } | <!-- writer:xyz --> | 注释须写在一行内。普通 XYZ 不保留分子图。需要晶胞时请核对扩展 XYZ 注释中的 `Lattice` 和 `pbc`。 |
| [`sdf`](formats/sdf.md){ #to-sdf } | <!-- writer:sdf --> | 请核对重建的键级和立体信息。已有图可以没有构象，此时不能由输出推断原始三维构型。 |
| [`smi`](formats/smi.md){ #to-smi } | <!-- writer:smi --> | 单原子可以没有键。手性依赖已知或可判定的立体信息。输出不含三维坐标。 |
| [`cml`](formats/cml.md){ #to-cml } | <!-- writer:cml --> | 请核对配位键和氢原子数。原胞可能只含分子片段，不能据此假定存在完整的有限分子图。 |
| [`poscar`](formats/poscar.md){ #to-poscar } | <!-- writer:poscar --> | 晶胞矩阵须为可逆的 3×3 矩阵。用 `cell=PeriodicCell(...)` 替换晶胞时，笛卡尔位置不缩放。每文件一帧，保留已有弛豫标志。读回按三维周期解释。 |
| [`incar`](formats/incar.md){ #to-incar } | <!-- writer:incar --> | 传入标签字典或完整文本。单独写出 INCAR 时不含晶胞与原子坐标。参见[创建 VASP 输入目录](formats/vaspinp.md)。 |
| [`kpoints`](formats/kpoints.md){ #to-kpoints } | <!-- writer:kpoints --> | 传入三个正整数生成 Γ 中心网格，也可指定 Monkhorst–Pack 网格、偏移或带权重的 k 点。每个文件只写一组采样设置。 |
| [`vaspinp`](formats/vaspinp.md){ #to-vaspinp } | <!-- writer:vaspinp --> | 每帧一个计算目录。给出 INCAR 和 k 点采样，或在 INCAR 指定 `KSPACING`。运行前需补齐本地 POTCAR。 |
| [`xdatcar`](formats/xdatcar.md){ #to-xdatcar } | <!-- writer:xdatcar --> | 各帧的 3×3 晶胞须可逆，晶胞可随帧变化。合并时元素与原子顺序须相同。用 `include_selective_dynamics=True` 写出已有弛豫标志。读回按三维周期解释。 |
| [`gjf`](formats/gjf.md){ #to-gjf } | <!-- writer:gjf --> | 可写空路由模板。`molecule_specifications` 可给出几何和电子态。`Geom=Check` 仍需电子态，`Geom=AllCheck` 从检查点读取。检查点几何不能同时写显式连接表。`add_gjf_connectivity=True` 使用显式分子图，缺图时按本次电荷和多重度重建。 |
| [`orcainp`](formats/orcainp.md){ #to-orcainp } | <!-- writer:orcainp --> | 新建任务需计算指令，单独设置核数或内存还不够。可沿用原生 `%coords` 或 `%compound` 段。`xyzfile`、`gzmtfile`、`pdbfile` 引用的文件须在运行时提供。 |
| [`qcheminp`](formats/qcheminp.md){ #to-qcheminp } | <!-- writer:qcheminp --> | 原生 `$molecule READ` 可沿用前一构型或引用文件。单独的 `READ` 引用不能为其他程序提供坐标。显式 FSM 几何还需 `product_coords`。 |
| [`psi4inp`](formats/psi4inp.md){ #to-psi4inp } | <!-- writer:psi4inp --> | 已有 `drivers` 时可省略 `psi4_options`。仅有分子块的原生输入写回后仍无计算任务。其他设置可用 `options` 补充。 |
| [`cp2kinp`](formats/cp2kinp.md){ #to-cp2kinp } | <!-- writer:cp2kinp --> | **可以算孤立分子**。源帧可以没有晶胞，新建 Quickstep 任务时用 `cell=` 补入计算盒，设 `pbc=(False, False, False)`。首次传入裸晶胞矩阵时默认三轴周期。已有晶胞的周期方向未知时，请用 `pbc=` 或带周期方向的 `PeriodicCell` 补齐。`structure_only=True` 只写几何模板，可无计算盒，不能混入电子结构设置。 |
| [`molden`](formats/molden.md){ #to-molden } | <!-- writer:molden --> | 优先写轨道，支持至 g 壳。振动需要与频率一一对应的笛卡尔位移，仅有质量加权位移不够。可省略强度表。写拉曼活性时还需红外强度列。`structure_only=True` 跳过轨道和振动，与 `occupied_only=True` 互斥。 |
| [`wfn`](formats/wfn.md){ #to-wfn } | <!-- writer:wfn --> | 高斯基须能展开为笛卡尔原函数。仅有能级不够。`occupied_only=True` 只保留正占据轨道。支持至 h 壳，最多 999 个原子。缺轨道能、总能或维里比时核对占位警告。 |
| [`cube`](formats/cube.md){ #to-cube } | <!-- writer:cube --> | 已有网格须含 `origin`、三个独立步进向量 `axes` 和 `values`。也可用 [`field=` 采样](formats/cube.md#sampling)，此时需要实数高斯轨道和匹配的归一化约定。轨道行号从 0 开始。自旋密度还需自旋通道或闭壳层。显式零原子网格可保留空原子表。 |
| [`fakeg`](formats/fakeg.md){ #to-fakeg } | <!-- writer:fakeg --> | `frame.format_transform("fakeg")` 生成带文件头的 Gaussian 风格文本。只有参考能量才用于 `SCF Done`。合成的终止行不能证明 Gaussian 运行成功。 |

## 文件样例及其数据来源

这里列出各读取器的默认实测样例。PET 和聚丙烯腈的 VASP 数据来自 Tran 等人的 [NOMAD 聚合物数据集](https://doi.org/10.17172/NOMAD/2016.01.27-1)。
跨胞键和有限图的区别见[周期结构](periodic.md)，分子图推断见[结构恢复](../guides/structure-recovery.md)。

| 来源 | 该样例中可用的信息与限制 |
| --- | --- |
| [`xyz`](formats/xyz.md){ #from-xyz } | 水分子有三个原子和坐标，注释没有晶格。扩展 XYZ 可在注释中给出 `Lattice` 和 `pbc`。 |
| [`sdf`](formats/sdf.md){ #from-sdf } | V2000 记录含 24 个原子、24 条键和三维坐标，未附晶格属性。 |
| [`smi`](formats/smi.md){ #from-smi } | 输入给出分子图和手性。解析后四个显式原子的坐标是二维绘图布局。隐式氢未展开，做三维计算前请先确定构型。 |
| [`cml`](formats/cml.md){ #from-cml } | 水分子样例给出三个原子的坐标、两条 O–H 单键、电荷和多重度。分子图可直接用于写出。 |
| [`poscar`](formats/poscar.md){ #from-poscar } | PET 弛豫的初始晶胞含 22 个原子。链沿斜向跨胞延伸，原胞中的片段不能独立代表整条分子。 |
| [`xdatcar`](formats/xdatcar.md){ #from-xdatcar } | PET 弛豫轨迹含 12 个变胞构型。示例取最后 22 个原子的位置和晶格。轨迹由该作业的 `vasprun.xml` 转出。 |
| [`cp2kinp`](formats/cp2kinp.md){ #from-cp2kinp } | 含水分子、晶胞、PBE 设置和原子种类定义。输入中的基组名称和网格截断不提供计算后的轨道系数或场值。 |
| [`cp2kout`](formats/cp2kout.md){ #from-cp2kout } | 含水分子、能量、力和 7×8×9 Å 晶胞。日志没有打印周期方向，`pbc=None`。模板或 VASP 文件读回时会按三维周期解释。 |
| [`vaspout`](formats/vaspout.md){ #from-vaspout } | 聚丙烯腈弛豫计算给出 14 个原子的位置、晶胞、能量、力和应力，未附可采样的高斯轨道。 |
| [`vasprun`](formats/vasprun.md){ #from-vasprun } | 与 OUTCAR 对应的聚丙烯腈作业。晶胞和能量一致，腈基跨胞，需保留周期连接。 |
| [`gjf`](formats/gjf.md){ #from-gjf } | 中性单重态水分子的坐标、电荷、多重度和 HF/STO-3G 拉曼任务可用。输入指令不含计算所得的简正模。 |
| [`g16log`](formats/g16log.md){ #from-g16log } | 水分子有三个频率和对应位移，可写振动。能级表缺轨道系数。沿用 Gaussian 路由时请核对检查点文件。 |
| [`g16fchk`](formats/g16fchk.md){ #from-g16fchk } | 中性水分子有完整的 HF/STO-3G 波函数和三个振动模式，可从轨道系数及占据数计算密度网格。 连接表给出了两条 O–H 键。 |
| [`orcainp`](formats/orcainp.md){ #from-orcainp } | 两个 H 的内嵌坐标和 PBE0 梯度任务可以沿用，尚无计算结果。 |
| [`orcaout`](formats/orcaout.md){ #from-orcaout } | 末步有几何、能量和轨道能级，保留了 ORCA 计算指令。写轨道还缺基组展开和系数。 |
| [`orcahess`](formats/orcahess.md){ #from-orcahess } | 三个原子的几何、Hessian 和简正模可用于振动输出。Hessian 不能提供轨道或晶格。 |
| [`orcajson`](formats/orcajson.md){ #from-orcajson } | 水分子阳离子有坐标和非限制性轨道，电荷 +1，多重度 2。有限图保留氧上的正电荷和未配对电子。 |
| [`engrad`](formats/engrad.md){ #from-engrad } | 含三个原子的位置、总能量和九个梯度分量。读取时按同一作业的 `-c 1 -u 1` 显式指定电荷 +1、多重度 2。 |
| [`qcheminp`](formats/qcheminp.md){ #from-qcheminp } | 水分子的 Z 矩阵可解析为笛卡尔坐标。保留单点 TDA 任务和溶剂设置。 |
| [`qchemout`](formats/qchemout.md){ #from-qchemout } | MP2 样例含分子几何和能量。主日志缺少完整的高斯基组与轨道系数。 |
| [`qchemfchk`](formats/qchemfchk.md){ #from-qchemfchk } | 含溶剂模型计算的水分子几何与波函数。写 WFN 时总能量和维里比使用占位值。 |
| [`psi4inp`](formats/psi4inp.md){ #from-psi4inp } | 原生输入含水分子、基组、B3LYP 优化与频率调用。频率调用本身不含振动数据。 |
| [`psi4out`](formats/psi4out.md){ #from-psi4out } | 主日志有水分子坐标和能量。用 `sidecars=True` 加载对应的 `water_hf.fchk` 可补齐七个轨道。 |
| [`psi4fchk`](formats/psi4fchk.md){ #from-psi4fchk } | 含水分子几何、RHF 波函数与能量。写 WFN 时维里比使用占位值。 |
| [`pyscfout`](formats/pyscfout.md){ #from-pyscfout } | 主日志有水分子坐标和能量。用 `sidecars=True` 加载对应的 `water.molden` 可补齐七个轨道。 |
| [`xtbout`](formats/xtbout.md){ #from-xtbout } | 这份氯甲烷优化日志在 `final structure` 中打印全部 5 个原子的坐标，可直接写 XYZ。同一读取器也能读取未打印坐标的日志。 |
| [`gxtbout`](formats/gxtbout.md){ #from-gxtbout } | 主日志列出 O、H、H 的顺序。`sidecars=True` 可从同一计算的 `water.xyz` 和 `g98.out` 补入坐标与振动，仍缺晶胞与轨道。 |
| [`xtbaux`](formats/xtbaux.md){ #from-xtbaux } | 选取 `xtbopt.xyz` 的水分子几何和能量。其他附加文件能提供的数据不同。 |
| [`molden`](formats/molden.md){ #from-molden } | 含水分子几何、`[GTO]` 和 `[MO]`。仅有振动或坐标的其他 Molden 文件不能按此例导出轨道。 |
| [`wfn`](formats/wfn.md){ #from-wfn } | 三个原子中心、七个轨道和 21 个原函数可用。转成 Molden 时采用未收缩壳层，无法还原原始收缩关系。 |
| [`cube`](formats/cube.md){ #from-cube } | 水分子坐标和 4×4×4 电子密度网格可用。采样区域未定义物理晶胞，密度值也不能唯一确定轨道。 |
