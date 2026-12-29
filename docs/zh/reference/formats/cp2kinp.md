# CP2K 输入

<!-- format-support:cp2kinp -->

用 `AutoFileParser("water.inp")` 读取直接列出原子坐标的 CP2K 输入文件或文本重启文件。读写格式 ID 为 `cp2kinp`，可识别 `.inp`、`.in`、`.cp2k`、`.cp2kinp` 和 `.restart`。每个顶层 `&FORCE_EVAL` 对应一帧，各帧共用 `&GLOBAL` 中的设置。

读取计算得到的能量和力时，参见 [CP2K Quickstep 输出](cp2kout.md)。

## 换算分数坐标

<!-- feature-area:Cell and coordinates -->

下面的输入片段中，氦原子沿晶格矢量 **a** 和 **b** 的分数坐标分别为 1/4 和 1/2。体系只在这两个方向上具有周期性。

```python
from molop import AutoTextParser

source = """&GLOBAL
  PROJECT slab
  RUN_TYPE ENERGY
&END GLOBAL
&FORCE_EVAL
  &SUBSYS
    &CELL
      ABC 4 6 8
      PERIODIC XY
    &END CELL
    &COORD
      SCALED
      He 1/4 1/2 0
    &END COORD
  &END SUBSYS
&END FORCE_EVAL
"""
frame = AutoTextParser(source)[0]
print(frame.project_name, frame.task_requests[0].task_type)
print(frame.coords.m_as("angstrom")[0].tolist())
print(frame.pbc)
```

??? example "示例输出"

    ```text
    slab sp
    [1.0, 3.0, 0.0]
    (True, True, False)
    ```

`cell` 的三行依次是三个晶格矢量，单位为 Å。使用 `SCALED` 时必须给出完整晶胞。笛卡尔坐标的 `UNIT` 默认为 angstrom。省略 `&CELL` 时，`cell` 和 `pbc` 均为 `None`。如果指定了 `&CELL / MULTIPLE_UNIT_CELL`，解析器先按原始晶胞换算分数坐标，再按指定倍数放大晶胞。

关键字和取值之间可以用空格或等号。`ABC=7,8,9` 与 `ABC 7 8 9` 等价，
`PERIODIC=XY` 表示仅沿前两个晶格矢量周期重复。含等号或逗号的字符串需要引号，
例如 `PROJECT "water=1"`。在 `&COORD` 中用空格分隔原子标签和坐标，例如 `O 0 0 0.1`。

请先展开预处理指令和变量，将坐标直接写入 `&SUBSYS / &COORD`。遇到未展开的指令或变量、依赖外部文件的坐标或晶胞、`&EXT_RESTART`、`&TOPOLOGY` 中的原子复制、幽灵原子或浮动基函数中心时，解析器会报错。解析结果保留输入中的原子位置，不执行模拟过程中的几何变换。

部分文本重启文件在 `&TOPOLOGY` 中保留了初始 XYZ 文件的引用。若 `COORD_FILE_FORMAT` 为 `XYZ`，且 `NUMBER_OF_ATOMS` 与 `&COORD` 中的原子数一致，MolOP 使用内嵌坐标，写出时移除旧的 XYZ 引用。解析器不会打开外部坐标文件。

## 查看计算设置

<!-- feature-area:Calculation settings -->

`frame.run_type` 保留 CP2K 指定的计算类型。例如，`ENERGY_FORCE` 对应梯度任务，`GEO_OPT` 对应几何优化任务。`frame.kind_labels` 按原子顺序保留原始标签。可在 `frame.model_chemistry.basis_sets` 中查看各类原子使用的基组和赝势，每条记录列出从零开始的原子索引。解析器只记录基组库和赝势库的文件名，不打开这些文件。

## 重写已有输入或新建计算

<!-- feature-area:Periodic structure export -->

用 `frame.check_export("cp2kinp")` 检查能否复用计算设置。帧中有元素、坐标，
且 `cp2k_sections` 保存了 `&FORCE_EVAL` 时，可直接调用 `frame.format_transform("cp2kinp")`，
无需重新指定泛函、基组和赝势。写出时会更新几何结构，保留 `&SCF`、`&MGRID`、`&KIND` 等控制段，
重新排版并省略注释。原输入没有晶胞时，重写也可以省略晶胞。

读取时设置 `only_extract_structure=True` 会跳过计算设置。要把所有 `&FORCE_EVAL` 写回同一文件，
请用 `job.format_transform("cp2kinp", frame="all")`。这些段须共用全局设置。
如果各帧是独立的计算任务，请设置 `embed_in_one_file=False`。

帧中没有控制段时，新建 Quickstep 输入需要元素、坐标、晶胞和周期方向。
写出时用 `method`、`basis_set` 和 `potential` 指定泛函、基组和赝势。
下面用水分子演示如何按元素指定赝势，并读回输入核对设置。

```python
from molop import AutoTextParser, PeriodicCell, PeriodicStructure

water = PeriodicStructure(
    cell=PeriodicCell.from_parameters(lengths=[10, 10, 10]),
    atoms=["O", "H", "H"],
    coords=[[5, 5, 5], [5, 5.75, 4.43], [5, 4.25, 4.43]],
)
text = water.format_transform(
    "cp2kinp",
    project_name="water",
    method="PBE",
    basis_set="DZVP-MOLOPT-SR-GTH",
    potential={"O": "GTH-PBE-q6", "H": "GTH-PBE-q1"},
)
copy = AutoTextParser(text)[0]
print(copy.project_name, copy.run_type, copy.model_chemistry.functional)
print(copy.kind_labels, copy.pbc)
```

??? example "输出示例"

    ```text
    water ENERGY_FORCE PBE
    ['O', 'H', 'H'] (True, True, True)
    ```

`method` 接受 [`&XC_FUNCTIONAL`](https://manual.cp2k.org/trunk/CP2K_INPUT/FORCE_EVAL/DFT/XC/XC_FUNCTIONAL.html) 的简写。
使用杂化泛函时，请核对 `&HF` 中与体系相关的参数。`basis_set` 和 `potential` 都可用一个名称或按原子种类分配，
优先匹配 `KIND` 标签，再匹配元素符号。新任务默认使用 `ENERGY_FORCE`、`BASIS_MOLOPT` 和 `GTH_POTENTIALS`，
可用 `run_type`、`basis_set_file` 和 `potential_file` 指定其他值。请核对运行环境中的基组和赝势库。

独立结构默认电荷为零，电子数为奇数时默认多重度为 2，偶数时为 1。
若帧的 `charge` 或 `multiplicity` 已显式设为 `None`，生成计算输入时需传参补齐。

已有晶胞但周期性未知时，请指定 `pbc`，例如 `pbc=(True, False, False)`。
帧中既无晶胞又无周期方向时，如果只给 `cell=` 传入 3×3 矩阵，三个方向默认都具有周期性。
也可以传入带 `pbc` 的 `PeriodicCell`。
主晶胞统一写成以 Å 为单位的 `A`、`B`、`C` 三个矢量。`cell` 可替换晶格，原子保持原来的笛卡尔位置。
原输入使用 `SCALED` 时，若新晶胞使分数坐标明显丢失精度，
写出器会改用以 Å 为单位的笛卡尔坐标。

用 `water.format_transform("cp2kinp", structure_only=True)` 写几何模板时，只需提供元素和坐标。
此模式不能同时传入 `method`、`basis_set`、`potential`、`basis_set_file` 或 `potential_file`。
运行计算前仍要补齐电子结构设置。
若已知晶胞但缺少周期方向，模板保留三条矢量，省略 `PERIODIC`，并写入注释。
[CP2K 的默认值](https://manual.cp2k.org/trunk/CP2K_INPUT/FORCE_EVAL/SUBSYS/CELL.html)为 `XYZ`，
回读时三个方向均为周期性。导出报告中的 `default_periodicity` 提醒确认边界条件，
源帧的 `pbc` 仍为 `None`。
跨胞键和键级可另存为[周期结构 JSON](../periodic.md)。

## 从非周期分子新建计算

孤立分子可以用 Quickstep 的 GPW 方法计算。计算盒确定积分网格的范围，三个方向都可关闭周期性。
从普通 XYZ 出发，可在写出时传入 `cell`。让分子远离盒子边界，并对盒子尺寸做收敛性检查。
参见 [CP2K 的孤立水分子示例](https://manual.cp2k.org/trunk/getting-started/first-calculation.html)。

```python
from molop import AutoMemoryParser, PeriodicCell

job = AutoMemoryParser("3\nwater\nO 6 6 6\nH 6 6.76 6.59\nH 6 5.24 6.59\n")
box = PeriodicCell.from_parameters(lengths=[12, 12, 12], pbc=(False, False, False))
text = job.format_transform(
    "cp2kinp",
    cell=box,
    method="PBE",
    basis_set="DZVP-MOLOPT-SR-GTH",
    potential={"O": "GTH-PBE-q6", "H": "GTH-PBE-q1"},
    run_type="ENERGY",
)
print(AutoMemoryParser(text)[0].pbc)
print([line.strip() for line in text.splitlines() if "PERIODIC" in line])
```

??? example "边界设置"

    ```text
    (False, False, False)
    ['PERIODIC NONE', 'PERIODIC NONE']
    ```

`&CELL` 控制邻居表的边界条件，`&POISSON` 单独控制静电边界。
本例两处均为 `PERIODIC NONE`，MolOP 为新任务选用 `ANALYTIC` 求解器。
`pbc=None` 表示未知。给定非周期边界仍需指定计算盒的大小。
更多说明见 [CP2K 周期性设置](https://www.cp2k.org/periodicity/)。

## 解析依据

<!-- parsing-basis:start -->

字段含义和单位见[通用数据模型](../data_model.md)。

| 数据 | CP2K 手册 | 解析方式 |
| --- | --- | --- |
| <!-- parsing-basis:Cell and coordinates -->晶胞与坐标 | [CELL](https://manual.cp2k.org/trunk/CP2K_INPUT/FORCE_EVAL/SUBSYS/CELL.html)、[COORD](https://manual.cp2k.org/trunk/CP2K_INPUT/FORCE_EVAL/SUBSYS/COORD.html)、[输入语法](https://manual.cp2k.org/trunk/getting-started/first-calculation.html) | 读取 A、B、C 三个矢量，或用 ABC 指定的边长和可选的 ALPHA_BETA_GAMMA 夹角构建晶胞。分数坐标行向量右乘晶胞矩阵，得到笛卡尔坐标。根据 `PERIODIC` 设置 `pbc` 的三个方向。 |
| <!-- parsing-basis:Calculation settings -->计算设置 | [GLOBAL](https://manual.cp2k.org/trunk/CP2K_INPUT/GLOBAL.html)、[DFT](https://manual.cp2k.org/trunk/CP2K_INPUT/FORCE_EVAL/DFT.html)、[KIND](https://manual.cp2k.org/trunk/CP2K_INPUT/FORCE_EVAL/SUBSYS/KIND.html) | 读取项目名、任务、电荷、自旋、计算方法、交换关联泛函及各类原子的基组和赝势。电荷默认为零。多重度省略或为零时，偶数电子取 1，奇数电子取 2。 |
| <!-- parsing-basis:Periodic structure export -->写出周期结构 | [KIND](https://manual.cp2k.org/trunk/CP2K_INPUT/FORCE_EVAL/SUBSYS/KIND.html)、[POISSON](https://manual.cp2k.org/trunk/CP2K_INPUT/FORCE_EVAL/DFT/POISSON.html) | 按原子顺序写出坐标和种类标签。新建部分周期计算时，在 `&CELL` 和 `&POISSON` 中写入相同的周期方向。 |

<!-- parsing-basis:end -->
