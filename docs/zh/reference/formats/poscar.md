# VASP POSCAR 和 CONTCAR

<!-- format-support:poscar -->

`AutoFileParser("POSCAR")[0]` 读取一个周期结构。读写时使用格式 ID `poscar`。
同一格式也适用于 `CONTCAR`、`POSCAR.relax`、`POSCAR-ss`、`CONTCAR.1`、`CONTCAR-final` 等文件名，
以及扩展名为 `.poscar`、`.contcar` 或 `.vasp` 的文件。读取轨迹见 [XDATCAR](xdatcar.md)。

下面的例子展示了分数坐标如何随晶格换算。第二个晶格矢量同时影响笛卡尔坐标的 x 和 y 分量。

```python
from molop import AutoTextParser

source = """Al
2
1 0 0
0.5 1 0
0 0 1
Al
1
Selective dynamics
Direct
0.5 0.5 0 T F T
"""
frame = AutoTextParser(source, parser_detection="poscar")[0]
print(frame.cell.m_as("angstrom")[1].tolist())
print(frame.coords.m_as("angstrom")[0].tolist())
print(frame.selective_dynamics[0])
```

??? example "输出示例"

    ```text
    [1.0, 2.0, 0.0]
    [1.5, 1.0, 0.0]
    (True, False, True)
    ```

`coordinate_mode` 记录原始坐标类型，取值为 `direct` 或 `cartesian`。
`cell` 的三行依次为三个晶格矢量，单位为 Å。MolOP 保留原胞外的坐标，
并将 `pbc` 设为 `(True, True, True)`。

VASP 4 文件省略元素行时，标题可以只写元素列表，或写与原子数比例一致的化学式。
否则，每行坐标后都需要标注元素。若仍无法确定元素，请按 `POTCAR` 的顺序，
在原子数行前补上元素行。MolOP 不会自动查找同目录下的 `POTCAR`。

结构字段不包含速度和预测校正数据。电荷和多重度默认为 0 和 1，可用
`total_charge` 和 `total_multiplicity` 指定其他值。

## 写出单个构型

需要同时生成 INCAR、KPOINTS 并组装 POTCAR 时，见[创建 VASP 输入目录](vaspinp.md)。

<!-- feature-area:Periodic structure export -->

用 `frame.format_transform("poscar", coordinate_mode="cartesian")` 得到文本。
同一接口也适用于独立的 [PeriodicStructure](../periodic.md)。
写出需要元素、笛卡尔坐标和晶胞。用 `cell=` 补充或替换晶胞时，可传入 `PeriodicCell`
或 3×3 矩阵，每行是一条以 Å 为单位的晶格矢量。替换晶胞不会移动原子。可用 `title=` 指定首行标题。

省略 `coordinate_mode` 时沿用帧中的坐标类型，缺少该字段时默认使用 `direct`。
写出时缩放因子统一为 `1.0`，保留完整晶格、原胞外的坐标和选择性弛豫标记。

物种按连续出现的元素分组。原子顺序为 `C O C` 时，物种行仍为 `C O C`，计数行为 `1 1 1`。
运行 VASP 前请核对 `POTCAR` 中的顺序。POSCAR 无法记录部分周期方向或跨胞键，
可用 `frame.check_export("poscar")` 检查会丢失的字段。

用 `frame.format_transform("poscar", file_path="POSCAR", write_to_disk=True)`
写入指定文件。也可将文件名设为 `CONTCAR`。多帧分开写出时，设置 `frame="all"`
和 `embed_in_one_file=False`，文件名形如 `POSCAR.000`。

## 解析依据

<!-- parsing-basis:start -->

文件布局见 [VASP 的 POSCAR 规范](https://vasp.at/wiki/POSCAR)，
字段定义见[公共数据模型](../data_model.md)。

| 数据 | 文件中的记录 | 读取规则 |
| --- | --- | --- |
| <!-- feature-area:Cell and coordinates --><!-- parsing-basis:Cell and coordinates -->晶格和坐标 | 缩放因子、三个晶格矢量、元素及其原子数、坐标类型和原子位置 | 单个正值同时缩放晶格和笛卡尔坐标。单个负值的绝对值指定目标体积，单位为 Å³。三个正值分别缩放 x、y、z 分量。分数坐标行向量右乘缩放后的晶格矩阵，得到以 Å 为单位的 `coords`。 |
| <!-- feature-area:Selective dynamics --><!-- parsing-basis:Selective dynamics -->选择性弛豫 | 可选的 `Selective dynamics` 行及每个原子的三个 `T` 或 `F` 标记 | `selective_dynamics` 按原子顺序保存布尔三元组。`True` 表示允许沿对应晶格矢量移动，笛卡尔坐标输入也遵循这条规则。未启用时该字段为 `None`。 |
| <!-- parsing-basis:Periodic structure export -->写出周期结构 | 晶格矢量、物种和计数、坐标与约束 | 将缩放量计入晶格和笛卡尔坐标。切换到分数坐标时保留约束在晶格方向上的含义。 |

<!-- parsing-basis:end -->
