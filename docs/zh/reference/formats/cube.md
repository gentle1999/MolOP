# Cube 实空间网格

<!-- format-support:cube -->

用 `AutoFileParser` 读取 `.cube` 或 `.cub`，用 `AutoMemoryParser` 读取字符串和字节。
下面的示例用简化数值展示轨道 12 和 7 在同一点的取值。

```python
from molop import AutoMemoryParser

text = """Molecular orbital values
OUTER LOOP: X, MIDDLE LOOP: Y, INNER LOOP: Z
 -1 0 0 0
  2 1 0 0
  1 0 1 0
  2 0 0 1
  1 1 0 0 0
  2 12 7
  1 -1 2 -2
  3 -3 4 -4
"""
frame = AutoMemoryParser(text)[0]
grid = frame.grid
print(grid.shape, grid.channel_ids)
print(grid.values[1, 0, 1, :].tolist())
cube = frame.format_transform("cube")
```

??? example "输出"

    ```text
    (2, 1, 2) (12, 7)
    [4.0, -4.0]
    ```

## 取值与单位

`grid.shape` 只包含三个空间维度。单通道用 `grid.values[i, j, k]`，
多通道用 `grid.values[i, j, k, c]`。通道位置从零开始，`grid.channel_ids[c]`
保留原文件中的编号。只有通道数时，`channel_ids` 为 `None`。
第一个采样点在 `grid.origin`，沿每个方向前进一步的位移分别为 `grid.axes` 的三行。
两个字段均为带单位的量，可以用 `.m_as("angstrom")` 取出以 Å 为单位的数值。

| `grid.kind` | `grid.unit` | 数据 |
| --- | --- | --- |
| `orbital` | `bohr**-1.5` | 轨道振幅 |
| `electron_density` | `bohr**-3` | 电子数密度 |
| `spin_density` | `bohr**-3` | 自旋密度 |
| `electrostatic_potential` | `hartree / elementary_charge` | 静电势 |
| `unknown` | `None` | 标题未指明物理量 |

创建 `ScalarGrid` 时，纯数值的长度按 Bohr 处理，采样值使用上表中的单位。
也可以传入带单位的 Pint 量。采样值带单位时，指定 `kind` 即可换算为原子单位。

## 写出已有的采样值

`frame.format_transform("cube")` 使用当前帧上的网格。若已在其他程序中算好网格，
也可以直接传入 `grid`，原帧保持不变。下面用整数数组演示数据排列。

```python
import numpy as np
from molop import AutoMemoryParser, ScalarGrid

frame = AutoMemoryParser("1\nhelium\nHe 0 0 0\n")[0]
grid = ScalarGrid(
    origin=[-1, -1, -1],
    axes=np.eye(3),
    values=np.arange(27).reshape(3, 3, 3),
)
text = frame.format_transform("cube", grid=grid)
print(AutoMemoryParser(text)[0].grid.values[1, 1, 1])
```

??? example "输出"

    ```text
    13.0
    ```

每个 Cube 文件写一个网格，可以含多个通道。多帧写出时传入
`frame="all", embed_in_one_file=False`。只有波函数时，
`frame.check_export("cube").missing` 返回 `("grid",)`。写出操作不计算采样值。

写出时优先使用网格中的有效核电荷，其次使用波函数中的核电荷，两者都缺失时采用原子序数。
Cube 不记录分子总电荷和自旋多重度。若默认值不适用，生成新计算输入时请指定
`charge` 和 `multiplicity`。若原日志缺少坐标，仅传入采样值无法写出 Cube。
原文件明确记录零个原子时，读写会保留这个空的原子表。

用 `AutoFileParser("job.out", sidecars="density.cube")` 将一个网格附到最后一帧。
支持 Gaussian、ORCA、xTB 和 g-xTB 日志。原子顺序或坐标冲突时会报错。
Gaussian 附加文件若匹配标准朝向，写出时使用 `standard_coords`。
用 `file.calculation.sources_for("grid.values")` 追踪数据来源。
`only_extract_structure=True` 跳过网格值。

## 解析依据

<!-- parsing-basis:start -->

字段见[数据模型](../data_model.md)。格式依据 [Cube 记录说明](https://h5cube-spec.readthedocs.io/en/latest/cubeformat.html)、
[负轴计数约定](https://paulbourke.org/dataformats/cube/) 和 [PySCF 的 Cube 示例](https://pyscf.org/_modules/pyscf/tools/cubegen.html)。

| 数据 | 来源 | 处理方式 |
| --- | --- | --- |
| <!-- feature-area:Geometry and lattice --><!-- parsing-basis:Geometry and lattice -->几何与网格 | 原点、三个步进向量、原子行 | 保留有效核电荷。轴计数全负时按 Å 读入长度，正负混用时报错。写出时统一用 Bohr。 |
| <!-- feature-area:Scalar fields and channels --><!-- parsing-basis:Scalar fields and channels -->标量场与通道 | 两行注释、`NVAL`、`DSET_IDS` | 根据注释识别物理量。原子数为负时读取通道编号，按各点的交错顺序读取数值。 |
| <!-- feature-area:Companions and export --><!-- parsing-basis:Companions and export -->附加文件与写出 | 原子序数、坐标、网格值 | 核对原子和坐标朝向。写出时按 x、y、z、通道排列，通道变化最快。 |

<!-- parsing-basis:end -->
