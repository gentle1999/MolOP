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
`frame="all", embed_in_one_file=False`。省略 `field` 时只写已有网格。
只有波函数时，`frame.check_export("cube").missing` 返回 `("grid",)`，指定 `field` 可改用下面的采样方式。

写出时优先使用网格中的有效核电荷，其次使用波函数中的核电荷，两者都缺失时采用原子序数。
Cube 不记录分子总电荷和自旋多重度。若默认值不适用，生成新计算输入时请指定
`charge` 和 `multiplicity`。若原日志缺少坐标，仅传入采样值无法写出 Cube。
原文件明确记录零个原子时，读写会保留这个空的原子表。

用 `AutoFileParser("job.out", sidecars="density.cube")` 将一个网格附到最后一帧。
支持 Gaussian、Q-Chem、Psi4、PySCF、ORCA、xTB 和 g-xTB 日志。
`sidecars=True` 会自动查找与日志同名的 `.cube` 或 `.cub` 文件。
若 xTB 命令指定了 `--namespace`，则用命名空间代替日志主文件名。
详见[附加文件的选择规则](../../guides/parsing.md)。原子顺序或坐标冲突时会报错。
Gaussian 附加文件若匹配标准朝向，写出时使用 `standard_coords`。
用 `file.calculation.sources_for("grid.values")` 追踪数据来源。
`only_extract_structure=True` 跳过网格值。

## 从波函数计算网格 {#sampling}

下载 [PySCF 水分子的 Molden 文件](../../../assets/examples/pyscf/water.molden)，保存在当前目录。
`sample_wavefunction()` 默认计算电子密度，返回独立的 `ScalarGrid`。Cube 写出器默认读取已有网格，
要在写出时采样，需指定 `field`，例如 `field="electron_density"`。
这两种方式都保留原帧和已有网格。`grid` 与 `field` 只能选一个。

```python
from molop import AutoFileParser, AutoMemoryParser, sample_wavefunction

water = AutoFileParser("water.molden")[0]
density = sample_wavefunction(water, spacing=0.5, padding=5)
print(density.kind, density.shape)
check = water.check_export(
    "cube", field="orbital", orbitals=[4, 5],
    origin=density.origin, axes=density.axes, shape=density.shape,
)
text = water.format_transform(check)
orbitals = AutoMemoryParser(text)[0].grid
print(orbitals.channel_ids, orbitals.values.shape)
```

??? example "输出"

    ```text
    electron_density (25, 21, 26)
    (5, 6) (25, 21, 26, 2)
    ```

计算需要原子、与波函数朝向匹配的 `coords` 或 `standard_coords`、`wavefunction.nuclear_charges`、
归一化约定明确的高斯基组 `basis` 和实数轨道系数 `coefficients`。只有轨道能量表时无法求值。

| `field` | 还需要什么 | 网格上的值 |
| --- | --- | --- |
| `"orbital"` | `orbitals` 指定一个或多个互不重复的系数行号，从 0 开始 | 带符号的轨道振幅。按指定顺序排列，Cube 通道编号为行号加 1。 |
| `"electron_density"` | 各轨道的 `occupations` | 各轨道振幅的平方乘占据数后求和，支持分数占据。 |
| `"spin_density"` | 占据数和可区分的 α、β 通道，或可确认的闭壳层 | α 电子密度减 β 电子密度。闭壳层为零。 |

自动网格沿笛卡尔轴展开，默认步长 `spacing=0.25`，每侧至少留出 `padding=5`。
显式网格同时传入 `origin`、`axes` 和 `shape`，可使用倾斜的步进向量。两种方式的裸长度均为 Bohr。
`max_values` 默认限制所有通道合计 16,777,216 个采样值，内存充足时可调高。
示例中，`check_export` 只检查波函数、轨道编号、网格参数和 `max_values`。预检不分配采样值数组。
首次调用 `format_transform(check)` 才展开基组、对两个轨道采样并生成 Cube 文本。
输入不变时，复用同一份 `check` 不会重复采样。直接修改 `water.wavefunction.coefficients` 后，
下次执行会重新预检和采样。若通过共享的 NumPy 缓冲区修改系数，请在预检时指定 `strict=True`。

使用帧中已有的网格或传入 `grid=ScalarGrid(...)` 时，计划直接引用 `grid.values`。
预检会分块扫描整个数组，检查是否存在 NaN 或无穷值。检查时间随网格大小增长，
临时布尔数组的大小受每块元素数限制。

直接修改 `grid.values` 时，默认的版本追踪能发现变化。若通过原始 NumPy 数组或
`np.asarray(grid.values)` 共享内存，请用 `check = frame.check_export("cube", grid=grid, strict=True)`。
严格模式每次复用都分块读取数组并计算内容指纹。若修改引入了 NaN，
`frame.format_transform(check, return_report=True)` 会报告 `failed`，
旧的 Cube 文本不会写入磁盘。修复后可以继续传入同一份 `check`。

网格间距和范围会影响数值积分精度，建议分别减小步长、扩大边界后核对结果。
静电势、复数轨道和周期性布洛赫波函数目前需要在外部计算网格。

也可以在命令行直接写出电子密度。

```bash
molop parse water.molden format-transform --format cube --field electron_density --spacing 0.5 --output-dir grids
```

??? example "生成的文件"

    `grids/water.cube` 包含 25 × 21 × 26 个电子密度采样值。

## 解析依据

<!-- parsing-basis:start -->

字段见[数据模型](../data_model.md)。格式依据 [Cube 记录说明](https://h5cube-spec.readthedocs.io/en/latest/cubeformat.html)、
[负轴计数约定](https://paulbourke.org/dataformats/cube/) 和 [PySCF 的 Cube 示例](https://pyscf.org/_modules/pyscf/tools/cubegen.html)。

| 数据 | 来源 | 处理方式 |
| --- | --- | --- |
| <!-- feature-area:Geometry and lattice --><!-- parsing-basis:Geometry and lattice -->几何与网格 | 原点、三个步进向量、原子行 | 保留有效核电荷。轴计数全负时按 Å 读入长度，正负混用时报错。写出时统一用 Bohr。 |
| <!-- feature-area:Scalar fields and channels --><!-- parsing-basis:Scalar fields and channels -->标量场与通道 | 两行注释、`NVAL`、`DSET_IDS` | 根据注释识别物理量。原子数为负时读取通道编号，按各点的交错顺序读取数值。 |
| <!-- feature-area:Companions and export --><!-- parsing-basis:Companions and export -->附加文件与写出 | 原子序数、坐标、已有网格或采用高斯基组的波函数 | 核对原子和坐标朝向。指定 `field` 时分块求值。写出时按 x、y、z、通道排列，通道变化最快。 |

<!-- parsing-basis:end -->
