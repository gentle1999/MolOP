# ORCA Hessian 与振动

<!-- format-support:orcahess -->

`orcahess` 读取以 `$orca_hessian_file` 开头的 ORCA 文本文件（`.hess`）。
可以单独读取，也可以用 `AutoFileParser("water.out", sidecars=True)`
把同目录的 `water.hess` 合并到 [ORCA 输出](orcaout.md)的最后一帧。

解压[格式样例包](../../../assets/examples/format-examples.zip)，进入 `orca/` 目录运行示例。

```python
from molop import AutoFileParser

frame = AutoFileParser("water.hess")[0]
print(frame.hessian.shape)
if frame.vibrations is not None:
    print(frame.vibrations.source_mode_indices)
    print(frame.vibrations.frequencies.m_as("cm^-1"))
```

??? example "输出示例"

    水分子有 9 个笛卡尔坐标。下面的文件中，前三个平动和三个转动模式已投影为零。

    ```text
    (9, 9)
    [6, 7, 8]
    [1567.610851 3467.698182 3651.462209]
    ```

`hessian` 的两条轴均按源原子顺序排列，每个原子依次对应 x、y、z。
数值微分得到的矩阵可能略不对称，读取时保留原值。`only_extract_structure=True`
保留坐标和原子质量，跳过矩阵和频谱。文件缺少振动表时，读取器不会对 Hessian 重新对角化。

`frame.thermal_informations.frequency_scale_factor` 记录文件中的缩放因子。
频率已经包含该因子，读取时保留原值。单原子的三个平动模式全部投影为零时，
`frame.vibrations` 为空。若文件还包含拉曼光谱，`vibrations.raman_activities`
和 `vibrations.raman_depolarization_ratios` 分别给出每个模式的拉曼活性和退偏比。

## 解析依据

<!-- parsing-basis:start -->

[ORCA 振动分析](https://www.faccts.de/docs/orca/6.1/manual/contents/spectroscopyproperties/vibrations.html)介绍了频率和简正模式。字段和单位见[公共数据模型](../data_model.md)。

| 数据 | 文件中的记录 | 读取规则 |
| --- | --- | --- |
| <!-- feature-area:Geometry and Hessian --><!-- parsing-basis:Geometry and Hessian -->几何与 Hessian | `$atoms`、`$hessian`、`$charge`、`$multiplicity`、`$act_energy` | 坐标由 bohr 换算为 Å。按列号拼接完整的 `3N × 3N` 矩阵，单位为 `hartree / bohr**2`。能量为零的占位记录留空。 |
| <!-- feature-area:Vibrations, IR and Raman --><!-- parsing-basis:Vibrations, IR and Raman -->振动、红外与拉曼光谱 | `$vibrational_frequencies`、`$frequency_scale_factor`、`$normal_modes`、`$ir_spectrum`、`$raman_spectrum` | 按模式编号对齐频率、位移和光谱，保留虚频。五列和六列红外光谱均读取 `Int` 列（`km/mol`）。拉曼活性的单位为 `Å⁴/amu`，退偏比无量纲。 |

<!-- parsing-basis:end -->
