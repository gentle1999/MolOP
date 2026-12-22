# Molden 波函数与振动

<!-- format-support:molden -->

用 `molden` 读取 `[Molden Format]` 文本。支持 `.molden`、`.moldenin`、`.moldeninput`、
`.mld`、`.molf`、`.molden.inp` 和 `.molden.input`，也能识别文件名 `molden`、`molden.inp`
和 `molden.input`。目前只提供读取。

```python
from molop import AutoFileParser

frame = AutoFileParser("water.molden")[0]
wf = frame.wavefunction
if wf is not None and wf.n_orbitals:
    print(wf.coefficients.shape, wf.spins[0])
    ao = wf.basis.functions[0]
    print(ao.center_index, wf.basis.exponents[ao.primitive_slice])
```

??? example "输出示例"

    以 PySCF 的 STO-3G 水分子为例，第一列包含三个原函数。

    ```text
    (7, 7) alpha
    0 [130.70932 23.808861 6.4436083] / bohr ** 2
    ```

## 读取轨道和基组

`wf.coefficients[i, j]` 是第 `i` 个轨道在第 `j` 个基函数上的系数。两个索引都从 0 开始。
`sp` 壳层的 s 和 p 共用指数，分开保存收缩系数。p 的三个方向引用同一段径向数据。
`[5D]`、`[7F]`、`[5D10F]`、`[9G]` 等标记决定角向函数的数量和顺序。
省略零系数的文件按显式列号还原，列号重复或越界会报错。

`[MO]` 中的 `Spin=Alpha` 也可能标记双占空间轨道。用 `wf.spin_resolved` 判断能否区分
两套自旋轨道。含有效核电荷时，`frame.atoms` 保存元素，`wf.nuclear_charges` 保存相应的核电荷。
文件可能省略芯电子，无法确认总电荷时可传入 `total_charge` 和 `total_multiplicity`。

## 读取振动和轨迹

只有 `[FR-COORD]` 和频率的文件也可读取。`frame.vibrations` 保留源文件提供的振动模式，
包括虚频。只有 `[GEOMETRIES] XYZ` 坐标序列时，每个构型对应一帧。
当前支持高斯基函数，暂不解析 `[STO]` 和 Z 矩阵轨迹。

## 解析依据

<!-- parsing-basis:start -->

字段和单位见[公共数据模型](../data_model.md)。坐标、角向顺序和振动记录参照 [Molden 格式说明](https://www.theochem.ru.nl/molden/molden_format.html)，芯电子扩展参照 [Molden2AIM](https://github.com/zorkzou/Molden2AIM)。

| 数据 | 文件中的记录 | 读取规则 |
| --- | --- | --- |
| <!-- feature-area:Coordinates and vibrations --><!-- parsing-basis:Coordinates and vibrations -->坐标与振动 | `[Atoms]`、`[FR-COORD]`、`[FREQ]`、`[FR-NORM-COORD]`、`[INT]` | 按坐标单位转换为 Å。振动坐标和位移按 bohr 读取，IR 强度及可选 Raman 活性按频率行对应。 |
| <!-- feature-area:Basis and orbitals --><!-- parsing-basis:Basis and orbitals -->基组与轨道 | `[GTO]`、角向标记、`[MO]`、`[Core]` 和 `[Pseudo]` | 指数用 bohr⁻²，轨道能量用 Hartree。只有基组时保留零行系数矩阵。归一化约定不明确时用 `source` 标记。 |

<!-- parsing-basis:end -->
