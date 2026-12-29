# Molden 波函数与振动

<!-- format-support:molden -->

用 `molden` 读取 `[Molden Format]` 文本。支持 `.molden`、`.moldenin`、`.moldeninput`、
`.mld`、`.molf`、`.molden.inp` 和 `.molden.input`，也能识别文件名 `molden`、`molden.inp`
和 `molden.input`。写出时默认使用 `.molden` 扩展名。

解压[格式样例包](../../../assets/examples/format-examples.zip)，进入 `wavefunction/` 目录运行示例。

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

## 写出 Molden 波函数

写出轨道需要元素和与波函数取向一致的笛卡尔坐标。`wavefunction.orientation` 为 `"standard"` 时，
写出器使用 `standard_coords`，其他情况使用 `coords`。`wavefunction` 必须提供高斯基组 `basis`、
实数轨道系数 `coefficients`、占据数 `occupations` 和每个中心的有效核电荷 `nuclear_charges`。
若日志只列出能级，可用 `sidecars=True` 读取匹配的 Gaussian FCHK 或 ORCA 分子 JSON。

```python
from molop import AutoFileParser, AutoMemoryParser

source = AutoFileParser("ion.fchk")
text = source.format_transform("molden", file_path="ion.molden", write_to_disk=True)
print(AutoMemoryParser(text)[0].wavefunction.coefficients.shape)
```

??? example "输出示例"

    STO-3G 水分子阳离子的两套自旋轨道各有 7 行。

    ```text
    (14, 7)
    ```

默认保留所有已有轨道，`occupied_only=True` 仅保留占据数大于零的轨道。
`[GTO]` 支持 s 到 g 壳层。同一角动量同时出现球谐和笛卡尔壳层时，MolOP 将该角动量的壳层统一写成笛卡尔表示。
从 [WFN](wfn.md) 导出时，原始收缩关系已丢失，MolOP 用未收缩的笛卡尔壳层表示同一组轨道。

写出器处理 ORCA 的球谐函数相位和已并入收缩系数的归一化因子。
若 `basis.normalization` 为 `source`，写出时按归一化原函数解释收缩系数。
MolOP 保留源轨道的范数。源数据偏离单位范数时，严格检查归一化的程序可能拒绝读取。
没有轨道能量的自然轨道在 `Ene` 栏填零，标题中的 `no-mo-energy` 让 MolOP 回读时将能量还原为空。

## 振动和轨迹

只有 `[FR-COORD]` 和频率的文件也可读取。`frame.vibrations` 保留源文件提供的振动模式，
包括虚频。只有 `[GEOMETRIES] XYZ` 坐标序列时，每个构型对应一帧。
当前支持高斯基函数，暂不解析 `[STO]` 和 Z 矩阵轨迹。

默认写出时，只要存在 `wavefunction` 或 `molecular_orbitals.coefficients`，或者指定了
`occupied_only=True`，写出器就会检查轨道数据，缺少必要字段时会报错。
其他情况下，若元素、坐标、频率和笛卡尔振动位移齐全，
MolOP 会写出 `[FREQ]`、`[FR-COORD]`、`[FR-NORM-COORD]`，并在报告中标记
`vibrations_only`。有红外强度时还会写出 `[INT]`，其中第二列可保存拉曼活性。
缺少位移、仅有质量加权位移或缺失所需的取向坐标时，无法写出完整振动记录。

仅需几何时，显式设置 `structure_only=True`。单帧或拆分文件使用 `[Atoms] Angs`，
合并多帧时使用 `[GEOMETRIES] XYZ`。这两种输出都不写轨道或振动。
`structure_only` 与 `occupied_only` 均为布尔值，默认为 `False`，不能同时启用。

## 解析依据

<!-- parsing-basis:start -->

字段和单位见[公共数据模型](../data_model.md)。坐标、角向顺序和振动记录参照 [Molden 格式说明](https://www.theochem.ru.nl/molden/molden_format.html)，芯电子扩展参照 [Molden2AIM](https://github.com/zorkzou/Molden2AIM)。

| 数据 | 文件中的记录 | 读取规则 |
| --- | --- | --- |
| <!-- feature-area:Coordinates and vibrations --><!-- parsing-basis:Coordinates and vibrations -->坐标与振动 | `[Atoms]`、`[FR-COORD]`、`[FREQ]`、`[FR-NORM-COORD]`、`[INT]` | 按坐标单位转换为 Å。振动坐标和位移按 bohr 读取，IR 强度及可选 Raman 活性按频率行对应。 |
| <!-- feature-area:Basis and orbitals --><!-- parsing-basis:Basis and orbitals -->基组与轨道 | `[GTO]`、角向标记、`[MO]`、`[Core]` 和 `[Pseudo]` | 指数用 bohr⁻²，轨道能量用 Hartree。只有基组时保留零行系数矩阵。归一化约定不明确时用 `source` 标记。 |
| <!-- feature-area:Wavefunction export --><!-- parsing-basis:Wavefunction export -->写出波函数 | `[Atoms]`、`[GTO]`、角向标记和 `[MO]` | 坐标用 bohr。按目标角向顺序写出各列，空间轨道使用 Alpha 标签和完整占据数。 |

<!-- parsing-basis:end -->
