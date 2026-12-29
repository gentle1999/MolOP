# ORCA 波函数 JSON

<!-- format-support:orcajson -->

`orcajson` 读取 `orca_2json` 导出的 `Molecule` 对象。若已有 [ORCA 输出](orcaout.md)，
可以用 `AutoFileParser("ion.out", sidecars=True)` 同时读取同目录的 `ion.json`。
也可以直接读取导出文件。二进制 `.gbw` 和仅有性质汇总的 JSON 不在支持范围内。

解压[格式样例包](../../../assets/examples/format-examples.zip)，进入 `orca/` 目录运行示例。

```python
from molop import AutoFileParser

frame = AutoFileParser("ion.json")[0]
wf = frame.wavefunction
if wf is not None:
    print(frame.charge, frame.multiplicity)
    print(wf.coefficients.shape, wf.electron_count)
    print(sorted(wf.density_matrices))
```

??? example "输出示例"

    水阳离子的 UHF/STO-3G 算例导出了总密度和自旋密度。α、β 各有 7 条轨道，共用 7 个基函数。

    ```text
    1 2
    (14, 7) 9.0
    ['scfp', 'scfr']
    ```

`wavefunction.coefficients` 的每一行是一条分子轨道，列顺序与导出的原子轨道一致。
`wavefunction.source_indices` 在每个自旋通道内从 0 开始。导出选项决定文件是否包含
`basis`、`overlap_matrix` 和 `density_matrices`。同一套[波函数数据模型](../data_model.md)
也用于 [Molden](molden.md) 和 [WFN](wfn.md)。

## 解析依据

<!-- parsing-basis:start -->

导出选项见 [ORCA 6.1 的 orca_2json 手册](https://www.faccts.de/docs/orca/6.1/manual/contents/utilitiesvisualization/orca_2json.html)。字段和单位见[公共数据模型](../data_model.md)。

| 数据 | 文件中的记录 | 读取规则 |
| --- | --- | --- |
| <!-- feature-area:Molecule and populations --><!-- parsing-basis:Molecule and populations -->分子与布居 | `Atoms`、`CoordinateUnits`、`Charge`、`Multiplicity`、`HFTyp` | 按原子编号读取元素、坐标、Mulliken 和 Löwdin 电荷及自旋布居。按声明的单位将坐标换算为 Å。 |
| <!-- feature-area:Wavefunction and AO matrices --><!-- parsing-basis:Wavefunction and AO matrices -->波函数与 AO 矩阵 | `Basis`、`BasisFunctions`、`MolecularOrbitals`、`S-Matrix`、`Densities` | 读取实数轨道系数、能量、占据数、对称性和 AO 矩阵。非限制性轨道按 α、β 两个等长区块读取。辅助基组和高阶密度张量不并入轨道基组。 |

<!-- parsing-basis:end -->
