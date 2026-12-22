# WFN 波函数

<!-- format-support:wfn -->

`wfn` 读取扩展名为 `.wfn` 的 Gaussian 型 WFN 文本，也可通过 `AutoMemoryParser`
读取字符串或字节。暂不写出 WFN，也不读取 XML 格式的 WFX。

```python
from molop import AutoFileParser

frame = AutoFileParser("ion.wfn")[0]
wf = frame.wavefunction
print(wf.n_orbitals, wf.n_functions, wf.spin_assignment)
p = wf.basis.functions[0]
print(p.center_index, p.cartesian_powers, wf.coefficients[0, 0])
```

??? example "输出示例"

    以 STO-3G 水分子阳离子的占据轨道为例，文件有 9 行和 21 列。

    ```text
    9 21 orbital_indices
    0 (0, 0, 0) 4.2267767
    ```

## 与 Molden 共用的数据结构

和 [Molden](molden.md) 一样，每个轨道对应 `wf.coefficients` 的一行。WFN 的每一列
对应一个笛卡尔高斯原函数。`primitive_count` 为 1，收缩权重为 1，原函数归一化和收缩
因子已包含在轨道系数中。`source_type_code` 保存 WFN 原始类型号。
同一波函数在两种文件中的列数可能不同，比较前要考虑各自的基函数与归一化约定。

## 占据数与自旋

WFN 可能只含占据轨道。`source_indices` 保存文件编号，缺失的虚轨道无法提供 LUMO。
`spin_assignment` 为 `reported` 时使用显式自旋标记。对于单占的轨道序列，
若编号只有一次跳跃且能量同时重新降低，则按两组轨道推断自旋，标记为 `orbital_indices`。
其余情况保留 `unknown`。不含轨道能量的 `CANMO` 仍可读取系数。

## 解析依据

<!-- parsing-basis:start -->

字段和单位见[公共数据模型](../data_model.md)。记录顺序参照 [XAIM 手册](https://www.quimica.urv.es/XAIM/Xaim-1.0.pdf#page=12)，扩展记录参照 [PySCF](https://pyscf.org/_modules/pyscf/tools/wfn_format.html) 和 [IOData](https://iodata.readthedocs.io/en/latest/_modules/iodata/formats/wfn.html)。

| 数据 | 文件中的记录 | 读取规则 |
| --- | --- | --- |
| <!-- feature-area:Centers and Gaussian primitives --><!-- parsing-basis:Centers and Gaussian primitives -->中心与原函数 | `NUCLEI`、`CENTRE ASSIGNMENTS`、`TYPE ASSIGNMENTS`、`EXPONENTS` | 中心编号转为零起点，坐标由 bohr 转为 Å。每个原函数按源类型号还原 x、y、z 的幂次。 |
| <!-- feature-area:Orbital coefficients and spin --><!-- parsing-basis:Orbital coefficients and spin -->轨道与自旋 | `MO`、`CANMO`、`END DATA`、`$MOSPIN` | 保留轨道顺序、占据数和 Hartree 能量。解析总能量与维里比，跳过 PySCF 固定写出的双零占位值。 |

<!-- parsing-basis:end -->
