# WFN 波函数

<!-- format-support:wfn -->

`wfn` 读取扩展名为 `.wfn` 的 Gaussian 型 WFN 文本，也可通过 `AutoMemoryParser`
读取字符串或字节。写出时使用固定列宽的 Gaussian WFN 格式。暂不支持 XML 格式的 WFX。

解压[格式样例包](../../../assets/examples/format-examples.zip)，进入 `wavefunction/` 目录运行示例。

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

## 写出 WFN 波函数

默认写出所有已保存的轨道，包括虚轨道。下例用 `occupied_only=True` 只写出占据数为正的轨道，
分数占据的自然轨道也会保留。写出需要元素和与波函数取向一致的笛卡尔坐标。
`wavefunction.orientation` 为 `"standard"` 时使用 `standard_coords`，其他情况使用 `coords`。
`wavefunction` 必须提供高斯基组 `basis`、实数轨道系数 `coefficients`、占据数 `occupations`
和每个中心的有效核电荷 `nuclear_charges`。
Gaussian 日志中的轨道系数精度有限，有配套 FCHK 时建议优先使用。

```python
from molop import AutoFileParser, AutoMemoryParser

frame = AutoFileParser("ion.fchk")[-1]
text = frame.format_transform(
    "wfn", occupied_only=True, file_path="occupied.wfn", write_to_disk=True
)
print(AutoMemoryParser(text)[0].wavefunction.coefficients.shape)
```

??? example "输出示例"

    STO-3G 水分子阳离子有 5 个占据的 α 轨道和 4 个占据的 β 轨道。展开后每行有 21 个原函数系数。

    ```text
    (9, 21)
    ```

写出器将 s 到 h 的笛卡尔或球谐壳层展开为笛卡尔原函数，把收缩与归一化因子并入轨道系数。
每个壳层的 `scale_factor` 必须为 1。固定列宽最多容纳 999 个原子，数值超出字段宽度时会报错。

第一行标题记录电荷和多重度。轨道能量、总能量或维里比缺失时，对应数值栏填零，
标题分别标注 `no-mo-energy`、`no-total` 或 `no-virial`。MolOP 回读时还原缺失值。
其他程序可能把占位值读成真实的零。自旋信息可用时，文件末尾附带 `$MOSPIN` 记录。

## 解析依据

<!-- parsing-basis:start -->

字段和单位见[公共数据模型](../data_model.md)。
[IOData 读取器](https://iodata.qcdevs.org/_modules/iodata/formats/wfn.html)展示了记录顺序。
轨道记录和末尾的能量占位值可对照 [PySCF 写出代码](https://pyscf.org/_modules/pyscf/tools/wfn_format.html)。

| 数据 | 文件中的记录 | 读取规则 |
| --- | --- | --- |
| <!-- feature-area:Centers and Gaussian primitives --><!-- parsing-basis:Centers and Gaussian primitives -->中心与原函数 | `NUCLEI`、`CENTRE ASSIGNMENTS`、`TYPE ASSIGNMENTS`、`EXPONENTS` | 中心编号转为零起点，坐标由 bohr 转为 Å。每个原函数按源类型号还原 x、y、z 的幂次。 |
| <!-- feature-area:Orbital coefficients and spin --><!-- parsing-basis:Orbital coefficients and spin -->轨道与自旋 | `MO`、`CANMO`、`END DATA`、`$MOSPIN` | 保留轨道顺序、占据数和 Hartree 能量。解析总能量与维里比，跳过 PySCF 固定写出的双零占位值。 |
| <!-- feature-area:Wavefunction export --><!-- parsing-basis:Wavefunction export -->写出波函数 | `GAUSSIAN`、`MO`、`END DATA` 和 `$MOSPIN` | 用 bohr 和 Hartree 写出固定列宽的原函数与轨道数据。自旋编号 1、2、3 分别表示 α、β 和共享空间轨道。 |

<!-- parsing-basis:end -->
