# VASP vasprun.xml

<!-- format-support:vasprun -->

用 `AutoFileParser` 读取 `vasprun.xml`。MolOP 识别 `vasprun.xml-relax` 等带标签的文件名，
以及扩展名为 `.xml` 和 `.vasprun` 的文件。需要手动指定这个只读格式时，
传入 `parser_detection="vasprun"`。VASP 文本输出见 [OUTCAR](vaspout.md)。

下例读取外压下含两个碳原子的晶胞，取最后一个离子步。若文件中有力数据，每个原子占一行。

解压[格式样例包](../../../assets/examples/format-examples.zip)，进入 `vasp/` 目录运行示例。

```python
from molop import AutoFileParser

frame = AutoFileParser("vasprun.xml", only_last_frame=True)[0]
print(frame.atoms)
print(round(frame.energies.total_energy.m_as("eV"), 6))
print(frame.forces.shape)
```

??? example "输出示例"

    ```text
    [6, 6]
    -20.247201
    (2, 3)
    ```

每个 `calculation` 对应一帧。解析器要求 XML 文档完整，跳过能带、态密度数组和响应张量。XML 标签闭合无法证明计算已经收敛。查看收敛和终止信息请读取 [OUTCAR](vaspout.md)。

`energies.total_energy` 依次选用 `energy_sigma_zero`、`energy_without_entropy`、`free_energy` 中第一个可用的值。存在外压时，解析器从离子步总能量扣除压强与体积的乘积。传入 `capture_source_evidence=True` 后，可在 `frame.energies.observations` 中核对 XML 原始数值。

## 解析依据

<!-- parsing-basis:start -->

记录类型和单位见 [VASP XML 规范](https://vasp.at/wiki/Vasprun.xml)和[公共数据模型](../data_model.md)。

| 数据 | 源记录 | 解释 |
| --- | --- | --- |
| <!-- feature-area:Ionic steps --><!-- parsing-basis:Ionic steps -->离子步 | `atominfo`、`incar`、`parameters`、`calculation/structure` | 按原子顺序读取元素，按类型读取文件提供的原子质量。分数坐标行向量乘以当前步的 `cell` 矩阵得到以 Å 为单位的笛卡尔坐标 `coords`。`pbc` 的三个标志均为真。 |
| <!-- feature-area:Energies and forces --><!-- parsing-basis:Energies and forces -->能量与力 | `calculation/energy`、`scstep/energy`、`forces`、`stress` 以及名为 `efermi` 的 `dos/i` | 离子步自由能含[外压项](https://vasp.at/wiki/PSTRESS)。为兼容[旧版 XML 的能量标签](https://vasp.at/forum/viewtopic.php?p=19242)，若离子步总能量之前的最后一次 SCF 循环提供了相应能量差，解析器用该差值进行修正。力保留原符号，单位为 eV/Å。应力用 kbar，费米能用 eV。`ISIF=0` 或 `1` 时省略完整应力张量。 |

<!-- parsing-basis:end -->
