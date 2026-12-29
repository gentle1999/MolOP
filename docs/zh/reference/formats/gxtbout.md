# 独立版 g-xTB 输出

<!-- format-support:gxtbout -->

`gxtbout` 读取独立程序 `gxtb` 的 `.out`、`.log`、`.gxtbout` 或 `.gxtb` 日志。
带 `xtb --gxtb` 的日志用 [xtbout](xtbout.md) 读取。`AutoFileParser` 会根据横幅和
程序信息自动区分两种输出。两者的 `frame.method` 都可以是 `"g-xTB"`。

解压[格式样例包](../../../assets/examples/format-examples.zip)，进入 `gxtb/` 目录运行示例。

```python
from molop import AutoFileParser

job = AutoFileParser("stdout.out", sidecars=True)
frame = job[-1]
print(job.source_format, frame.method, frame.charge, frame.multiplicity)
if frame.energies is not None:
    print(frame.energies.total_energy.m_as("hartree"))
```

??? example "输出示例"

    独立版 gxtb 计算中性水分子的输出如下。

    ```text
    gxtbout g-xTB 0 1
    -76.43747205
    ```

## 判断有哪些结果

独立版通常在版本行写入编译日期。`qm_software_version` 保留原文。每次运行对应一帧，
可读取单点、梯度和数值频率结果。只打印文件名时，默认保留空坐标。
上例显式启用了[附加文件](xtbaux.md)读取。若日志拼接了多次计算，合并前在
`AutoFileParser` 中加上 `only_last_frame=True`，并确认附加文件属于最后一次运行。

没有坐标时，完整的逐原子表仍可提供 `frame.source_atom_count` 和
`frame.source_atomic_numbers`。这两个字段用于核对配套几何的原子数和顺序。
仅有元素表时，`frame.atoms` 和 `frame.coords` 为空。写出振动还需要与几何对应的位移。

`charge_spin_populations.populations["eeq_bc_charges"]` 来自 EEQ-BC 表的 `q` 列。
`polarizability.dipole` 取电子结构计算后的偶极矩。`vibspec` 可补充精度更高的频率，
`g98.out` 可补充振动位移。暂不读取二进制重启文件，也不写出日志。

## 解析依据

<!-- parsing-basis:start -->

字段和单位见[公共数据模型](../data_model.md)。程序版本和命令行参照 [gxtb 1.1](https://github.com/grimme-lab/g-xtb/blob/v1.1.0/README.md) 和 [g-xTB 项目说明](https://github.com/grimme-lab/g-xtb)。

| 数据 | 文件中的记录 | 读取规则 |
| --- | --- | --- |
| <!-- feature-area:Standalone runs --><!-- parsing-basis:Standalone runs -->独立版计算 | `g-xTB(EEQ BC) version`、`charge`、`nopen`、`total`、`wall time for total` | 保存编译标识、电子态和计时。总能量使用 Hartree，多重度按 `nopen + 1` 读取。 |
| <!-- feature-area:Electronic properties --><!-- parsing-basis:Electronic properties -->电子性质 | `eigenvalues`、`occ.`、`eps`、`q`、Wiberg 表、`dipole moment` | 轨道本征值由 eV 转为 Hartree。分开的 α、β 轨道按各自的编号读取，未打印的键级保持未知。 |
| <!-- feature-area:Frequencies and companions --><!-- parsing-basis:Frequencies and companions -->振动与附加文件 | `vibrational frequencies`、`IR intensities`、`vibspec`、`g98.out` | 频率和强度同步去除开头投影的平移和转动。无编号的振动保留空源编号。 |

<!-- parsing-basis:end -->
