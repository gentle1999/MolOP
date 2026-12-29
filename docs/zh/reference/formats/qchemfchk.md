# Q-Chem 格式化检查点

<!-- format-support:qchemfchk -->

单独读取检查点时，用 `AutoFileParser("job.fchk")[0].wavefunction` 访问波函数。
要合并同次计算的[输出日志](https://github.com/cclib/cclib/blob/188089947029a71e51f9c423d84b91bf2d3b41bc/data/QChem/basicQChem6.0/water_hf_solvent_pcm_cpcm.out)和[检查点](https://github.com/cclib/cclib/blob/188089947029a71e51f9c423d84b91bf2d3b41bc/data/QChem/basicQChem6.0/water_hf_solvent_pcm_cpcm.fchk)，
将两份文件放在同一目录下，读取日志时传入 `sidecars=True`。

解压[格式样例包](../../../assets/examples/format-examples.zip)，进入 `qchem/` 目录运行示例。

```python
from molop import AutoFileParser

calc = AutoFileParser("water_hf_solvent_pcm_cpcm.out", sidecars=True).calculation
frame = calc.results
print(frame.qm_software, frame.energies.total_energy.m_as("hartree"))
print(frame.wavefunction.coefficients.shape)
print([s.kind for s in calc.sources_for("wavefunction.coefficients")])
```

??? example "输出示例"

    ```text
    Q-Chem -74.9676848576
    (7, 7)
    ['qchemfchk']
    ```

系数矩阵每行对应一个轨道，每列对应一个基函数。基组和系数完整时，
用 `frame.format_transform("molden")` 或 `frame.format_transform("wfn")` 导出波函数。

Q-Chem 和 Gaussian 都使用 `.fchk`、`.fch` 和 `.fck` 扩展名。建议使用自动识别。
原先识别为 [Gaussian](g16fchk.md) 的检查点，现在可能显示为 `source_format="qchemfchk"`。
缺少程序特有的记录时，`qm_software` 留空。检查点可能缺少能量和作业结束信息，
这些字段可从 [Q-Chem 日志](qchemout.md)读取。

文件含有 Gaussian 布局的 `NBond` 和 `IBond` 时，`frame.gaussian_connectivity`
可保留邻接对和已有键级。直接使用和伴随文件合并遵循同一套[连接表规则](g16fchk.md#connectivity)。

## 解析依据

<!-- parsing-basis:start -->

[Q-Chem 手册](https://manual.q-chem.com/6.1/qchem_manual.pdf#page=62)说明了如何用 `GUI = 2` 生成检查点。各字段和单位见[公共数据模型](../data_model.md)。

| 数据 | 原始记录 | 解释 |
| --- | --- | --- |
| <!-- feature-area:Producer and geometry --><!-- parsing-basis:Producer and geometry -->程序来源与几何 | `Pure Switching` 与 `Dipole_Data` 或 `Core Hamiltonian Matrix` 的组合、`Atomic numbers`、`Current cartesian coordinates` | 识别 Q-Chem 特有的记录组合，保留原子顺序，把 bohr 转换为 Å。`Dipole_Data` 的三个偶极矩分量以德拜为单位。头部方法位置只有 `R`、`U` 或 `RO` 时，仅记录自旋处理方式。 |
| <!-- feature-area:Basis and wavefunction --><!-- parsing-basis:Basis and wavefunction -->基组与波函数 | `Shell types`、`Primitive exponents`、`Alpha MO coefficients`、`Overlap Matrix`、`Total SCF Density` | 重建收缩基组，按轨道顺序读取各自旋通道，展开压缩存储的对称矩阵。用文件中的电子数确定占据数。 |
| <!-- feature-area:Companion files --><!-- parsing-basis:Companion files -->附加文件 | `Charge`、`Multiplicity`、坐标、基组和轨道能量 | 按日志的打印精度核对双方共有的数据。若有冲突则报错。只给最后一个几何结构补充匹配的数据。 |

<!-- parsing-basis:end -->
