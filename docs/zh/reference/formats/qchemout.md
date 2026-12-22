# Q-Chem 输出

<!-- format-support:qchemout -->

用 `AutoFileParser` 读取 Q-Chem 的单点、几何优化和谐振频率计算。读取器根据文件头识别
`.out`、`.log`、`.qcout` 和 `.qchemout` 文件。在这个[水分子示例](https://github.com/cclib/cclib/blob/188089947029a71e51f9c423d84b91bf2d3b41bc/data/QChem/basicQChem5.4/water_mp2.out)中，
日志先给出 SCF 能量，随后才打印 MP2 总能量。

```python
from molop import AutoFileParser

job = AutoFileParser("water_mp2.out")
frame = job.calculation.results
print(frame.qm_software, frame.method, frame.basis_set)
print(frame.energies.reference_energy.m_as("hartree"))
print(frame.energies.total_energy.m_as("hartree"))
```

??? example "输出示例"

    ```text
    Q-Chem MP2 STO-3G
    -74.9643287618
    -75.00228214
    ```

几何优化时，遍历 `job` 可逐步读取坐标、能量和力。只保留最后一个几何结构时，传入
`only_last_frame=True`。多段作业可通过 `job.calculation.stages` 分段查看。
若最后一段在打印坐标前就中断，`job.calculation.results` 为 `None`。

判断计算是否成功时，同时查看 `frame.status.scf_converged` 和
`frame.status.normal_terminated`。SCF 收敛后，后续计算仍可能报错，日志也可能截断。
缺少结束标记时，后一个字段为 `None`。

要读取轨道系数，可传入 `sidecars=True`，让 MolOP 查找匹配的
[Q-Chem 格式化检查点](qchemfchk.md)。如何指定路径和追溯字段来源，见[附加文件指南](../../guides/parsing.md)。

## 解析依据

<!-- parsing-basis:start -->

[Q-Chem 输出说明](https://manual.q-chem.com/6.3/Ch3.S6.SS1.html)介绍日志各部分的内容，[任务设置说明](https://manual.q-chem.com/6.0/Ch3.S4.SS1.html)介绍 `$rem`。各字段和单位见[公共数据模型](../data_model.md)。

| 数据 | 原始记录 | 解释 |
| --- | --- | --- |
| <!-- feature-area:Jobs and settings --><!-- parsing-basis:Jobs and settings -->作业与设置 | `Welcome to Q-Chem`、`Running Job`、`$molecule`、`$rem`、`Total job time` | 读取版本、电荷、多重度、任务、方法、基组、溶剂和耗时。只有显式指定 `$molecule read` 时，才沿用前一段的电荷和多重度。 |
| <!-- feature-area:Energies and status --><!-- parsing-basis:Energies and status -->能量与状态 | `SCF energy in the final basis set`、`Total energy =`、`MP2 total energy`、`Convergence criterion met`、作业结束标记 | 分开保存 SCF 参考能量和相关方法的总能量，单位为 hartree。分别判断 SCF 收敛、优化收敛和作业终止状态。 |
| <!-- feature-area:Optimization and derivatives --><!-- parsing-basis:Optimization and derivatives -->几何优化和导数 | `Standard Nuclear Orientation`、`Gradient of SCF Energy`、`Hessian of the SCF Energy`、`Optimization Cycle` | 每次计算使用的几何结构对应一帧。有 PCM 修正时，优先使用修正后的总梯度。梯度取负后得到力，单位为 hartree/bohr。完整的笛卡尔 Hessian 使用 hartree/bohr²。LIBOPT3 在启动和结束时重复打印的坐标不增加帧数。 |
| <!-- feature-area:Orbitals and populations --><!-- parsing-basis:Orbitals and populations -->轨道与布居 | `Alpha MOs`、`Beta MOs`、`Final Alpha MO Coefficients`、Mulliken、`Dipole Moment` | 保留自旋通道和占据、虚轨道标记。仅从完整的最终 SCF 矩阵读取系数。电荷和自旋密度按原子顺序排列。 |
| <!-- feature-area:Vibrations and thermochemistry --><!-- parsing-basis:Vibrations and thermochemistry -->振动与热化学 | `Mode`、`Frequency`、`IR Intens`、`Raman Intens`、`Total Enthalpy` | 频率保留原顺序和负号，单位为 cm⁻¹。跳过有限差分的辅助能量。焓校正量存入 `thermal_informations.TCH`，单位为 kcal/mol。 |
| <!-- feature-area:Companion files --><!-- parsing-basis:Companion files -->附加文件 | 同名 FCHK、Molden、WFN 或 Cube | 按顺序选取一份波函数文件，还可读取一份网格。核对原子顺序、坐标和共有的结果后，补充到最后一帧。 |

<!-- parsing-basis:end -->
