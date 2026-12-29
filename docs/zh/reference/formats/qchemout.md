# Q-Chem 输出

<!-- format-support:qchemout -->

用 `AutoFileParser` 读取 Q-Chem 的单点、优化、振动频率、IRC、势能面扫描和激发态计算。读取器根据文件头识别
`.out`、`.log`、`.qcout`、`.qout` 和 `.qchemout` 文件。在这个[水分子示例](https://github.com/cclib/cclib/blob/188089947029a71e51f9c423d84b91bf2d3b41bc/data/QChem/basicQChem5.4/water_mp2.out)中，
日志先给出 SCF 能量，随后才打印 MP2 总能量。

解压[格式样例包](../../../assets/examples/format-examples.zip)，进入 `qchem/` 目录运行示例。
下文的结果来自包内的节选日志。上游完整日志包含更多计算步骤，`qchem/README.md` 列出了各文件保留的记录。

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

## 提取 IRC 和势能面扫描点

遍历 `job` 可以看到每个求值结构，包括试探步。要画反应路径或势能曲线，直接遍历
`job.path_frames`。其中每一帧都带有坐标、能量和 `path_point`，日志中有梯度时还会给出力。
中断时最后一帧可能是试探步，因此提取路径时请读取完整作业。

样例 `ts_30_irc.out` 节选自 [IRC 完整日志](https://github.com/cclib/cclib-data/blob/fe0f0f7fa4a36e3693a6ec36c5ce6250627bd7cf/QChem/QChem5.3/ts_30_irc.out)，两个分支都从过渡态出发。
[RPATH 设置](https://manual.q-chem.com/6.3/Ch9.S7.SS1.html)指定起始方向。仅凭方向的正负号无法判断哪一支通往产物。

```python
from molop import AutoFileParser

job = AutoFileParser("ts_30_irc.out")
for frame in job.path_frames[:2]:
    point = frame.path_point
    print(point.direction, point.step, point.path_length, point.energy.m_as("hartree"))
```

??? example "输出示例"

    ```text
    1 1 0.0 -230.065574
    1 2 0.1499 -230.067389
    ```

`displacement` 是当前结构到起点的直线距离，`path_length` 是累计路径长度。
它们和 `gradient_norm` 都采用日志所示坐标系 `coordinate_system` 下的原子单位。
每个分支的步号从 1 开始。要获取精度更高的能量，读取 `frame.energies.total_energy`。

[键长扫描示例](https://github.com/materialsproject/pymatgen-core/blob/99792fe92bf328decad5d0dbe0cfa8c6bb9a1bd7/test-files/io/qchem/new_qchem_files/pes_scan_single_variable.qout)扫描第 3 和第 6 个原子间的距离。
MolOP 的原子索引从 0 开始。各轴的顺序和单位由[扫描定义](https://manual.q-chem.com/6.3/ex_Rest-1.html)决定，二维扫描也遵循相同规则。

```python
from molop import AutoFileParser

job = AutoFileParser("pes_scan_single_variable.qout")
axis = job.task_requests[0].scan_coordinates[0]
print(axis.kind, axis.atom_indices)
for frame in job.path_frames[:2]:
    point = frame.path_point
    print(point.values[0].m_as("angstrom"), point.energy.m_as("hartree"))
```

??? example "输出示例"

    ```text
    distance (2, 5)
    1.5 -350.1003497984
    1.51 -350.100394039
    ```

`point.values` 保存日志报告的扫描坐标，距离用 Å，角度用度。缺少可识别的 `$scan`
定义时保留原始数值，单位未知。能匹配所有扫描轴时，`point.actual_values` 给出约束表里的实测值。
冻结扫描不做优化，此时 `converged` 可以是 `None`。

## 读取激发态

[TDDFT 完整日志](https://github.com/cclib/cclib-data/blob/fe0f0f7fa4a36e3693a6ec36c5ce6250627bd7cf/QChem/QChem5.2/qchem_tddft_rpa.out)给出 5 个单重态和 5 个三重态，
节选文件 `qchem_tddft_rpa.out` 保留了全部 10 个态。
`frame.excited_state_requests[0].nroots` 记录请求的根数。
[CIS 设置](https://manual.q-chem.com/6.3/sec_CIS-jobcontrol.html)和 [TDDFT 设置](https://manual.q-chem.com/6.3/subsec_TDDFT-Control.html)决定求解方法及自旋类别。
用 `len(states)` 查看最终方法实际打印的态数。

```python
from molop import AutoFileParser

frame = AutoFileParser("qchem_tddft_rpa.out")[0]
states = frame.electronic_states
print(len(states.preliminary_states), len(states))
state = states[5]
print(state.root, state.multiplicity, state.excitation_energy.m_as("eV"))
print(state.oscillator_strength, len(states.to_spectrum().transitions))
```

??? example "输出示例"

    ```text
    10 10
    6 1 5.6306
    0.0126525401 10
    ```

设为 `RPA = TRUE` 时，初步求解的 CIS 或 TDA 态保存在 `states.preliminary_states` 中。
态表和光谱只使用最终结果。如果完整响应计算在打印任何根之前失败，仍可查看初步结果，此时光谱为空。
`RPA = 2` 表示直接求解完整响应。开壳层计算可能只报告 `state.properties["spin_square"]`，
多重度留空。

如果输出包含[激发态分析](https://manual.q-chem.com/6.3/ex_StateAnal_MolDen.html)，
`state.dipole` 表示由未弛豫密度得到的激发态永久偶极矩，
`state.transition_dipole` 表示从基态到该态的跃迁偶极矩。两者均以 debye 为单位。
在 `state.charge_spin_populations` 中，`mulliken_charges` 是该态的原子电荷，
`mulliken_delta_charges` 是相对参考态的电荷变化，`mulliken_transition_charges` 是跃迁电荷。
无法唯一匹配到某个根时，对应属性留空。

## 核对轨道和频率结果

- [轨道输出设置](https://manual.q-chem.com/6.3/Ch4.S3.SS2.html)决定打印哪些系数。`frame.molecular_orbitals`
  保留全部已打印的能级，`frame.wavefunction` 可能只含占据轨道和少量虚轨道。
  若日志给出完整的[通用基组](https://manual.q-chem.com/6.3/sec_Basis_Customization.html)，且 s、p 或 sp 壳层均能匹配，可以直接写出
  Molden 和 WFN。缺少收缩系数或包含更高角动量时，可用 `sidecars=True` 读取匹配的
  [格式化检查点](qchemfchk.md)。路径和来源追溯见[附加文件指南](../../guides/parsing.md)。
  检查点中的[连接表](g16fchk.md#connectivity)通过匹配检查后，保存在 `frame.gaussian_connectivity` 中。
- 从 `frame.charge_spin_populations` 读取基态的[原子布居](https://manual.q-chem.com/6.3/subsec_pop_anal.html)，
  从 `frame.polarizability.dipole` 读取基态永久偶极矩。
  对于 [SM12](https://manual.q-chem.com/6.3/ex_SMx-User-Solvent.html)，只有 SCF 收敛时才采用最后一次迭代的
  CM5PAC 或 ChElPG 电荷。若另有最终布居分析表，优先使用该表。
- [振动分析](https://manual.q-chem.com/6.3/Ch10.S7.SS1.html)打印的笛卡尔 Hessian 在 `frame.hessian` 中。
  `frame.thermal_informations` 保留第一张 RRHO 表，其中总焓一栏表示焓校正量 `TCH`。
  其他温度及[准 RRHO 校正](https://manual.q-chem.com/6.3/sect_qrrho.html)保存在 `frame.thermal_variants` 中，
  每项都有自己的 `entropy_model` 和温压条件。

## 解析依据

<!-- parsing-basis:start -->

[Q-Chem 输出说明](https://manual.q-chem.com/6.3/Ch3.S6.SS1.html)介绍日志各部分的内容，[任务设置说明](https://manual.q-chem.com/6.0/Ch3.S4.SS1.html)介绍 `$rem`。各字段和单位见[公共数据模型](../data_model.md)。

| 数据 | 原始记录 | 解释 |
| --- | --- | --- |
| <!-- feature-area:Jobs and settings --><!-- parsing-basis:Jobs and settings -->作业与设置 | `Welcome to Q-Chem`、`Running Job`、`$molecule`、`$rem`、`Total job time` | 读取版本、电荷、多重度、任务、方法、基组、溶剂和耗时。只有显式指定 `$molecule read` 时，才沿用前一段的电荷和多重度。 |
| <!-- feature-area:Energies and status --><!-- parsing-basis:Energies and status -->能量与状态 | `SCF energy in the final basis set`、`Total energy =`、`MP2 total energy`、`Convergence criterion met`、作业结束标记 | 分开保存 SCF 参考能量和相关方法的总能量，单位为 hartree。分别判断 SCF 收敛、优化收敛和作业终止状态。 |
| <!-- feature-area:Optimization and derivatives --><!-- parsing-basis:Optimization and derivatives -->几何优化和导数 | `Standard Nuclear Orientation`、`Gradient of SCF Energy`、`Hessian of the SCF Energy`、`Final Hessian.`、`Optimization Cycle` | 每次计算使用的几何结构对应一帧。有 PCM 修正时，优先使用修正后的总梯度。梯度取负后得到力，单位为 hartree/bohr。完整的笛卡尔 Hessian 使用 hartree/bohr²。LIBOPT3 在启动和结束时重复打印的坐标不增加帧数。 |
| <!-- feature-area:Intrinsic reaction coordinates --><!-- parsing-basis:Intrinsic reaction coordinates -->内禀反应坐标 | `RPATH`、`Reaction path following`、`Step`、`S_lin`、`S_tot` | 保留分支方向及从 1 开始的步号。只还原起点而未重新求值的坐标不增加帧数。 |
| <!-- feature-area:Potential energy scans --><!-- parsing-basis:Potential energy scans -->势能面扫描 | `PES_SCAN`、`$scan`、`PES scan, value`、`Summary of potential scan` | 读取网格点能量及对应的最终几何结构。只有汇总表的能量与源帧按顺序匹配时，才用汇总行补充结果。 |
| <!-- feature-area:Electronic transitions --><!-- parsing-basis:Electronic transitions -->电子跃迁 | `CIS_N_ROOTS`、`TDDFT/TDA Excitation Energies`、`TDDFT Excitation Energies`、`Trans. Mom.`、`Strength`、`Excited State Analysis` | 激发能用 eV，态总能量用 hartree。保留 X/Y 振幅的符号。按根编号和自旋匹配各态的布居。吸收光谱排除激发态之间的跃迁。 |
| <!-- feature-area:Orbitals and populations --><!-- parsing-basis:Orbitals and populations -->轨道与布居 | `Alpha MOs`、`Beta MOs`、`Final Alpha MO Coefficients`、`PRINT_ORBITALS`、Mulliken、CM5PAC、ChElPG、`Dipole Moment` | 保留自旋通道和已打印的轨道系数。电荷和自旋密度按原子顺序排列。 |
| <!-- feature-area:Vibrations and thermochemistry --><!-- parsing-basis:Vibrations and thermochemistry -->振动与热化学 | `Mode`、`Frequency`、`IR Intens`、`Raman Intens`、`Total Enthalpy`、`QRRHO-Total Entropy` | 频率保留原顺序和负号，单位为 cm⁻¹。跳过有限差分的辅助能量。焓校正量存入 `thermal_informations.TCH`，单位为 kcal/mol。 |
| <!-- feature-area:Companion files --><!-- parsing-basis:Companion files -->附加文件 | 同名 FCHK、Molden、WFN 或 Cube | 按顺序选取一份波函数文件，还可读取一份网格。核对原子顺序、坐标和共有的结果后，补充到最后一帧。 |

<!-- parsing-basis:end -->
