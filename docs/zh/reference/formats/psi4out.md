# Psi4 输出

<!-- format-support:psi4out -->

用 `AutoFileParser` 读取 `.out`、`.log`、`.dat` 或 `.psi4out` 文件。MolOP 根据内容识别 `psi4out`，支持 Psithon 输出和带 SCF 参考态及结构表的 PsiAPI 日志。读取已有结果无需安装 Psi4。

## 读取优化后的振动频率

把 [water_optfreq.out](../../../assets/examples/psi4/water_optfreq.out) 保存到当前目录。这个例子先对水分子进行几何优化，共求值 5 次，再对最终结构计算振动频率，因此有 2 个阶段、6 帧结构。

```python
from molop import AutoFileParser

job = AutoFileParser("water_optfreq.out", capture_source_evidence=True)
print([stage.frame_count for stage in job.calculation.stages])
frame = job.calculation.results
print(frame.vibrations.frequencies.m_as("1/cm"))
print(round(frame.thermal_informations.G_T.m_as("hartree/particle"), 8))
```

??? example "示例输出"

    ```text
    [5, 1]
    [2170.0369 4139.9617 4391.0368]
    -74.95926012
    ```

只读最后一帧及其结果可传入 `only_last_frame=True`。只要结构时用 `only_extract_structure=True` 跳过性质表。有限差分计算保留参考结构，位移子任务不计入轨迹。没有打印笛卡尔 Hessian 时，对应字段为空。振动模式的原始编号保存在 `source_mode_indices`。

读取 IRC 时，`job.path_frames` 只包含已接受的路径点。遍历 `job` 还能看到起始结构和试探步。明确指定反向时，`frame.path_point.direction` 为 `-1`。没有打印的路径距离保持为空。MolOP 不会根据输入脚本中的任意 Python 循环推断扫描轴。

## 选择合适的能量

- `frame.energies.electronic_energy` 保存已识别方法的计算结果。例如 CCSD 已收敛但三重激发修正失败时，CCSD(T) 的目标能量仍可能为空。
- `reference_energy` 保存 HF 或 Kohn–Sham 参考能量。通用属性 `total_energy` 会按顺序回退到可用的低级别能量。比较不同方法时，先检查 `electronic_energy` 和 `frame.status`。
- 传入 `capture_source_evidence=True` 后，`energies.observations` 保留总能量和修正项的原始标签。各方法的能量定义见 [MP2](https://psicode.org/psi4manual/master/dfmp2.html)、[CI](https://psicode.org/psi4manual/master/detci.html) 和[高阶相关方法](https://psicode.org/psi4manual/master/fnocc.html)。

## 读取其他性质

`frame.molecular_orbitals` 可能只有能级。传入 `sidecars=True` 可以读取配套的 [Psi4 FCHK](psi4fchk.md)、[Molden](molden.md) 或 [WFN](wfn.md) 文件。直接读取打印的系数时，MolOP 保留 Psi4 的壳层归一化约定。基组完整时，写出 Molden 或 WFN 会转换笛卡尔分量的归一化因子。

匹配的 FCHK 若含有[连接表](g16fchk.md#connectivity)，MolOP 会在核对原子、坐标、电荷和多重度后将其保存在 `frame.gaussian_connectivity` 中。

`frame.electronic_states` 也能读取 [EOM-CCSD](https://psicode.org/psi4manual/master/cc.html) 的收敛根和打印的单、双激发组态。CCSD 基态总能量保留在 `energies` 中。若 `frame.task_requests[0].target_state` 有值，在 `frame.electronic_states` 中找到 `state.root` 与它相等的态，`state.energy` 就是驱动程序返回的能量。MolOP 会将 `CURRENT ENERGY` 与前一个态的总能量核对，无法确认时将目标态留空。`frame.excited_state_requests[0].options` 保留 [CCEOM 参数](https://psicode.org/psi4manual/master/autodir_options_c/module__cceom.html) `prop_root` 和 `prop_sym`。其中 `prop_root` 是同一对称性内的编号，可能与汇总表中的编号不同。

使用 [PCMSolver](https://psicode.org/psi4manual/master/pcmsolver.html) 时，可从 `frame.solvent` 获取软件打印的溶剂名和介电常数。

## 解析依据

<!-- parsing-basis:start -->

[数据模型](../data_model.md)列出了各字段的单位和数组维度。下表给出可在 Psi4 输出中核对的内容及对应的官方手册。

| 属性 | 输出依据 | 读取规则 |
| --- | --- | --- |
| 作业与结构 <!-- feature-area:Runs and geometry --> <!-- parsing-basis:Runs and geometry --> | [Psithon 与分子定义](https://psicode.org/psi4manual/master/psithoninput.html) | 从 `Geometry` 表读取元素、坐标、电荷和多重度。保留主基组和辅助基组，坐标统一转换为 Å。 |
| 方法能量 <!-- feature-area:Method energies --> <!-- parsing-basis:Method energies --> | [能量方法与驱动程序](https://psicode.org/psi4manual/master/methods.html) | 区分 SCF 参考能量、相关能修正和各方法总能量。只有能明确对应到作业的调用才用于区分 MP2 和缩放变体。 |
| 轨道与波函数 <!-- feature-area:Orbitals and wavefunctions --> <!-- parsing-basis:Orbitals and wavefunctions --> | [SCF 轨道和占据数](https://psicode.org/psi4manual/master/scf.html) | 按自旋通道读取轨道能级、对称性和占据数。`PRINT_MOS` 的列号、能量、对称性和占据数须与能级表一致。 |
| 自旋与电学性质 <!-- feature-area:Spin and electric properties --> <!-- parsing-basis:Spin and electric properties --> | [单电子性质](https://psicode.org/psi4manual/master/oeprop.html) | 读取自旋期望值、Mulliken 和 Löwdin 布居、Mayer 和 Wiberg 键级。多极矩取总量列，保留源坐标系。 |
| 优化与梯度 <!-- feature-area:Optimization and gradients --> <!-- parsing-basis:Optimization and gradients --> | [OptKing 收敛表](https://psicode.org/psi4manual/master/optking.html) | 按求值顺序保留结构和收敛判据。笛卡尔力取梯度的相反数，单位为 Hartree/Bohr。 |
| IRC 路径 <!-- feature-area:IRC paths --> <!-- parsing-basis:IRC paths --> | [几何优化驱动程序](https://psicode.org/psi4manual/master/opt.html) | 用旧版 `@IRC` 的已优化点，或新版 `Sphere Step` 重置且步号推进前的最后一次求值。末点需要明确的完成标记。 |
| Hessian 与频率 <!-- feature-area:Hessians and frequencies --> <!-- parsing-basis:Hessians and frequencies --> | [谐振分析](https://psicode.org/psi4manual/master/freq.html) | 完整的总 Hessian 按原子和笛卡尔分量排列。虚频为负，频率单位为 cm⁻¹。仅保留维度匹配的位移、约化质量、力常数和 IR 强度。 |
| 热化学 <!-- feature-area:Thermochemistry --> <!-- parsing-basis:Thermochemistry --> | [RRHO 热化学表](https://psicode.org/psi4manual/master/thermo.html) | 分别读取零点能、各热校正、热力学总量、熵和定容热容。`thermal_variants` 按打印顺序保存后续条件。 |
| 激发态 <!-- feature-area:Excited states --> <!-- parsing-basis:Excited states --> | [TDSCF 根和跃迁](https://psicode.org/psi4manual/master/tdscf.html) | 用最终收敛根读取能量和振子强度。保留根号、不可约表示、X/Y 振幅和可定位的零基轨道索引。 |
| 完成状态与来源 <!-- feature-area:Completion and provenance --> <!-- parsing-basis:Completion and provenance --> | [能量求值与返回值](https://psicode.org/psi4manual/master/energy.html) | 分别记录 SCF 收敛、几何优化和程序退出状态。缺少标记时相应状态为 `None`。 |

<!-- parsing-basis:end -->
