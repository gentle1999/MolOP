# PySCF 输出

<!-- format-support:pyscfout -->

用 `AutoFileParser("job.out")` 读取 PySCF 分子计算日志。MolOP 根据内容识别 `.out`、`.log`、`.pyscfout` 和 `.stdout` 文件，格式名为 `pyscfout`。标准输出文本也可以直接交给 `AutoMemoryParser`。读取已有结果无需安装 PySCF。

生成新日志时，建议在[创建分子时设置 `verbose=4`](https://pyscf.org/user/using.html)，让 PySCF 打印结构和求解器设置。调用 `mf.analyze()` 可输出轨道能量、占据数、布居和偶极矩。如果日志只有 `converged SCF energy = ...` 一行，MolOP 会保留能量和 SCF 收敛状态。这时可能缺少具体方法和基组，使用坐标前请先检查 `frame.atoms`。

## 读取单点能和分子轨道

将 [water.out](../../../assets/examples/pyscf/water.out) 和 [water.molden](../../../assets/examples/pyscf/water.molden) 保存在同一目录。这个例子用 RHF/STO-3G 计算水分子的单点能。能量取自日志，轨道系数矩阵取自附加文件。

```python
from molop import AutoFileParser

job = AutoFileParser("water.out", sidecars=True, capture_source_evidence=True)
frame = job.calculation.results
print(round(frame.energies.total_energy.m_as("hartree"), 8))
print(frame.wavefunction.coefficients.shape)
print([s.kind for s in job.calculation.sources_for("wavefunction.coefficients")])
```

??? example "示例输出"

    ```text
    -74.96331907
    (7, 7)
    ['molden']
    ```

如果目录中还有 [water.wfn](../../../assets/examples/pyscf/water.wfn)，`sidecars=True` 优先选择 Molden。要查看同一组 7 条轨道在 21 个原始高斯函数上的展开，可指定 `sidecars="water.wfn"`。两种文件都可以和同名的 Cube 网格一起读取。MolOP 会核对原子顺序、坐标和两份文件共有的电子结构数据，再将附加文件并入最后一个结果。命令行用 `molop parse water.out --sidecars`。

只有日志时，从 `frame.molecular_orbitals` 查看能级。`verbose=5` 时，PySCF 还可能打印轨道系数。若 `frame.wavefunction.ao_labels` 带有 `meta-Lowdin` 前缀，系数对应正交化后的原子轨道。要查看原始原子轨道上的系数，可在计算时调用 `mf.analyze(with_meta_lowdin=False)`。写出 Molden 或 WFN 需要同一表示下可核对的基组和轨道系数。

## 读取优化后的振动频率

把 [water_opt_freq.out](../../../assets/examples/pyscf/water_opt_freq.out) 保存到当前目录。脚本先算一次单点能，再用 geomeTRIC 优化结构，求值 5 次，最后对优化后的结构做谐振分析。

```python
from molop import AutoFileParser

calc = AutoFileParser("water_opt_freq.out", capture_source_evidence=True).calculation
print([stage.frame_count for stage in calc.stages])
frame = calc.results
print(frame.vibrations.frequencies.m_as("1/cm"))
print(round(frame.thermal_informations.G_T.m_as("hartree/particle"), 5))
```

??? example "示例输出"

    ```text
    [1, 5, 1]
    [2170.0022 4139.2196 4390.1661]
    -74.95926
    ```

主热力学记录对应 298.15 K，350 K 的结果在 `frame.thermal_variants[0]`。只读取最后一帧时传入 `only_last_frame=True`，只提取坐标时传入 `only_extract_structure=True`。

## 检查收敛状态

`frame.status.scf_converged` 记录 SCF 是否收敛。如果随后做了耦合簇计算，用 `frame.model_chemistry.options.get("post_scf_converged")` 查看收敛情况。优化结果见相应帧的 `frame.geometry_optimization_status`。求解器返回后，Python 脚本仍可继续运行。日志没有结束标记时，`normal_terminated` 保持 `None`。若输出了未捕获异常的回溯信息，MolOP 会标记运行失败。

## 对照原始输出

<!-- parsing-basis:start -->

单位和数组维度见[数据模型](../data_model.md)。下表列出各项结果对应的 PySCF 官方文档和输出函数。

| 性质 | PySCF 参考资料 | 如何解释结果 |
| --- | --- | --- |
| 分子与计算阶段 <!-- feature-area:Runs and geometry --> <!-- parsing-basis:Runs and geometry --> | [Mole](https://pyscf.org/user/gto.html)、[输入表](https://pyscf.org/_modules/pyscf/gto/mole.html) | 从 `[INPUT]` 读取元素与 Å 坐标，用 Bohr 列交叉核对。多重度取 `abs(spin) + 1`。`New geometry` 更新后续计算使用的坐标。解析时跳过回显的 Python 代码。 |
| 能量 <!-- feature-area:Methods and energies --> <!-- parsing-basis:Methods and energies --> | [SCF](https://pyscf.org/user/scf.html)、[DFT](https://pyscf.org/user/dft.html)、[MP2](https://pyscf.org/user/mp.html)、[耦合簇](https://pyscf.org/user/cc.html)、[组态相互作用](https://pyscf.org/user/ci.html)、[多组态自洽场](https://pyscf.org/user/mcscf.html)、[溶剂模型](https://pyscf.org/user/solvent.html) | `reference_energy` 保留 SCF 参考能，`electronic_energy` 取对应方法的总能。CCSD(T) 总能等于 CCSD 总能加打印的三激发校正。缩放后的 MP2 结果单独记录。 |
| 轨道能级 <!-- feature-area:Orbital levels --> <!-- parsing-basis:Orbital levels --> | [ROHF](https://pyscf.org/_modules/pyscf/scf/rohf.html)、[UHF](https://pyscf.org/_modules/pyscf/scf/uhf.html) | `MO energy` 的单位是 Hartree。ROHF 取共享轨道能量。UHF 的两种自旋可并排打印或分别列出。SCF 迭代中的 HOMO 和 LUMO 估计值不能补全轨道表。 |
| 布居与偶极矩 <!-- feature-area:Populations and dipoles --> <!-- parsing-basis:Populations and dipoles --> | [SCF 分析](https://pyscf.org/_modules/pyscf/scf/hf.html)、[自旋分析](https://pyscf.org/_modules/pyscf/scf/uhf.html) | `charge_spin_populations` 中的 `meta_lowdin_charges` 和 `mulliken_charges` 对应不同的原子轨道基底。自旋密度另存。`polarizability.dipole` 的单位是 Debye。 |
| 系数与网格 <!-- feature-area:Wavefunctions and companion files --> <!-- parsing-basis:Wavefunctions and companion files --> | [原子轨道表](https://pyscf.org/_modules/pyscf/tools/dump_mat.html)、[Molden](https://pyscf.org/_modules/pyscf/tools/molden.html)、[WFN](https://pyscf.org/_modules/pyscf/tools/wfn_format.html)、[Cube](https://pyscf.org/_modules/pyscf/tools/cubegen.html) | `wavefunction.coefficients` 每行对应一条轨道。合并附加文件时同时采用其中的基函数和系数。实空间网格保存在 `frame.grid`。 |
| 优化与力 <!-- feature-area:Optimization and gradients --> <!-- parsing-basis:Optimization and gradients --> | [优化器](https://pyscf.org/user/geomopt.html)、[梯度](https://pyscf.org/_modules/pyscf/grad/rhf.html) | 完整笛卡尔梯度取负后得到力，单位为 Hartree/Bohr。geomeTRIC 位移以 Å 打印。PyBerny 的内部坐标可能同时包含距离和角度，`source_converged` 保留各项判定。 |
| 谐振分析 <!-- feature-area:Harmonic modes --> <!-- parsing-basis:Harmonic modes --> | [振动模式](https://pyscf.org/_modules/pyscf/hessian/thermo.html) | `dump_normal_mode` 从 0 开始编号，虚频用负数表示。力常数从 N/m 换算时乘以 0.01，数值单位为 mdyne/Å。这些表格不包含笛卡尔 Hessian。 |
| 热力学记录 <!-- feature-area:Thermochemistry --> <!-- parsing-basis:Thermochemistry --> | [热力学](https://pyscf.org/_modules/pyscf/hessian/thermo.html) | 每个 `dump_thermo` 表格各有温度和压力。总能量取 Eh 行，熵和热容取 J/mol/K 表的总计列。 |
| 跃迁 <!-- feature-area:Excited states --> <!-- parsing-basis:Excited states --> | [TD-SCF](https://pyscf.org/user/tddft.html)、[态编号](https://pyscf.org/_modules/pyscf/tdscf/rhf.html)、[EOM-CCSD](https://pyscf.org/_modules/pyscf/cc/eom_rccsd.html) | `electronic_states` 保留原始态编号、激发能（eV）和已打印的振子强度、组态及电跃迁偶极矩。TD-SCF 收敛警告的序号从 0 开始。EOM 只读取中性激发。 |
| 状态与来源 <!-- feature-area:Completion and provenance --> <!-- parsing-basis:Completion and provenance --> | [SCF 求解器](https://pyscf.org/_modules/pyscf/scf/hf.html)、[CCSD 求解器](https://pyscf.org/_modules/pyscf/cc/ccsd.html) | 看到 `SCF not converged.` 即可判定 SCF 未收敛，即便后面仍有能量值。用 `capture_source_evidence=True` 追溯计算阶段、能量标签和附加文件。 |

<!-- parsing-basis:end -->
