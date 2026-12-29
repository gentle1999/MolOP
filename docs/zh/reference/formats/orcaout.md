# ORCA 输出

<!-- format-support:orcaout -->

| 项目 | 值 |
| ---- | -- |
| 格式 ID | `orcaout` |
| 扩展名 | `.out`, `.log`, `.orcaout` |
| 读取 | 是 |
| 写入 | 否 |
| 注册角色 | 读取 |
| 数据层级 | 坐标和计算结果 |

## 快速读取

下载[共享 ORCA 样例](../../../assets/examples/water_mp2.out)后运行：

```python
from molop import AutoParser

job = AutoParser("water_mp2.out", parser_detection="orcaout", n_jobs=1)[0]
frame = job[-1]
print(frame.qm_software, frame.method, job.status.normal_terminated)
print(frame.energies.total_energy.m_as("hartree"))
```

??? example "输出"

    ```text
    ORCA MP2 True
    -74.999374598107
    ```

样例中回显的输入请求了 4 个进程，每个进程 700 MB 内存。文件和帧上的
`resource_request.num_cpu` 与 `request_num_cpu` 都记录 `%pal nprocs` 或 `! PAL4`
指定的进程数。对于 `%MaxCore 700`，`resource_request.memory_per_process.m_as("MB")`
返回 700。`resource_request.memory` 与 `request_memory` 都记录总量 2800 MB（约 2.608 GiB）。
回显的输入未指定并行时，按 1 个进程计算。缺少输入回显或 `%MaxCore` 时，总量保留为 `None`。

设为 `only_extract_structure=True` 时，解析器保留坐标和原子质量，跳过能量、梯度和振动等结果。
完整解析时，`frame.solvent` 优先使用本帧输出的 CPCM 介电常数，缺少的溶剂信息由输入回显补充。
中断的输出只要保留了 `* O   R   C   A *` 标题和 `Program Version` 记录，仍可识别文件格式。
文件是否正常结束请查 `job.status.normal_terminated`，逐帧的 SCF 收敛情况请查
`frame.status.scf_converged`。即使缺少终止标记，SCF 收敛也可能让 `frame.is_normal` 为 `True`。

频率小于零或带 `***imaginary mode***` 标记的模式都计为虚频。
如果有标记，`frame.vibrations.reported_imaginary` 会按模式记录标记是否出现。
即使打印值舍入为 `0.00` 或 `-0.00`，带标记的模式仍计入虚频数，频率值保持原样。
解析器从编号 0 开始统计连续的未标记零频，通常移除五个或六个外部模式。
完整的 3N 行表若恰好以三个未标记零频开头，则按只投影平移的情况处理，保留第 3 模及其之后的频率。
数值再小的非零频率也会保留。
带 `1-Au` 等对称性标签的振动位移和光谱数据也按原始编号与频率对应。
频率行损坏、编号不连续或重复时，整张频率表无效。位移表或强度表损坏时，仍保留有效频率。
光谱数组要求每个模式都有对应行。例如过渡态的 IR 表只列实频时，`IR_intensities` 为空，
仍可从 `frequencies` 和 `vibration_modes` 读取虚频及其位移。
笛卡尔坐标表中存在无法读取的原子行时，解析会报错。

帧中最后一条 `FINAL SINGLE POINT ENERGY` 的值损坏或溢出时，该项留空。
解析器不会截取数字前缀或沿用上一轮的数值。

电子吸收光谱中，不同根即使能量相同，也分别保留振子强度和跃迁偶极矩。
解析器优先匹配能量、多重度、对称性和根编号相符的 `STATE` 行，每行最多使用一次。

| 特性 | 支持程度 | 支持范围 | 明确边界 |
| ---- | -------- | -------- | -------- |
| <!-- feature-area:Molecular orbitals -->分子轨道 | 部分支持 | 结构化提取轨道能量、分数占据数、alpha/beta 自旋通道及打印的对称性标签。 | 按源轨道编号对齐两个自旋通道；未打印的能量在带单位数组中补 `np.nan`，JSON 导出为 `null`；占据数及对称性标签补 `None`。已打印的轨道系数见 `wavefunction`。 |
| <!-- feature-area:Wavefunction and AO matrices -->波函数与 AO 矩阵 | 部分支持 | 读取 `NewGTO`、分子轨道系数、AO 标签、重叠矩阵和密度矩阵。 | 省略基组时保留已打印的 AO 标签。未解析二进制 `.gbw`。 |
| <!-- feature-area:Thermochemistry -->热化学 | 部分支持 | 提取最后一个温度区块的 ZPVE、热修正、内能、焓、Gibbs 自由能、熵、分子质量及转动常数；温度和压力写入帧字段。 | 将熵的能量项除以温度得到熵；尚不提供热容及其他配分函数诊断。 |
| <!-- feature-area:Software metadata, frames, and status -->程序信息、帧与状态 | 部分支持 | 读取软件名、版本、任务与几何帧、正常终止状态及耗时。 | 只支持已识别的程序标题、坐标和终止标记；截断文件可能缺少状态或属性。 |
| <!-- feature-area:Energies -->能量 | 部分支持 | 分别保留 Hartree 单位的最终总能量、参考能量及已支持的相关能量。 | 方法专用的修正项与能量分解表可能未映射；相关修正不当作总能量。 |
| <!-- feature-area:Forces and geometry optimization -->力与几何优化 | 部分支持 | 由完整笛卡尔梯度生成力数组，读取几何优化判据、阈值及完成状态。 | 不提供全部优化诊断；缺失或截断梯度不生成完整力数组。 |
| <!-- feature-area:Vibrations and vibrational spectra -->振动与振动光谱 | 部分支持 | 结构化提取频率、源模式编号、Cartesian 正常模式、旧版及新版 IR 强度、拉曼活性及退偏振比。 | 各模式数组需要完整行，并按已保留频率的模式编号对齐；拉曼活性不包含实验激光及温度因子。 |
| <!-- feature-area:Charge and spin populations -->电荷、自旋布居与键级 | 部分支持 | 解析 Mulliken、Loewdin、Hirshfeld 原子电荷及自旋表、已打印的 Mayer 键级及总自旋平方期望值。 | Mayer 矩阵将未打印项保留为 NaN（JSON null），并保存打印阈值；尚不提供 reduced orbital population、Mayer 价态诊断及其他未支持的布居方案。 |
| <!-- feature-area:Solvation -->溶剂化 | 部分支持 | 读取已识别的 CPCM/SMD 溶剂模型、名称及打印参数。 | 不提供完整溶剂能量分解；溶剂名称和输入请求不代表已读取自由能校正。 |
| <!-- feature-area:Excited states and multireference results -->激发态与多参考结果 | 部分支持 | 读取已支持的 TDDFT、ADC2、EOM-CCSD、STEOM-CCSD、STEOM-DLPNO-CCSD 和 ROCIS 态能量及电偶极跃迁性质。 | SOC、磁偶极与速度形式不并入同一电偶极结果；多参考输入请求不代表输出结果已被读取。 |
| <!-- feature-area:Response properties -->电响应、NMR 与总自旋 | 部分支持 | 结构化提取 polarizability、NMR 屏蔽张量及各向同性自旋耦合 J 矩阵，包括屏蔽主值、各向异性及 FC/SD/PSO/DSO 的 J 值。 | 尚不提供完整 Cartesian 耦合张量或 SD/FC 交叉项；耦合矩阵保留源原子编号，未打印项使用 NaN（JSON null）。 |

拉曼数据位于 `frame.vibrations.raman_activities`（`angstrom^4/amu`）和
`raman_depolarization_ratios`（无量纲）。`to_raman_spectrum()` 返回以拉曼活性为谱带强度的频谱对象。
单位及拉曼活性含义遵循 [ORCA 手册](https://www.faccts.de/docs/orca/6.0/manual/contents/typical/properties.html#raman-spectra)。

## ORCA 6 和附加文件

ORCA 6 的 `ORBITAL ENERGIES` 有时只列出部分虚轨道。如果 `MOLECULAR ORBITALS`
含有更多连续编号的轨道，且重叠部分的能量和占据数一致，读取器会补齐轨道表，并保留原能级表的精度。
`CARTESIAN GRADIENT (ANALYTIC)` 中从 0 开始的梯度行也会转换为力。

`AutoFileParser("job.out", sidecars=True)` 会查找同名的 [Hessian](orcahess.md)、
[梯度](engrad.md)和 [Cube 网格](cube.md)。波函数按[分子 JSON](orcajson.md)、
[Molden](molden.md)、[WFN](wfn.md) 的顺序查找，选用第一个匹配的文件。
也可指定 `sidecars="job.molden.input"`。各文件的匹配规则见[一起读取日志和附加文件](../../guides/parsing.md)。

## 属性来源与读取约定

<!-- parsing-basis:start -->

下表说明文件中的信息如何对应 MolOP 数据。公共单位、编号和缺失值说明见
[数据容器与跨 QM 语义](../data_model.md)。

表中参考资料采用 ORCA 6.0/6.1 手册与教程。它们说明输入语法、物理量及打印单位；
实际读取范围以本页为准，旧版输出的表头和列序可能不同。

| 属性与参考资料 | 文件标记或数据来源 | 读取或写出约定 |
| ---- | ------------------ | -------------- |
| <!-- parsing-basis:Molecular orbitals --><!-- source:ORCA-OUTPUT --><!-- source:ORCA-METHOD -->分子轨道（[输出控制][output]、[波函数类型][hftype]） | `ORBITAL ENERGIES`; `SPIN UP/DOWN ORBITALS`; `occupation/E(Eh)/E(eV)/Irrep`; `omitted-orbital notices` | 保留打印占据、能量单位、参考/自旋身份及标签；共享受限轨道需有依据，开壳层分数总占据不等于均分自旋；缺失能量用 NaN、占据用 None。 |
| <!-- parsing-basis:Wavefunction and AO matrices -->波函数与 AO 矩阵 | `BASIS SET IN INPUT FORMAT`、`MOLECULAR ORBITALS`、`OVERLAP MATRIX`、`DENSITY` | 按几何顺序展开元素基组，按源列序保留 `pz, px, py`。分开读取各自旋通道的系数和密度。 |
| <!-- parsing-basis:Thermochemistry --><!-- source:ORCA-THERMO -->热化学（[热化学][thermo]、[热力学教程][thermo-tutorial]） | 最后一个 `THERMOCHEMISTRY AT` 区块；电子能、零点能、热能、焓、Gibbs 能及熵能项 | 总量与校正分别保存，原文 Eh/particle 转为 kcal/mol；U₀/校正相对 E(el) 推导，熵由打印的熵能项除以 T；保留温压、质量及转动信息，不将增量校正混作总校正。 |
| <!-- parsing-basis:Software metadata, frames, and status --><!-- source:ORCA-INPUT --><!-- source:ORCA-COORD --><!-- source:ORCA-RESOURCE --><!-- source:ORCA-UNITS -->程序信息、帧与状态（[输入结构][input]、[坐标][coordinates]、[并行与内存][parallel]、[单位][units]） | `Program Version`; `echoed INPUT FILE`; `coordinate/SCF/optimization boundaries`; `ORCA TERMINATED NORMALLY`; `TOTAL RUN TIME` | 分别读取程序版本、任务/资源与状态；优先打印 Å 坐标，AU 坐标按 Bohr 转换但 MASS 列仍为 amu；每个任务保留各自的帧，正常终止不自动证明全部收敛字段。 `wall_time` 及其别名 `running_time` 将打印的日/时/分/秒/毫秒转为秒；文件按选中任务段累计墙钟时间。缺少 `cpu_time` 时按墙钟时间 × 进程数回退估算，记录 `cpu_time_source="estimated"` 与 `cpu_time_num_processes`。优先运行时 MPI 进程数，其次 `%pal nprocs` / `PALn`；完整串行输入默认 1。墙钟或进程数未知时，CPU 时间仍为未知。这是参考 [cclib ORCA 实现][cpu-estimate] 的估算，不是实测 CPU 计时。 |
| <!-- parsing-basis:Energies --><!-- source:ORCA-ENERGY -->能量（[能量与梯度][energy]、[MP2][mp2]） | `FINAL SINGLE POINT ENERGY`; `E(SCF)/MPn/CC reference/correlation/total labels` | 分别映射 Eh 的最终、参考、相关总能量，保留来源观测并区分相关校正和总量；由方法身份限制字段映射。 |
| <!-- parsing-basis:Forces and geometry optimization --><!-- source:ORCA-OPT -->力与几何优化（[几何优化][optimization]、[数值梯度][gradient]） | `CARTESIAN GRADIENT`; `geometry-convergence values/limits`; `optimization-converged markers` | 力为梯度负值（Eh/Bohr），保留原子顺序；判据、阈值与完成状态分别记录；截断/缺失梯度不补零。 |
| <!-- parsing-basis:Vibrations and vibrational spectra --><!-- source:ORCA-VIB -->振动与振动光谱（[IR 与 Raman][vibrations]） | `VIBRATIONAL FREQUENCIES`; `NORMAL MODES`; `IR SPECTRUM Int/T**2`; `RAMAN SPECTRUM activity/depolarization` | 按打印模式号对齐 cm⁻¹ 频率、位移和 km/mol IR；新版读取 `Int`（km/mol），不将其 `T**2` 原子单位列当作 IR 强度；旧版按旧表头读取强度。活性为 Å⁴/amu，当前未分类偏振约定保留无后缀比值字段；保留归一化/轴信息，不完整可选表不补造。 |
| <!-- parsing-basis:Charge and spin populations --><!-- source:ORCA-POP -->电荷、自旋布居与键级（[布居与 Mayer 分析][population]） | `MULLIKEN/LOEWDIN/HIRSHFELD atomic charge/spin tables`; `Mayer bond orders larger than threshold` | 电荷/自旋布居保留方案与通道，Mayer 记录保留打印阈值；原子对按来源原子号排列，未打印对为 NaN 而非零。 |
| <!-- parsing-basis:Solvation --><!-- source:ORCA-SOLVENT -->溶剂化（[溶剂化][solvation]） | `CPCM/SMD/solvation section labels and echoed input solvent options` | `solvent` 来自已识别的模型/名称及打印元数据；输入溶剂请求与输出能量校正区分，溶剂名不等于自由能。 |
| <!-- parsing-basis:Excited states and multireference results --><!-- source:ORCA-EXCITED -->激发态与多参考结果（[激发态][excited]） | `Covered TD/ADC/EOM/STEOM/ROCIS root tables`; `electric-dipole absorption spectrum` | 以 eV 映射已覆盖根/态能量，电偶极跃迁矢量由原子单位转 Debye，并明确态身份；SOC、磁偶极、速度表及未支持 MRCI/CASSCF 结果不混入同一个电偶极态集合，多参考输入请求不证明结果已解析。 |
| <!-- parsing-basis:Response properties --><!-- source:ORCA-ELECTRIC --><!-- source:ORCA-NMR --><!-- source:ORCA-SPIN -->电响应、NMR 与总自旋（[电学性质][electric]、[NMR][nmr]、[SCF][scf]、[UHF 自旋诊断][spin]） | `DIPOLE MOMENT/raw polarizability`; `Total shielding tensor (ppm)`; `J[...] / isotropic coupling summary`; `<S**2>` | 偶极矢量由 ea₀ 转为 Debye并保留极化率张量；NMR 屏蔽为 ppm，J 为 Hz，保留原子索引及独立贡献；<S²> 为观测，S 由 sqrt(<S²>+1/4)-1/2 推导，不单凭多重度生成。 |

<!-- parsing-basis:end -->

[input]: https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/input.html
[coordinates]: https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/coordinates.html
[parallel]: https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/parallel.html
[output]: https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/output.html
[hftype]: https://www.faccts.de/docs/orca/6.1/manual/contents/modelchemistries/hftype.html
[energy]: https://www.faccts.de/docs/orca/6.0/manual/contents/typical/energygradients.html
[mp2]: https://www.faccts.de/docs/orca/6.1/manual/contents/modelchemistries/MP2.html
[population]: https://www.faccts.de/docs/orca/6.1/manual/contents/spectroscopyproperties/population.html
[scf]: https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/scf.html
[spin]: https://www.faccts.de/docs/orca/6.1/tutorials/prop/single_point.html
[vibrations]: https://www.faccts.de/docs/orca/6.1/manual/contents/spectroscopyproperties/vibrations.html
[thermo]: https://www.faccts.de/docs/orca/6.1/manual/contents/structurereactivity/thermochemistry.html
[thermo-tutorial]: https://www.faccts.de/docs/orca/6.1/tutorials/prop/thermo.html
[nmr]: https://www.faccts.de/docs/orca/6.1/manual/contents/spectroscopyproperties/nmr.html
[electric]: https://www.faccts.de/docs/orca/6.1/manual/contents/spectroscopyproperties/electric.html
[optimization]: https://www.faccts.de/docs/orca/6.1/manual/contents/structurereactivity/optimizations.html
[gradient]: https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/numericalgradients.html
[solvation]: https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/solvationmodels.html
[excited]: https://www.faccts.de/docs/orca/6.1/manual/contents/spectroscopyproperties/excitedstates.html
[units]: https://www.faccts.de/docs/orca/6.1/manual/contents/orcaarchitecture/conversionfactors.html

[cpu-estimate]: https://github.com/cclib/cclib/blob/master/cclib/parser/orcaparser.py
