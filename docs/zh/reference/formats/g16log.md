# Gaussian 输出

<!-- format-support:g16log -->

| 项目 | 值 |
| ---- | -- |
| 格式 ID | `g16log` |
| 扩展名 | `.log`, `.out`, `.g16`, `.gal`, `.irc`, `.gau`, `.g98`, `.fakeg` |
| 读取 | 是 |
| 写入 | 否 |
| 注册角色 | 读取 |
| 数据层级 | 坐标和计算结果 |

## 快速读取

下载 [Gaussian 水分子示例](../../../assets/examples/water_opt_freq.log)，在同一目录运行以下代码。

```python
from molop import AutoParser

job = AutoParser("water_opt_freq.log", parser_detection="g16log", n_jobs=1)[0]
frame = job[-1]
print(job.status.normal_terminated, frame.status.scf_converged)
if frame.energies and frame.energies.total_energy is not None:
    print(frame.energies.total_energy.m_as("hartree"))
```

??? example "输出"

    ```text
    True True
    -76.4155847281
    ```

第一行依次是文件的正常终止状态和最后一帧的 SCF 收敛状态。Gaussian 按任务段记录终止信息。
即使 `frame.status.normal_terminated` 为 `None`，SCF 收敛也可能使 `frame.is_normal` 为 `True`。
要判断整个文件的终止状态，请看 `job.status.normal_terminated`。

其他结果入口见[按科学性质查找字段](../model_fields.md)。

MolOP 读取 Gaussian 输出文件，并提取后处理常用的结构、能量、热力学、振动、
轨道、布居、梯度、NMR、响应性质、archive 和终止状态信息。覆盖范围按计算化学用户熟悉的
Gaussian 输出内容组织；“部分支持”表示只提取已识别打印形式中的属性，但不等价于完整
Gaussian 输出语法。

日志缺少开头的版本信息时，前 20,000 个字符内需要同时有 Gaussian 坐标表头和
`SCF Done` 能量记录。若任务开头缺失，MolOP 可从同一计算段的归档记录中恢复
关键词、电荷和多重度。`only_extract_structure=True` 也会使用这些信息。
同一计算段可以交替出现成对的坐标表和单独的标准坐标表。两种方向都已打印时，
MolOP 按本帧的坐标确定变换矩阵。两张表完全相同时，矩阵为单位矩阵。
若某帧只有标准方向的坐标表，两种读取模式都优先用该帧归档中原子顺序一致的坐标
填充 `coords`，并将标准方向的坐标保存在 `standard_coords` 中。
完整坐标表中存在无法解析的原子行，或两张坐标表的原子序列不一致时，解析会报错。

归档结束符 `@` 后可以没有换行。读取能量时，MolOP 区分 `HF` 和投影能量 `PUHF`，
并保留数值微分位移前原结构的能量。能量和自旋字段支持 `D`、`d`、`E` 和 `e` 指数。
指数残缺或溢出时，该值不可用。

坐标表中的中心编号必须从 1 开始连续排列。MolOP 按原子顺序核对力表，按行列编号核对 Hessian。
约化质量、力常数和光谱强度等属性的列数必须与每组频率逐组对应。
若某一行频率无法读取，整张频率表无效，`no-img` 筛选不会仅凭该帧判定文件没有虚频。
若模式数与原子数不匹配，MolOP 略过频率表，保留可独立读取的坐标、能量和热化学数据。
频率表可以在文件末尾直接结束。用 Gaussian 日志解析器读取 xTB 生成的仿 Gaussian 98
频率文本时，振动数据的 `source_program` 为 `xTB`。力常数、拉曼活性和退偏振比的全零占位列
会留空。需要拉曼活性时，请解析 xTB 的主输出。

Gaussian 的主惯性矩和轨道能量使用定宽列，相邻两列之间可能没有空格。
MolOP 按列保留溢出位置。主惯性矩、转动温度和转动常数的星号在内存中记为正无穷，
导出为 JSON 时记为 `null`。轨道能量中的十个连续星号表示该列能量缺失，
后续轨道的编号保持不变。

开壳层 NBO 计算中，`npa_charges` 保存各原子的总电荷。α 和 β 自旋表分别保存在
`npa_charges_for_alpha_spin` 和 `npa_charges_for_beta_spin`。
每张表的原子编号和元素都要与结构一致。若缺少总电荷表，即使两张自旋表齐全，
`npa_charges` 也保持缺失。

输入方向的电响应表直接读取 Debye 列。归档段的偶极矩和无迹四极矩使用原子单位，
MolOP 将它们换算成 Debye 和 Debye·Å，分别保存在 `polarizability.dipole` 和
`polarizability.traceless_quadrupole`。完整四极矩 `quadrupole` 来自正文中单独打印的完整张量。
正文中各阶多极矩按表头、单位和分量标签分别读取。分量缺失、重复或溢出时，MolOP 跳过该表，继续读取其余完整的表。

| 能力 | 支持程度 | 可提取信息 | 边界 |
| ---- | -------- | ---------- | ---- |
| <!-- feature-area:Gaussian job metadata -->Gaussian 任务信息 | 部分支持 | 软件版本、route 文本、title、电荷、自旋多重度，以及存在时累计的运行时间。 | 字段会被归一化；不保留原始 log 的行顺序或字节级排版。 |
| <!-- feature-area:Title card -->标题 | 部分支持 | Gaussian title card 会作为归一化的任务标题暴露。 | 只声明标题文本；不保留周边原始 Gaussian 格式。 |
| <!-- feature-area:Route keywords and calculation setup -->Route 关键字与计算设置 | 部分支持 | 原始 route 文本，以及可识别的模型化学、任务类型、色散、溶剂化、布居请求和 HF 设置。 | 未识别的方法专有关键字可能仍保留为 raw 文本。 |
| <!-- feature-area:Input and standard orientations -->输入方向与标准方向 | 部分支持 | Gaussian 打印的 input orientation 与 standard orientation 中的原子和坐标。 | Distance matrix 和 stoichiometry 打印块不作为独立结构化字段声明。 |
| <!-- feature-area:Rotational constants -->转动常数 | 部分支持 | Gaussian 输出中的转动常数，以帧级频率量暴露。 | 不单独保留 principal-axis 诊断文本。 |
| <!-- feature-area:SCF and electronic energies -->电子能量与总自旋 | 部分支持 | SCF、Gaussian External、reference/electronic 和方法相关能量；主 log 中的能量优先于 archive-tail 重复值。 | External 能量要求 Gaussian 的 `External calculation of energy ...` / `Energy= ... NIter= ...` 返回结果或 `RExternal` archive 记录；不保证所有 post-HF 或 correction energy 表都结构化。 |
| <!-- feature-area:Molecular orbitals and population analysis -->分子轨道、布居与键级 | 部分支持 | 轨道能级/占据数，Mulliken charge/spin、APT、Lowdin、Hirshfeld/CM5、NPA、ESP charge series，electronic spatial extent、多极矩，以及存在时的早期 polarizability。 | 未覆盖详细 NBO 轨道分析。Wiberg、重叠加权 NAO、MO 键级独立保存总量及 alpha/beta 通道。 |
| <!-- feature-area:Wavefunction and AO matrices -->波函数与 AO 矩阵 | 部分支持 | `frame.wavefunction` 保存已打印的分子轨道或自然轨道系数、基组、重叠矩阵和密度矩阵。 | `Pop=Regular` 可能只列出部分轨道。`source_indices` 记录原始编号。 |
| <!-- feature-area:Vibrational frequencies and IR intensities -->振动、IR 与拉曼 | 部分支持 | 频率、约化质量、力常数、IR 强度、逐模式位移向量和虚频标记。 | 支持拉曼活性及独立 P/U 退偏振比；VCD/ROA 暂不映射。 |
| <!-- feature-area:Thermochemistry -->热化学 | 部分支持 | 温度、压力、分子质量、惯性矩、转动对称数、转动/振动温度、转动常数、ZPVE、热能、焓、Gibbs 自由能、熵和热容。 | 覆盖主要面向 frequency 类型 Gaussian 输出和已有样例。 |
| <!-- feature-area:Dipole and polarizability -->偶极矩与极化率 | 部分支持 | Gaussian 已覆盖响应性质区段中的 dipole 和 polarizability 值。 | 只声明部分支持的 response 字段；不保证所有响应性质打印变体都结构化。 |
| <!-- feature-area:NMR shielding and spin-spin coupling -->NMR 屏蔽与自旋耦合 | 部分支持 | 解析 Gaussian GIAO 的逐原子 shielding tensor、源 isotropic/anisotropy、principal values，以及 Hz 单位的 total K/J 和 FC、SD、PSO、DSO 贡献矩阵。 | 当前覆盖标准 SCF GIAO 打印族；参考化学位移、EPR 和其他 gauge 尚未结构化。 |
| <!-- feature-area:Cartesian gradients and forces -->笛卡尔力 | 部分支持 | Gaussian forces 区段中的 Cartesian force 数组。 | 只声明归一化 force 数组；辅助 force diagnostics 不单独记录。 |
| <!-- feature-area:Cartesian Hessian -->笛卡尔 Hessian | 部分支持 | Gaussian second-derivative 区段中的 Cartesian Hessian 数据。 | 契约是归一化 Hessian 字段，不是每个 second-derivative 诊断项。 |
| <!-- feature-area:Geometry optimization convergence -->几何优化收敛 | 部分支持 | Berny 优化摘要，包括收敛阈值、force/displacement、energy change 和 optimized-state 标记。 | 其他优化诊断可能仍是非结构化。 |
| <!-- feature-area:Gaussian archive section -->Gaussian 归档区 | 部分支持 | Archive-tail 中的 metadata、坐标、能量、热力学、polarizability 和 Hessian fallback/补充字段。 | 已从主 log 解析出的字段优先；只有明确的 `RExternal` 加 archive 能量会提供电子计算成功证据，不会推断 temperature 或 pressure。 |
| <!-- feature-area:Termination status -->终止与 SCF 状态 | 部分支持 | Gaussian 终止证据属于 segment，并参与文件级聚合，不复制到 frame。 | Frame status 只保留 frame-local SCF 证据；结构化解析诊断之外的失败分类不做推断。 |
| <!-- feature-area:CPU and elapsed time -->计算耗时 | 部分支持 | Job CPU / elapsed-time 风格记录会累计到运行时间字段。 | Per-link timing rows 不作为独立 timing record 暴露。 |
| <!-- feature-area:Link1 multi-step jobs -->Link1 多步骤任务 | 部分支持 | Link1 section 元数据会传播到后续帧，使多步 Gaussian 任务保留逐帧上下文。 | 低层 link 边界行不作为用户级记录暴露。 |
| <!-- feature-area:Registry conversion -->格式转换 | 已支持 | 帧中有元素和坐标即可写出 XYZ。 | 写出分子图时，请核对[所需字段](cml.md#graph-inputs)。 |

## 从附加文件补充结果

`AutoFileParser("job.log", sidecars=True)` 按 [FCHK](g16fchk.md)、[Molden](molden.md)、
[WFN](wfn.md) 的顺序查找同名波函数文件，选用第一个匹配项。还可同时读取一份同名的
[Cube 网格](cube.md)。也可以指定 `sidecars="job.wfn"` 或 `sidecars="job.molden"`。
附加文件的坐标须与最后一帧的输入方向或标准方向匹配。
用 `frame.wavefunction.orientation` 确认基函数所在的坐标系。
日志里的自然轨道和已有的虚轨道能级会保留。详见[附加文件的选择规则](../../guides/parsing.md)。

匹配的 FCHK 还可为末帧补充[连接表](g16fchk.md#connectivity)。
MolOP 核对元素、坐标、电荷和多重度后，将连接表写入 `frame.gaussian_connectivity`。
已有分子图保持不变。仅提取结构时会跳过附加文件。日志中的 Wiberg 等计算键级
保存在 `bond_orders`，不直接用于指定成键。

## Gaussian 输出能力覆盖矩阵

`g16log` 是结构化 reader，不提供 Gaussian log writer。下表中的“fakeG”表示对应字段能否
参与 [Gaussian-like renderer](fakeg.md)，不表示能够重建原始 Gaussian 输出。

| Gaussian 输出内容 | 解析 | 结构化载体 | fakeG | 原文保真 | 当前边界 |
| ----------------- | ---- | ---------- | ----- | -------- | -------- |
| Gaussian 软件和版本 | 部分支持 | `qm_software`、`qm_software_version` | 支持 | 不支持 | 覆盖已有 Gaussian 版本打印形式；无法从缺失 header 的截断文件推断准确版本。 |
| Link0/options | 部分 | 文件和帧的 `options`、`resource_request.num_cpu`、`resource_request.memory` | 支持 | 不支持 | MolOP 读取 `%nproc`、`%nprocshared`、`%nprocs`、`%cpu` 和 `%mem`，并将请求值同步到兼容字段 `request_num_cpu` 和 `request_memory`。缺失的值保留为 `None`。 |
| route 和 title | 部分支持 | `keywords`、`title_card`、`semantic_route` | 支持 | 不支持 | route 语义与 GJF 共用；标题和 route 均为归一化文本，不保留装饰线。 |
| method、functional、basis、任务 | 部分 | `model_chemistry`、`task_requests` 及兼容字段 | 部分 | 不适用 | 只结构化共用 route parser 已识别的关键词；结果性质不会仅因 route 请求而被伪造。 |
| charge 和 multiplicity | 支持 | frame/file 顶层字段 | 支持 | 不支持 | 从 Gaussian charge/multiplicity 行或 archive metadata 提取，主日志值优先。 |
| Link1 / 多 segment 上下文 | 部分 | segment/frame 索引和传播后的任务元数据 | 部分 | 不支持 | 后续 frame 继承适用的 section metadata；低层 Link enter/leave 不作为公共业务记录。 |
| input orientation | 部分支持 | `atoms`、`coords` | 支持 | 不支持 | 解析最后适用的 input orientation；不保存表格空白和 center number。 |
| standard orientation | 部分支持 | `standard_coords`、变换矩阵 | 支持 | 不支持 | 可计算 input/standard 刚体变换；缺少 input orientation 时可能用 standard orientation 回填坐标。 |
| 仅结构快速解析 | 支持 | atoms、coords 和基础 frame 数据 | 不适用 | 不适用 | `only_extract_structure` 在 orientation 后停止，不提取能量、频率、热化学等昂贵字段。 |
| 转动常数 | 部分 | `rotation_constants`、`thermal_informations.rotational_constants` | 部分 | 不支持 | 两处均以 GHz 为单位。写出时采用热化学表中的转动常数，省略坐标表后的单独数值。 |
| SCF/reference energy | 支持 | `energies.reference_energy`、energy observations | 支持 | 不支持 | 从 `SCF Done`、成功的 Gaussian External 能量返回或对应 `RExternal` archive 记录提取；fakeG 统一写成 `E(SCF)`，不保留原方法标签和 cycle 详情。 |
| MP2、MP3、MP4、MP5 | 部分 | `energies.mp*_energy` | 不支持 | 不支持 | 覆盖当前正则识别的 `EUMP*`/MP5 打印；并非所有 MP correction 和 spin-component 表。 |
| CCSD、CCSD(T) | 部分 | `energies.ccsd_energy`、`ccsd_t_energy` | 不支持 | 不支持 | 读取已支持的总能量行；其他 coupled-cluster 变体和 correction table 不保证。 |
| 归档能量补全 | 部分 | 合并后的 `energies` | 间接 | 不支持 | 优先使用日志正文中直接输出的能量。若 `Scan` 归档列出多个扫描点的能量，MolOP 取最后一个值补全末帧。其他任务类型的多值能量列表会跳过。 |
| 总自旋 | 部分 | `total_spin.spin_square`、`spin_quantum_number` | 支持 | 不支持 | 只覆盖标准 `S**2`/`S` 打印形式。 |
| MO 能级、占据和对称性 | 部分 | `molecular_orbitals` | 不支持 | 不支持 | 支持 alpha/beta、开壳层和无空格分隔的数值。已打印的系数矩阵见 `wavefunction`。 |
| Mulliken / spin population | 部分 | `charge_spin_populations` | 不支持 | 不支持 | 支持独立表和开壳层合并 charge/spin 表；表头、总和及打印精度不保留。 |
| APT / Lowdin population | 部分 | `charge_spin_populations` | 不支持 | 不支持 | 只覆盖已有样例的标准表格。 |
| Hirshfeld / CM5 | 部分 | `populations["hirshfeld_charges"]`、`populations["hirshfeld_spins"]`、`populations["cm5_charges"]` | 不支持 | 不支持 | 提取 Hirshfeld charge/spin 和 CM5 charge series。 |
| NPA / ESP 原子电荷 | 部分 | `populations["npa_charges"]`、`populations["esp_charges"]` | 不支持 | 不支持 | 分别读取总 NPA 电荷表和 α、β 自旋电荷表。NBO 键级矩阵单独保存在 `bond_orders`。 |
| electronic spatial extent | 部分 | `polarizability.electronic_spatial_extent` | 不支持 | 不支持 | 只覆盖 population 区段中的标准 scalar 行。 |
| dipole 和高阶多极矩 | 部分 | `polarizability` 的 dipole、quadrupole、traceless quadrupole、octapole、hexadecapole | 不支持 | 不支持 | 支持已识别的 field-independent/response 打印；不保证全部单位和频率依赖变体。 |
| polarizability | 部分 | isotropic、anisotropic、tensor 字段 | 不支持 | 不支持 | 合并 population、response 和 archive 来源；后出现的明确 response 数据可覆盖早期近似值。 |
| harmonic frequencies | 部分 | `vibrations.frequencies`、虚频标记 | 支持 | 不支持 | 解析连写数值；不支持 anharmonic/VPT2 结果表。 |
| reduced mass、force constant、IR | 部分 | `vibrations` 对应数组 | 支持 | 不支持 | 与频率按 mode 对齐，包含单模式线性分子；VCD/ROA 暂不映射。 |
| normal-mode displacement | 部分 | `vibrations.vibration_modes` 和 axis metadata | 支持 | 不支持 | 规范为 mode/atom/Cartesian；normalization 和 mass weighting 当前标为 `unknown`。 |
| temperature 和 pressure | 部分 | frame `temperature`、`pressure` | 支持 | 不支持 | 来自 frequency/thermochemistry 标准行；archive 不凭空补造缺失的温压。 |
| molecular mass、惯性矩和转动数据 | 部分 | `thermal_informations` | 支持 | 不支持 | 覆盖 mass、moments、symmetry number、rotational temperatures/constants。 |
| vibrational temperatures | 部分 | `thermal_informations.vibrational_temperatures` 及 mode indices | 支持 | 不支持 | 优先映射正频 mode；数量无法一致时只保留可证明的数组关系。 |
| ZPVE 和 thermal corrections | 部分 | `thermal_informations` 的 ZPVE/TCE/TCH/TCG | 支持 | 不支持 | 原文单位为 Hartree/粒子，模型默认单位为 kcal/mol。 |
| U0、UT、H、G、entropy、Cv | 部分 | `thermal_informations` | 支持 | 不支持 | 覆盖 Gaussian 标准 thermochemistry summary；不是完整热化学原文模型。 |
| Cartesian forces | 部分 | `forces` 和 axis/order/orientation metadata | 不支持 | 不支持 | 数组形状固定为 `(N, 3)`、source atom order；orientation 当前通常为 `unknown`。 |
| Cartesian Hessian | 部分 | `hessian` 和 axis/order/orientation metadata | 不支持 | 不支持 | 主 second-derivative block 优先，archive 可回填；矩阵要求 `(3N, 3N)`。 |
| Berny convergence | 部分 | `geometry_optimization_status` | 支持 | 不支持 | 提取 force/displacement、threshold、energy change 和 optimized 标记；其他 optimizer 形式可能未结构化。 |
| SCF 与 termination status | 部分 | frame-local `status`、segment/file 聚合 status | 合成 | 不支持 | SCF 证据属于 frame；normal/error termination 属于 segment/file。fakeG 终止行不是原始状态复现。 |
| CPU / elapsed time | 部分支持 | 独立的 `cpu_time` / `wall_time`；`running_time` 是墙钟时间别名 | 部分 | 不支持 | 文件按物理量分别汇总选中任务段；帧优先采用本帧 Link 计时。多帧 fakeG 移除逐帧时间行。 |
| archive tail metadata/coords | 部分 | 缺失字段 fallback | 间接 | 不支持 | archive 可补充 metadata、坐标、能量、热化学、polarizability 和 Hessian；live 数据优先。 |
| TD excited-state 结果 | 不支持 | 无稳定公共结果合同 | 不支持 | 不支持 | route 可识别 TD 请求，但 excitation energies、oscillator strengths 等结果尚未结构化。 |
| NMR magnetic shielding | 部分 | `nmr.gauge`、逐原子 `shielding_tensors`、isotropic、anisotropy、principal values | 不支持 | 不支持 | 覆盖标准 SCF GIAO `(ppm)` 打印；张量按 source atom index 对齐，Cartesian orientation 当前标记为 `unknown`。逐原子 shielding 可通过 `qm_embedded_rdmol(embed_nmr=True)` 写入 RDKit atom properties。 |
| NMR spin-spin coupling | 部分 | `spin_spin_coupling_k`、`spin_spin_coupling_j`、`spin_spin_coupling_k_components`、`spin_spin_coupling_j_components`、`coupling_atom_indices` | 不支持 | 不支持 | 将分块下三角 total 和 FC/SD/PSO/DSO K/J 表展开为 Hz 单位对称方阵；coupling 矩阵仍保留为 frame-level 原子对数据。 |
| EPR、参考化学位移等专用结果 | 不支持 | 无稳定公共结果合同 | 不支持 | 不支持 | route 请求不代表结果字段已覆盖；这些结果暂不提供结构化字段。 |
| 坐标/graph 格式转换 | 支持 | frame structure / recovered graph | 不适用 | 不适用 | 坐标转换依赖成功提取结构；graph 转换还依赖键级和电荷状态恢复质量。 |
| 原始日志无损重写 | 不支持 | 原始文件 | 不支持 | 不支持 | 帧和组件树保存解析后的字段。需要逐字核对时请保留原始文件。 |

`capture_source_evidence=True` 会保留能量、SCF 和优化收敛等来源证据，适合审计解析结论；
默认模式更偏向结果提取。无论是否捕获证据，`g16log` 都不承诺保存完整原始输出结构。

Raman 结果包含 `raman_activities` 和独立的
`raman_depolarization_ratios_polarized` / `_unpolarized` 数组，单模式和频谱导出保留
两种约定。NBO 键级保存在 `bond_orders` 中，总量与 alpha/beta 分别保存，打印零保持为零。
公共单位与语义规则见 [公共数据模型](../data_model.md)。

## 属性来源与读取约定

<!-- parsing-basis:start -->

下表说明文件中的信息如何对应 MolOP 数据。公共单位、编号和缺失值说明见
[数据容器与跨 QM 语义](../data_model.md)。

参考资料：[Gaussian 输入格式](https://gaussian.com/input/); [Gaussian 振动分析](https://gaussian.com/freq/); [NBO 手册 B.6.5/B.6.11](https://nbo6.chem.wisc.edu/nboman.pdf)。

| 属性 | 文件标记或数据来源 | 读取或写出约定 |
| ---- | ------------------ | -------------- |
| <!-- parsing-basis:Gaussian job metadata -->Gaussian 任务信息 | Gaussian 版本标题；Link0 / `#` Route；`Charge = ... Multiplicity = ...`；溶剂与原子质量记录 | 映射程序/版本、计算方法、请求与资源、电荷/多重度、溶剂及打印质量；缺失关键词不作为已计算属性的依据。 |
| <!-- parsing-basis:Title card -->标题 | `Link 101 分隔线之间回显的标题` | `title_card` 来自回显标题区；规范化及写出时的文件名回退是 MolOP 策略。 |
| <!-- parsing-basis:Route keywords and calculation setup -->Route 关键字与计算设置 | 回显的 `#` Route；`%mem`、`%nproc`；`SCRF/TD/Pop/Opt/Freq` | 按 Gaussian route 语法映射公共输入请求，未知选项保留原文；HF 是参考方法类别，不作为 DFT 泛函。 |
| <!-- parsing-basis:Input and standard orientations -->输入方向与标准方向 | `Input orientation / Standard orientation tables`; `AtmWgt and thermochemical atom masses` | 坐标为 Å 并保持来源原子序；input→standard 变换由匹配几何推导，向量/张量保持其坐标约定；打印同位素质量与周期表默认质量区分。 |
| <!-- parsing-basis:Rotational constants -->转动常数 | `Rotational constants (GHZ)/(cm-1), including overflow markers` | `rotation_constants` 统一 GHz，波数用光速转换；溢出标记不解释为零。 |
| <!-- parsing-basis:SCF and electronic energies -->电子能量与总自旋 | `SCF Done`; `External Energy`; `EUMPn/MP5/E(Corr)/CCSD(T)`; `<S**2> and S` | `energies` 以 Eh 分别保留参考及相关总能量，可附原始标签；`total_spin` 使用打印的 <S²>/S；归档补全不覆盖直接输出参考能量，多重度不等于观测 <S²>。 |
| <!-- parsing-basis:Molecular orbitals and population analysis -->分子轨道、布居与键级 | `Alpha/Beta occupied/virtual eigenvalues and symmetries`; `Mulliken/APT/Lowdin/Hirshfeld/CM5/NPA/ESP tables`; `NBO Wiberg/NAO-overlap/MO tables` | MO 能量为 Eh，自旋通道缺项保留未知而不截断；电荷/自旋布居保留方案。NBO 总量和 alpha/beta 矩阵独立，保留打印零及负值；电子空间范围与多极矩按来源单位转换。 |
| <!-- parsing-basis:Wavefunction and AO matrices -->波函数与 AO 矩阵 | `GFInput`、`GFPrint`、`Molecular Orbital Coefficients`、`Natural Orbital Coefficients` | [布居分析选项](https://gaussian.com/population/)决定表格范围。按列号保留轨道，用 α、β 电子数区分 ROHF 单占轨道。自然轨道本征值是占据数。 |
| <!-- parsing-basis:Vibrational frequencies and IR intensities -->振动、IR 与拉曼 | `Frequencies --`; `Red. masses`; `Frc consts`; `IR Inten`; `Atom AN X Y Z`; `Raman Activ`; `Depolar (P)/(U)` | 频率 cm⁻¹、质量 amu、力常数 mdyne/Å、IR km/mol、活性 Å⁴/amu；P/U 为不同无量纲比值。按每组实际模式数解析，原文模式号与内部索引区分；不完整 Raman 可选列保持缺失。 |
| <!-- parsing-basis:Thermochemistry -->热化学 | `Temperature/Pressure`; `molecular mass/inertia/symmetry`; `rotational/vibrational temperatures`; `zero-point/thermal corrections`; `electronic+thermal sums`; `E(Thermal)/CV/S` | 区分 ZPVE、U₀、TCE/TCH/TCG 和 U/H/G 总量（原文为 Eh/particle，默认转换为 kcal/mol）；熵/CV 为 cal/mol/K，质量 amu、温度 K、压力 atm。保留 RRHO 依据及振动温度与正频模式的对应，不从单个能量猜测条件。 |
| <!-- parsing-basis:Dipole and polarizability -->偶极矩与极化率 | `Dipole moment (Debye)`; `Exact/Approx polarizability`; `Dipole=/Polarizability=`; `multipole labels` | 不同打印节分别使用 Debye 或原子单位，按具体节转换；极化率（a₀³）、电子空间范围（a₀²）、偶极（Debye）及高阶多极矩（Debye·Åⁿ）分别保存，不假设与其他程序张量排列相同。 |
| <!-- parsing-basis:NMR shielding and spin-spin coupling -->NMR 屏蔽与自旋耦合 | `Isotropic/Anisotropy`; `XX..ZZ`; `Eigenvalues`; `FC/SD/PSO/DSO and total K/J tables` | 屏蔽张量及主值使用 ppm；K/J 表按打印 Hz 约定分别保存总量与贡献；原子索引转为 0 基，缺失单元为 NaN；屏蔽不等于参考化学位移。 |
| <!-- parsing-basis:Cartesian gradients and forces -->笛卡尔力 | `Forces (Hartrees/Bohr) table` | `forces` 直接使用打印力值（Eh/Bohr），不对已经是力的表再次取负；轴按来源原子/笛卡尔顺序。 |
| <!-- parsing-basis:Cartesian Hessian -->笛卡尔 Hessian | `Force constants in Cartesian coordinates`; `blocked column/row indices` | 按分块行列号重组 Eh/Bohr² 的对称笛卡尔 Hessian，并声明原子/笛卡尔轴；不与质量加权动力学矩阵混用。 |
| <!-- parsing-basis:Geometry optimization convergence -->几何优化收敛 | `Maximum/RMS Force`; `Maximum/RMS Displacement`; `threshold and YES/NO`; `Optimization completed` | 分别保存观测值、阈值、收敛布尔值及完成状态；缺行保持未知，不视作成功；字段对应所选帧。 |
| <!-- parsing-basis:Gaussian archive section -->Gaussian 归档区 | `Backslash-delimited archive: method, geometry, HF/MPn/CC energies, thermal/multipole/Hessian records` | 按归档标签补全，不覆盖更直接的已有值；归档存在不自动代替 SCF/终止状态依据，缺项保持缺失。 |
| <!-- parsing-basis:Termination status -->终止与 SCF 状态 | `Normal/Error termination`; `SCF Done`; `External Energy`; `convergence-failure markers` | 正常终止与 SCF 成功分开，segment 状态不被帧字段覆盖；不单凭能量补造完整状态。 |
| <!-- parsing-basis:CPU and elapsed time -->计算耗时 | `Job cpu time: days/hours/minutes/seconds`; `Elapsed time`; `Leave Link cpu/elap` | CPU 和墙钟秒数分别存入 `cpu_time`、`wall_time`，`running_time` 是墙钟时间别名；文件层优先作业总计，帧层优先本帧 Link 计时，各物理量独立回退。总计和 Link 明细择一使用，不重复相加；缺少墙钟时间时保持未知。 |
| <!-- parsing-basis:Link1 multi-step jobs -->Link1 多步骤任务 | `Link1/Entering Link 1 and frame orientation/SCF boundaries` | 按任务与几何区块划分 segment 和帧，计算设置与终止证据在对应 segment 内分配，不跨任务继承成功状态。 |
| <!-- parsing-basis:Registry conversion -->格式转换 | `解析得到的几何/分子图与目标格式写出选项` | 由解析字段调用目标写出器，必要时恢复拓扑；转换不等于新的量化计算，也不保留所有原日志节。 |

<!-- parsing-basis:end -->
