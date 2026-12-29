# 数据容器与跨 QM 语义

MolOP 将不同程序的输入和输出映射到公共数据容器。读取 Gaussian、ORCA 或 xTB 后，
可以使用相同字段访问同类物理量，同时通过来源、计算条件和约定识别它们之间的差异。

本页介绍公共容器及跨程序比较时的解释规则。按性质查字段见[科学字段索引](model_fields.md)，
各格式实际可填充的字段及解析依据见[格式支持概览](format_support.md)。容器中定义了某个字段，
并不表示每个程序或计算任务都会提供它。

## 数据层级

`AutoParser(path)` 返回批量文件容器；`batch[0]` 是文件，`batch[0][-1]` 是该文件保留的最后一帧。
文件可以包含多个计算步骤（segment），每个步骤又可以有多个几何或结果帧。

| 层级 | 容器与入口 | 内容 |
| ---- | ---------- | ---- |
| 批量 | `FileBatchModelDisk` | 文件集合、选择、汇总和批量转换。 |
| 文件 | `BaseChemFile`；结构、输入及结果文件分别使用 `BaseCoordsFile`、`BaseQMInputFile`、`BaseCalcFile` | 文件格式、来源、步骤、文件级计算设置和帧集合。 |
| 帧 | `BaseChemFileFrame`；`BaseCoordsFrame`、`BaseQMInputFrame`、`BaseCalcFrame` | 某个几何或结果的结构、请求、科学性质及状态。 |
| 性质 | 例如 `frame.energies`、`frame.vibrations` | 一个领域的结构化数据，或包含逐项记录的集合。 |
| 通用表示 | `PropertyTable`、`Spectrum`、`PropertyBundle` 等 | 供表格、光谱及跨系统导出使用的数据视图。 |

比较多步骤文件时，先选择对应任务和帧；文件级汇总不能替代每帧的计算条件。
`file_frame_index` 保留源文件中的帧顺序，`segment_index` / `segment_frame_index` 标识步骤及步内帧。
`frame_id` 属于当前帧集合，筛选或重排后不宜作为来源身份。

## 公共数据容器

以下科学数据类型可从 `molop.io.base_models.DataClasses` 导入；通用表示类型位于
`molop.io.base_models.Bases`。表中列出用途和主要访问方式，完整签名见 [Python API](api/io.md)。

### 输入请求与计算设置

[Q-Chem 输入](formats/qcheminp.md)和 [Psi4 输入](formats/psi4inp.md)共用 `frame.input_geometry` 保存片段、坐标变量和特殊原子中心。`frame.coords` 只含真实原子的笛卡尔坐标。Q-Chem 的 `READ` 引用保存在 `frame.input_geometry.read`，没有内嵌坐标时该帧的坐标数组为空。

| 容器 | 入口或关系 | 用途 |
| ---- | ---------- | ---- |
| `QMModelChemistry` | `model_chemistry` | 方法类别、具体方法、参考方法、泛函、基组、色散、自旋处理及输入溶剂设置。 |
| `QMBasisSet` | `model_chemistry.basis_sets` 中的记录 | 按角色和作用范围区分轨道基组、辅助基组、ECP 及元素/原子级覆盖。 |
| `QMResourceRequest` | `resource_request` | CPU 数、内存和程序特有资源选项；保留原始指令。 |
| `QMTaskRequest` | `task_requests` 中的记录 | 单点、优化、频率、扫描等任务及导数阶数、目标态和性质请求。 |
| `ScanCoordinate` | `task_requests[0].scan_coordinates` | 扫描轴的原子索引、起止值、增量及可选的约束力常数。原子索引从 0 开始。 |
| `ExcitedStateRequest` | `excited_state_requests` 中的记录 | 激发态方法、请求根数、目标根、自旋通道和 root following。 |
| `ActiveSpace` | 多参考请求或结果中的 `active_space` | 活性电子数、轨道数及活性、非活性、冻结轨道列表。 |
| `MultireferenceStateBlock` | `MultireferenceRequest.state_blocks` 中的记录 | 按多重度和对称性划分的根数、参考空间及活性空间。 |
| `MultireferenceRequest` | `multireference_requests` 中的记录 | 多参考方法、态区块、阈值和请求修正。 |
| `ExplicitSolventRequest` | ORCA 输入的 `explicit_solvent_requests` | 显式溶剂放置数量、液滴/团簇设置和溶剂文件等请求。 |

### 周期结构与拓扑

[CP2K](formats/cp2kinp.md) 和 [VASP](formats/poscar.md) 的每一帧用 `frame.cell` 的三行存放三个晶格矢量。`frame.cell` 和笛卡尔坐标 `frame.coords` 的单位均为 Å。`frame.pbc` 的三个布尔值依次记录各方向的周期性。缺少晶胞或无法确定周期性时，对应字段为 `None`。晶胞随计算变化时，请逐帧取值。

[CP2K 输出](formats/cp2kout.md) 中的某次能量计算可能没有对应的坐标。使用几何结构前，请检查 `frame.atoms`。用 `frame.check_export("xyz")` 可查看导出到分子格式时会丢失哪些周期性信息。

以下类型也可以从 `molop` 直接导入。坐标转换、成键和存档示例见[周期结构与跨晶胞成键](periodic.md)。

| 容器 | 入口或关系 | 用途 |
| ---- | ---------- | ---- |
| `PeriodicCell` | `frame.periodic_cell` | 晶格矢量、周期方向、晶胞参数、倒格矢与最短像。 |
| `PeriodicStructure` | `frame.periodic_structure` | 保持原子顺序的独立结构，包含晶胞、坐标、逐原子属性及周期键。 |
| `PeriodicBond` | `frame.periodic_bonds` | 两个原子的索引、终点所在晶胞的整数平移和键级。 |
| `PeriodicTopology` | `frame.periodic_topology` | 按目标原子和晶胞像区分近邻，计算配位数和连通分量。 |
| `PeriodicComponent` | `structure.topology.components` | 连通分量中的原子索引和跨晶胞延展的维度。 |

### 坐标与注释

| 容器或类型 | 入口或关系 | 用途 |
| ---------- | ---------- | ---- |
| `CoordinateContainer` | 有序坐标记录的通用集合 | 提供 `items`、索引、遍历，以及真实原子与 dummy/ghost 的区分。 |
| `AtomInInternalCoords` | 内坐标中的单原子记录 | 参考原子索引、键长、键角、二面角及 dummy/ghost 标记。 |
| `InternalCoords` | `AtomInInternalCoords` 集合 | 内坐标与笛卡尔坐标的转换；长度为 Å，角度为度。 |
| `CoordinateParameter` | 单个坐标参数或扫描变量 | 参数名、原始表达式、起止值和步数。 |
| `CoordinateParameters` | `CoordinateParameter` 集合 | 有序参数、扫描定义和可用数值映射。 |
| `Comment`、`CommentContainer` | 文件或帧的 `comments` | 注释文字、原文、来源行及有序注释集合；`CommentKind` 表示注释类别。 |

笛卡尔结构直接保存在帧的 `atoms`、`coords`、`charge`、`multiplicity` 中；
`coords` 的形状为 `(N, 3)`。原始坐标、内坐标转换结果、SMILES 生成的二维坐标应按来源区分。

已有坐标时，增删原子会使原子数与坐标行数不符，MolOP 会在修改前抛出 `ValueError`。
若需更改原子数，请用匹配的原子和坐标创建新结构。单纯换算坐标单位（如
`frame.coords.ito("bohr")`）会保留已有的分子图和输入文件的内坐标表示。

### 能量、热化学、溶剂与状态

| 容器 | 常用入口 | 用途 |
| ---- | -------- | ---- |
| `Energies` | `frame.energies` | 参考、电子及方法分辨能量；`total_energy` 提供当前可用的总能量。 |
| `EnergyObservation` | `energies.observations` 中的记录 | 通过 `method`、`quantity_semantics`、`source_label` 区分总能量、相关修正和分量。 |
| `ThermalInformations` | `frame.thermal_informations`、`frame.thermal_variants` | 零点能、热修正、内能/焓/自由能、熵、热容，以及温压和低频处理条件。其他模型和温压条件按原文顺序保留。 |
| `ImplicitSolvation` | `solvent` | 输出中识别的溶剂、模型、原子半径方案及介电常数。 |
| `Status` | `status` | SCF 收敛和程序正常终止分别记录。 |
| `GeometryOptimizationStatus` | `geometry_optimization_status` | 优化完成状态、能量/力/位移判据、阈值，以及程序报告的收敛结论。 |
| `IRCPoint`、`ScanPoint` | `frame.path_point`、`job.path_frames` | 带方向和距离的 IRC 步或带坐标值的扫描点。试探帧的 `path_point` 为 `None`。 |

### 轨道、布居、键级与总自旋

| 容器 | 常用入口或关系 | 用途 |
| ---- | -------------- | ---- |
| `MolecularOrbitals`、`MoleculeOrbital` | `frame.molecular_orbitals` 及单轨道索引访问 | alpha/beta 能量、占据数、对称性、总占据数、轨道基底及前线轨道标记。 |
| `NaturalAtomicOrbitals`、`NaturalAtomicOrbital` | 自然原子轨道集合及其记录 | 轨道编号、原子、角动量、轨道类型、占据数和能量；集合可区分总量及 alpha/beta。 |
| `NaturalBondOrbitals`、`NaturalBondOrbital` | 自然键轨道集合及其记录 | 键轨道类型、成键原子、占据数、能量及离域信息；可区分自旋通道。 |
| `ChargeSpinPopulations`、`AtomicPopulationSeries` | `frame.charge_spin_populations` 及 `populations[name]` | 可扩展的逐原子电荷/自旋布居；每组记录保留方案、量类型、自旋通道与来源标签。 |
| `BondOrders`、`BondOrderMatrix` | `frame.bond_orders` 及 `bond_orders[name]` | 可扩展的原子对矩阵；每组记录保留方案、自旋、打印阈值和缺失原因。 |
| `TotalSpin` | `frame.total_spin` | `spin_square` 与 `spin_quantum_number`，分别表示自旋平方期望值和自旋量子数。 |

自然轨道等类型可以表达独立数据；是否由某个格式自动填充，以该格式页为准。

### 振动、响应与其他性质

| 容器 | 常用入口或关系 | 用途 |
| ---- | -------------- | ---- |
| `Vibrations`、`Vibration` | `frame.vibrations` 及单模式索引访问 | 频率、约化质量、力常数、IR 强度、振型、拉曼活性和退偏振比，以及模式身份与方法信息。 |
| `Polarizability` | `frame.polarizability` | 偶极矩、极化率、四极及更高多极矩和电子空间范围。 |
| `NMR`、`ShieldingTensor` | `frame.nmr` 及 `nmr.shielding_tensors` | 逐原子屏蔽张量、各向同性值、主值、各向异性，以及 K/J 耦合矩阵和分量。 |
| `SinglePointProperties` | `frame.single_point_properties` | 垂直 IP、EA、全局亲电指数、逐原子 Fukui 指数及 FOD 等专用性质。 |
| `Dispersions` | 独立色散性质记录 | `C6AA`、`C8AA`；区别于输入中请求的经验色散修正。 |

力和 Hessian 直接保存在 `frame.forces`、`frame.hessian` 中，其原子顺序、轴顺序和方向由
对应的 `*_atom_order`、`*_axis_order`、`*_orientation` 字段说明。

### 电子态与多参考结果

| 容器 | 常用入口或关系 | 用途 |
| ---- | -------------- | ---- |
| `ElectronicConfiguration` | `ElectronicState.configurations` 中的记录 | 电子组态、系数、权重、占据模式与轨道编号。`amplitude_type` 和 `spin_channel` 保留打印的 X/Y 和自旋通道。 |
| `ElectronicState` | `ElectronicStates.states` 中的记录 | 总能量、激发能、根编号、自旋/对称性、振子强度、永久偶极矩、跃迁偶极矩、各态布居及基态标识。 |
| `ElectronicStates` | `frame.electronic_states` | 态集合及态表、跃迁和电子光谱视图。初步求解的态单独保存在 `preliminary_states`。 |
| `MultireferenceResult` | `frame.multireference_result` | 多参考输出的方法、活性空间、电子态、修正及诊断。 |

### 通用表示与导出

| 容器 | 用途 | 主要字段 |
| ---- | ---- | -------- |
| `BaseDataClassWithUnit` | 带单位数据类型的公共基础；提供数值和摘要导出。 | `to_unitless_dump()`、`to_unitless_dump_with_unit_keys()` |
| `PropertyPoint`、`PropertySeries` | 单个观测与有序序列。 | `value`、`uncertainty`、`points`、轴标签及元数据 |
| `TensorProperty` | 带坐标系说明的通用张量。 | `tensor`、`frame`、`metadata` |
| `PropertyTable` | 保留每列单位的等长列表格。 | `columns`、`row_labels`、`column_names`、`row()` |
| `PropertyTransition` | 两态间的跃迁。 | 初末态编号、能量、波长、振子强度和跃迁偶极 |
| `SpectralBand`、`Spectrum` | 谱带与谱带/跃迁集合。 | 峰位、宽度、强度、归属及 `bands` / `transitions` |
| `PropertyBundle` | 按数据形状汇集性质。 | 标量、向量、张量、表、光谱、序列和跃迁映射 |

提供 `to_property_bundle()` 的性质容器可转换为通用表示；振动使用 `to_ir_spectrum()` 和
`to_raman_spectrum()` 生成光谱。导出保留可用元数据，不会补齐来源未提供的物理量。
序列化方式见[来源证据与序列化](behavior/serialization.md)。

### 来源与解析状态

| 记录或类型 | 入口或关系 | 用途 |
| ---------- | ---------- | ---- |
| `SourceSpan` | 帧或步骤的 `source_span` | 回溯原文的字节、字符和行区间。 |
| `SourceSegmentEvidence` | 文件的 `source_segments` | 计算步骤的来源、任务、状态、原始帧数及实际保留的帧。 |
| `SidecarSource` | 帧的 `sidecar_sources` | 附加文件的类型、路径和字节数。开启来源记录时还包含 SHA-256。 |
| `ParserProvenance` | 文件的 `parser_provenance` | 解析器版本、相关依赖版本及生效配置。 |
| `ParseDiagnostic` | 文件或帧的诊断集合 | 诊断编号、级别、作用范围、关联字段及消息。 |
| `ParsePresence`、`ParseCompleteness` | `parse_presence`、`parse_completeness` | 区分内容是否出现及解析是否完整；它们与计算收敛状态含义不同。 |

这些类型位于 `molop.io.base_models.source`。需要额外来源证据时，使用
`capture_source_evidence=True`；原文回溯与数据导出的用法见[来源证据与序列化](behavior/serialization.md)。

## 跨 QM 格式的语义统一

### 计算设置与结果的关系

跨程序读取计算设置时，优先查看 `model_chemistry`、`resource_request` 和各类请求容器。
`method`、`functional`、`basis_set`、`keywords` 等平铺字段是便捷投影。
Gaussian 的 R/U/RO 参考类型保存在 `spin_treatment` 中；泛函和色散同时保留规范名称及修正标识，
例如 `functional="B3LYP-GD3BJ"` 与 `dispersion_correction="GD3BJ"`。

`Freq`、NMR、激发态或显式溶剂请求描述拟执行的任务。对应的振动、屏蔽、电子态和溶剂结构
需要输出数据支持。`basis_sets` 中的角色和作用范围也应参与比较，不能只比较主基组字符串。

`resource_request.memory` 和 `request_memory` 都表示作业请求的总内存。MolOP 自动选择
B、KiB、MiB、GiB 等二进制单位，使数值落在 `[0, 1024)` 内，并保留小数。
跨单位比较时可用 `memory.m_as("byte")` 统一换算成字节。导出时，
`to_unitless_dump_with_unit_keys()` 在键名中保留单位。

- Gaussian 的 `%mem=96GB` 表示整个作业请求 96 GiB（98,304 MiB）。
  省略单位时，Gaussian 按[每个字 8 字节](https://www.cenapad.unicamp.br/parque/manuais/Gaussian/00000483.htm)计算。
  例如，`%mem=131072` 表示 1 MiB。
  `%mem=96 GB` 和 `%mem=96GB` 等价。GJF 输入省略资源指令时，MolOP 的默认值为
  1 个 CPU 和 800 MiB。日志没有打印的资源项和显式指定但无法解析的值均保留为 `None`。
- ORCA 的 `%maxcore 4000` 表示[每进程内存](https://www.faccts.de/docs/orca/6.0/manual/contents/structure.html)
  为 4000 MB，可通过 `resource_request.memory_per_process` 读取。若输入包含 `! PAL8`，
  总量为 32,000 MB（约 29.8023 GiB）。输入未指定并行时，ORCA 默认使用 1 个进程，
  总量为 4000 MB。输出没有回显输入时，请求量保留为 `None`。运行时的 MPI 进程数
  仅用于估算 CPU 时间。

### 单位、原子顺序与坐标方向

| 物理量 | 公共默认单位 | 统一规则 |
| ------ | ------------ | -------- |
| 坐标 | Å | Bohr 坐标转换为 Å；保持来源原子顺序。 |
| 电子能、轨道能 | Hartree（Eh） | 不合并总能量、参考能和相关修正。 |
| 热校正、热力学总量 | kcal/mol | 原文 Hartree 按每个粒子的能量解释后转为摩尔量。 |
| 熵、定容热容（`C_V`）和定压热容（`C_P`） | cal/(mol·K) | 温度 K，压力 atm；缺少条件时不推测。 |
| 力、笛卡尔 Hessian | Eh/Bohr、Eh/Bohr² | 梯度按 `F = -dE/dR` 转为力；已打印力不再次取负。 |
| 频率、约化质量、力常数 | cm⁻¹、amu、mdyne/Å | 模式身份和归一化另行保留。 |
| IR 强度、拉曼活性 | km/mol、Å⁴/amu | 保留各自物理量名称。 |
| 偶极矩、极化率 | Debye、Bohr³ | 张量的分量排列与坐标方向同时参与解释。 |
| 屏蔽、K/J 耦合 | ppm、Hz | 屏蔽与化学位移、K 与 J 分别保存。 |
| 计算耗时 | s | `cpu_time` 与 `wall_time` 独立保存；`running_time` 是 `wall_time` 的别名。 |

带单位数值可用 `.to(...)` 或 `.m_as(...)` 转为需要的兼容单位。
单位一致不表示坐标系一致：`forces` 为 `(N, 3)`，Hessian 为 `(3N, 3N)`；比较前应核对
原子顺序、轴顺序以及 input/standard/source 方向。没有方向依据时保持未知，不自动旋转所有张量。
帧会核对布居数组长度、键级矩阵大小和位移中的原子数是否与自身原子一致。
各可选逐模式数组要么缺失，要么与全部已存频率对齐；不完整表格不能使数值错配到其他模式。

### 计算耗时

计算文件和帧通过 `cpu_time` 保存 CPU 耗时，通过 `wall_time` 保存墙钟耗时。
所有格式的 `running_time` 均为 `wall_time` 的别名。缺少墙钟记录时，即使有 CPU 时间，
墙钟仍为 `None`；不将 CPU 时间与墙钟时间相加，也不用请求核数除算墙钟时间。

`cpu_time_source` 区分日志打印的 CPU 耗时（`observed`）与回退估算值（`estimated`）；
`None` 表示来源未知。ORCA 缺少 CPU 时间时，按墙钟时间 × 进程数估算，优先使用运行时打印的
MPI 进程数，其次使用 `%pal nprocs` 或 `PALn`。完整打印的输入没有并行请求时，采用 ORCA
串行默认值 1。墙钟时间或进程数未知时，CPU 时间仍为未知；`cpu_time_num_processes` 保存估算乘数。
该估算假设每个进程使用完整的墙钟时长，不代表实测 CPU 利用率，也不扣除等待时间。

文件按选中的源任务段分别累计两类时间；只要某个选中段缺少某类时间，该类文件总计就保持未知。
使用 `only_last_frame=True` 时，文件时间采用保留的源任务段范围，帧时间仍对应所存帧。
Gaussian 文件层优先使用打印的作业总计，帧层优先使用本帧的 Link 计时，两种来源不重复相加。
文件汇总分别列出 CPU 时间与墙钟时间。
任一选中段采用估算时，CPU 总计标为 `estimated`；仅在所有选中段的进程数相同时保留该乘数。
文件汇总还会在已知时列出 `CPUTimeSource` 与 `CPUTimeNumProcesses`。

### 能量与热化学

`energies.total_energy` 按容器定义选择可用总能量：优先 `electronic_energy`，否则依次使用
CCSD(T)、CCSD、MP5 至 MP2、`reference_energy`。各方法字段继续保留；比较计算协议时，
还需核对方法和来源标签，不能只按该便捷字段判断方法一致。

热化学使用以下定义，其中 `Eel` 为电子能量：

- `U_0 = Eel + ZPVE`；
- `U_T = Eel + TCE`；
- `H_T = Eel + TCH`；
- `G_T = Eel + TCG`。

Gaussian log 区分校正与“电子能 + 热量”总和；FCHK 由总量相减得到的热校正保留
`derivations` 公式；ORCA 的增量焓修正不能直接当作 `TCH`，打印的熵能项需除以温度得到熵。
xTB 保留实际提供的热化学汇总及 RRHO/QRRHO 条件。PySCF 同时打印两种热容。若有多组温度或压力条件，后续记录按输出顺序保存在 `thermal_variants`。

比较自由能时，同时核对温度、压力、`entropy_model`、频率缩放、低频模式排除阈值、
`rotor_reference_frequency` 和虚频处理。谐振子/转子插值参考频率与模式排除阈值是不同条件；
仅有 FCHK 总量时不补造熵模型。

### 轨道与自旋

alpha/beta 数组按轨道索引对齐，较短或缺席的通道补缺失值，保留较长通道的数据。
补齐本身不证明两个通道共享轨道谱；只有来源明确为共享受限轨道时才共享能量。

`orbital_basis` 区分共享空间轨道、自旋分辨轨道及未知情况；`total_occupancies` 保留空间轨道总占据数，
`occupancy_origin` 说明占据数是直接读取、按电子数构造还是依据受限/高自旋约定推导。
闭壳层总占据数可以等分；有高自旋依据的整数占据数可以拆分；其余无法确定的自旋占据数保持未知。
xTB 省略的轨道区间不能视为未占据，分数占据数本身也不能确定 HOMO/LUMO 或 SOMO。
打印的前线轨道标记保存在 `reported_homo_index`、`reported_lumo_index` 中。

`spin_square` 表示 `<S²>`。由它得到的
`spin_quantum_number = sqrt(<S²> + 1/4) - 1/2` 是推导的有效自旋，
对有自旋污染的波函数可能不同于理想自旋。输入多重度不替代 `<S²>` 观测。

### 实空间网格

`frame.grid` 中的 `ScalarGrid` 保存[立方体网格文件](formats/cube.md)中的采样值。
`origin` 是起点，`axes` 的每一行是一个步进向量。两者均以 Bohr 表示。
`shape` 给出三个方向的采样数。多通道数组的最后一维对应 `channel_ids`，
没有编号时按文件原序取值。`kind` 和 `unit` 指明 `values` 的物理量和单位。
`orientation` 指明网格对应的分子朝向，`nuclear_charges` 保留原文件的有效核电荷。

### 波函数、基组与矩阵

读取 [Molden](formats/molden.md)、[WFN](formats/wfn.md)、[ORCA JSON](formats/orcajson.md)、
[Gaussian FCHK](formats/g16fchk.md)、[Psi4 FCHK](formats/psi4fchk.md)、[Q-Chem FCHK](formats/qchemfchk.md)
或打印了相应表格的 [Gaussian](formats/g16log.md)、[ORCA](formats/orcaout.md)、[Psi4](formats/psi4out.md)、[PySCF](formats/pyscfout.md) 与 [Q-Chem](formats/qchemout.md)
日志后，可从 `frame.wavefunction` 访问 `Wavefunction`。普通能级表见
`frame.molecular_orbitals`。只有能级时，`wavefunction` 可为空。只提取结构时跳过波函数。

用 `sidecars=True` 读取 Gaussian、Psi4、Q-Chem 或 ORCA 日志时，FCHK 或 ORCA 分子 JSON
可以补充重叠矩阵和密度矩阵。合并矩阵前会核对坐标方向和基函数顺序。
日志中已打印的自然轨道会保留在 `wavefunction` 中，正则轨道能级可从
`molecular_orbitals` 单独读取。

| 字段 | 如何解释 |
| --- | --- |
| `coefficients[i, j]` | 第 `i` 个轨道在第 `j` 个基函数上的实系数。形状为 `(n_orbitals, n_functions)`。只打印基组或矩阵时可以是零行。 |
| `basis.functions[j]` | `GaussianBasisFunction` 给出从 0 开始的中心及壳层编号。角向部分用 `cartesian_powers` 或 `spherical_m` 描述。 |
| `basis.exponents`、`basis.contraction_coefficients` | `GaussianBasis` 的径向数据。用 `primitive_slice` 同时索引两列。指数用 bohr⁻²，`scale_factor` 单独保留。 |
| `energies`、`occupations`、`spins`、`symmetries` | 与系数行一一对应，能量用 Hartree。`electron_count` 只累加已保存轨道的占据数。自然轨道的占据数放在 `occupations`。 |
| `source_indices`、`ao_labels`、`ao_center_indices` | 源轨道编号按原文保存，AO 标签遵循源列序。中心索引从 0 开始。 |
| `density_matrices`、`overlap_matrix` | 密度矩阵按打印的名称分开存放，两个轴都采用相同的基函数顺序。重叠矩阵也使用这一顺序。 |
| `orthonormal_basis` | FCHK 正交化变换，每行对应一个独立函数，列数为 `n_functions`。 |

读取系数前检查 `wf.basis` 和 `wf.n_orbitals`。未打印指数时，日志中仍可能有系数和 AO 标签。
`basis.normalization` 标识原函数采用的归一化约定。`normalized_primitives` 表示收缩权重作用于
归一化原函数。`included_in_contraction_coefficients` 和 `included_in_mo_coefficients` 分别
表示归一化因子已并入收缩系数或轨道系数。`source` 表示沿用文件数值，约定未确认。
`basis.spherical_phase` 标明实球谐函数采用 `standard` 或 `orca` 相位约定。
用 `frame.format_transform("molden")` 或 `frame.format_transform("wfn")` 写出时，
MolOP 按目标格式调整基函数列序和相位，并使用波函数对应的坐标方向。

### 布居与键级

布居通过 `population_items()` / `population_names` 遍历，键级通过
`bond_order_items()` / `bond_order_names` 遍历。按记录的 `scheme`、`quantity`（布居）和
`spin_channel` 比较，避免将不同方案或总量与 alpha/beta 分量混合。

`populations["mulliken_charges"].values` 是逐原子数组；
`bond_orders["mayer_bond_order"].values` 是原子对矩阵。Wiberg、Mayer、MO 及其他方案使用同一类记录，
方案名保持开放。阈值表未打印的原子对保留未知，`print_threshold` 和 `missing_reason` 说明原因；
实际打印的零及允许的负值保持原值。
向 RDKit 嵌入键级时，仅给现有化学键添加属性，分子图保持不变；
非成键原子对的数值保留在帧的矩阵中。

### 振动、IR 与拉曼

`mode_indices` 是内部零基编号，`source_mode_indices` 单独保留源模式号；未打印编号的模式使用 `None`。
频率、谱强度与位移按模式身份对齐。筛选模式时，两种编号一同保留。

振型数组使用 `(mode, atom, xyz)` 顺序。来源的 `normalization`、`mass_weighting`、`orientation`
和原子顺序随数据保留，不通过再次缩放强行统一不同程序的振型。位移使用 Å 表示是容器存储约定，
归一化向量的模长不能直接解释为实验绝对振幅。

`IR_intensities` 是 IR 强度，`raman_activities` 是拉曼活性。Gaussian 的 P/U 退偏振比分别位于
`raman_depolarization_ratios_polarized` / `raman_depolarization_ratios_unpolarized`；
未明确偏振约定的来源使用无后缀字段。退偏振比无量纲，拉曼活性不包含实验激光与温度因子。
`raman_scattering_cross_sections` 的单位为 Å²/sr，与 Å⁴/amu 的 Raman 活性分开存储。
xTB 的 `frequency_method` 与 `raman_activity_method` 可不同；未打印的位移和退偏振比保持缺失。

### NMR 与电响应

`ShieldingTensor.atom_index` 是源原子顺序的零基编号。`coupling_atom_indices` 列出耦合矩阵各行和各列对应的原子。
在含 N 个原子的帧中，省略编号的矩阵必须为 N × N。只给出部分原子时，需按矩阵顺序列出这些原子的编号。
K、J 及 FC/SD/PSO/DSO 分量独立保留。FCHK 缺少同位素依据时，不由 K 补造 J。

屏蔽张量与已打印的各向同性值、主值、各向异性分别保留；缺少标量时可由张量推导。
`anisotropy_convention` 标明各向异性约定：公共缺省推导采用 Haeberlen，特定格式可保留其程序约定。
屏蔽值需结合参考物才能用于化学位移，方向未知的张量也不能直接按分量与其他程序比较。
偶极与极化率按来源单位转换，紧凑张量的分量顺序以对应格式说明为准。

### 电子态、状态与缺失值

`ElectronicState.state_index` 是内部唯一的非负编号，`root` 保留程序根编号。
构建 `ElectronicStates` 时，缺少编号的条目按顺序取得尚未使用的最小编号。传入的对象保留原值。
`is_ground_state=True` / `False` / `None` 分别表示明确基态、激发态和未知；
列表首项或 root 为零都不能单独证明基态。只保存激发态的集合仍可导出跃迁；
未保存基态记录时，跃迁内部初态编号可为空，来源标签仍随跃迁保留。

`job.status.normal_terminated` 记录程序是否正常终止。计算帧的 `is_normal` 和 `is_error`
只根据该帧的 SCF 收敛及终止标记判断。文件正常结束时，个别帧的 `is_normal` 仍可能为 `None`。
[科学字段索引](model_fields.md)展示了两种情况。

- `is_TS` 要求帧没有明确的失败记录，且频率表中恰有一个虚频。
  `vibrations.imaginary_idxs` 包含负频率，也包含原文明确标为虚频但数值舍入为零的模式。
- `is_optimized` 要求 `geometry_optimization_status.geometry_optimized` 为真。
  超过一个虚频时，检查不通过。缺少频率数据的帧仍可能通过，筛选极小值时须单独核对频率表。

未知轨道能量、键级与耦合矩阵项在数值数组中使用 `np.nan`，未知占据数和标签使用 `None`。
允许缺失的字段在 JSON 导出时将缺项表示为 `null`；`array_mode="ndarray"` 可保留数组 NaN。
打印零保持为零。容器整体缺失、数组为空和数组内某项未知是不同情况，比较与导出时应分别处理。

SMILES 的二维坐标、从坐标恢复的分子图及 fakeG 文本是生成数据。格式转换使用已有数据，
不会执行新的量化计算；公共容器统一访问与解释规则，也保留不同程序的可用信息和物理约定。
