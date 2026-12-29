# QM 公共数据模型设计

Gaussian、ORCA、CP2K、VASP 和 Psi4 等格式在源文件提供相应信息时，使用统一的结构化字段保存计算请求和结果。

## 分层原则

1. **输入请求**记录计算要做什么。根据原文填写 `model_chemistry`、`task_requests`、`resource_request`、
   `excited_state_requests` 和 `multireference_requests`。
2. **结果容器**保存计算结果，包括 `energies`、`molecular_orbitals`、`vibrations`、`single_point_properties`、
   `electronic_states` 和 `multireference_result` 等。仅凭结果无法确定用户当初指定了哪些选项。
3. **兼容字段**供已有调用方读取 `method`、`functional`、`basis_set`、`keywords`、
   `request_num_cpu`、`request_memory` 和 `resources_raw`。

## 同步兼容字段

`project_common_qm_fields()` 从结构化字段更新兼容字段。结构化字段中的空值会清除对应兼容字段的旧值。
以 DFT 为例，具体方法名和兼容字段 `method` 的值可能不同。

```python
from molop.io.base_models.ChemFileFrame import BaseQMInputFrame
from molop.io.base_models.DataClasses import QMModelChemistry

frame = BaseQMInputFrame(
    basis_set="old",
    model_chemistry=QMModelChemistry(method_family="DFT", method="B3LYP"),
)
frame.project_common_qm_fields()
assert frame.model_chemistry.method == "B3LYP"
assert frame.method == "DFT"
assert frame.basis_set == ""
```

这个方法还会将 `model_chemistry.raw_keywords` 写入 `keywords`，将 `resource_request` 的
`num_cpu`、`memory`、`raw` 分别写入 `request_num_cpu`、`request_memory`、`resources_raw`。
如果模型提供 `auxiliary_basis_set` 和 `dispersion_correction`，也会同步这两项。

旧接口 `refresh_common_qm_containers()` 先调用 `backfill_common_qm_containers_from_legacy()`，
用旧字段补全结构化字段中的空值，再同步兼容字段。要主动清空或修改某项信息，应直接修改结构化容器，
再调用 `project_common_qm_fields()`。

## 输入请求容器

`QMModelChemistry` 记录计算方法、基组和环境设置。

- `method` 保存用于匹配计算方案的具体电子结构方法名。
  Gaussian 的 `R`、`U`、`RO` 前缀单独保存在 `spin_treatment` 中。Gaussian 路由解析结果还会保留原始写法。
- 泛函与色散属于同一模型化学表达。Gaussian 和 ORCA 都应把色散后缀写进 `functional`，例如 `B3LYP-GD3BJ`。
- `dispersion_correction` 同时保留规范化的色散标识，例如 `GD3BJ` 或 `D4`。
- `basis_sets` 用于混合基组、辅助基组、ECP 和原子级覆盖；`basis_set` 只表示主全局轨道基组。
- `solvation_model` 和 `solvent` 表示输入请求，不等同于输出层的 `BaseCalcFrame.solvent`。

`QMTaskRequest` 只描述通用任务类型与通用选项，例如 `sp`、`opt`、`freq`、`excited_state`、`multi_reference`。
`scan_coordinates` 按顺序保存扫描轴，原子下标从零开始。激发态和多参考的专有参数放在专门容器中。

`ExcitedStateRequest` 描述输入侧的根、态数、自旋通道、根跟踪 和请求性质。

`MultireferenceRequest` 描述输入侧的多参考方法、参考方法、活性空间、电子态分组、阈值和修正。

## 结果容器

`ElectronicStates` 表示态/根分辨的输出结果，适合激发态、MRCI、CASSCF 等结果。它不替代 `energies`，后者仍用于总体或基态能量。

`MultireferenceResult` 表示多参考输出结果，包括多参考方法、活性空间、态分辨结果、修正和诊断。它不替代输入侧的 `MultireferenceRequest`。

## 跨格式结果语义

以下约定统一用于 Gaussian 日志、FCHK、ORCA 日志和 xTB 标准输出。
回归测试位于 `tests/test_qm_result_semantics.py` 及各格式的数值测试中。

- **状态身份**：`state_index` 是内部唯一的非负编号，`root` 保留程序根编号。
  `is_ground_state=True` 明确表示基态，`False` 表示激发态，`None` 表示未知。
  不按列表位置或根编号零猜测基态。只有激发态的集合仍导出全部已知跃迁；
  未存储基态记录时，跃迁的内部初态编号为 `None`，打印的初态标签及根编号保留在跃迁属性中。
- **缺失观测值**：未知轨道能量、键级及耦合矩阵项在内部使用数值型 `np.nan`；
  未知占据数和对称性标签使用 `None`。仅明确允许缺失的字段将 NaN 导出为 JSON `null`，
  二进制 ndarray 导出保留 NaN；无穷值仍不能导出为 JSON。实际打印的零保持零。
  `BondOrders` 的每条 `BondOrderMatrix` 保存打印阈值和缺失原因，RDKit 嵌入跳过未观测原子对。
- **自旋通道**：公共轨道校验器补齐较短或缺席的通道，但不据此推断限制性。
  解析器须明确识别共享的限制性轨道；`orbital_basis`、`occupancy_origin` 和
  `total_occupancies` 区分打印的自旋占据数与从共享空间轨道推导的占据数。
  闭壳层总占据数等分；有依据的整数高自旋总占据数可拆分到两侧；其他开壳层情况保留未知自旋占据数。
  xTB 未打印的轨道区间不视为未占据。打印的 HOMO/LUMO 标记写入
  `reported_homo_index`、`reported_lumo_index`；仅凭分数占据数不推断前线轨道或 SOMO。
- **振动模式**：解析后的 `mode_indices` 从零开始，作为稳定内部编号；
  `source_mode_indices` 单独保存打印编号，只有数组而没有打印编号时为 `None`。
  筛选保留两种编号。单个 `Vibration` 及 IR/Raman 谱带继续携带来源程序、方向、归一化和质量加权信息。
  不通过缩放源向量来强行统一不同程序的归一化结果。
- **热化学**：修正量与总量保持既有定义，例如 `U_T = Eel + TCE`、
  `H_T = Eel + TCH`、`G_T = Eel + TCG`。容器在来源可确认时同时保存温度、压力、
  `entropy_model`、频率缩放、排除模式的截断、谐振子/转子插值参考频率及虚频截断，
  property bundle 导出继续保留这些条件。转子插值参考频率不等于排除低频模式的阈值；
  仅有 FCHK 热化学总量时，不猜测熵模型。

Gaussian 拉曼活性与 P/U 退偏振比独立存储：
`raman_depolarization_ratios_polarized` 为平面偏振，`raman_depolarization_ratios_unpolarized` 为非偏振；
无后缀字段仅用于来源未明确偏振约定的比值。xTB PTB 频率和活性分别保留
`frequency_method`、`raman_activity_method`，FCHK 热校正的推导式保存在 `derivations`。
公共容器概览和用户侧比较规则见[数据容器与跨 QM 语义](../../reference/data_model.md)。

手动构造电子态时需要显式设置 `is_ground_state`。需要原始振动编号时，使用 `source_mode_indices`
或单模式的 `Vibration.source_mode_index`。跨程序比较时，区分未知矩阵项和实际观测到的零值。

## 分子图、周期性成键和量子化学键级

三种数据分别回答分子如何连接、连接的是哪个周期镜像、某种计算方法给出的键级是多少。

- 如果源文件提供分子图，通过 [`provided_topology`](../contracts/parser.md#frame_parser) 保留其成键关系。
- 具备 `PeriodicGeometryFields` 的帧可以只有 `periodic_cell` 而没有坐标。
  `periodic_structure` 需要晶胞、原子和位置，返回按源顺序排列的独立 `PeriodicStructure` 快照。
  替换结构时必须保留相同的原子和顺序。每条 `PeriodicBond` 单独保存目标晶胞的平移量。
  读取这些属性不会运行 MolGR。详见[周期性结构](../../reference/periodic.md)。
- `BondOrderMatrix` 记录特定计算方案给出的原子对键级。它无法区分相邻晶胞中的镜像，也无法替代原始分子图。

## 可扩展键级记录

键级记录与原子布居采用相同的容器设计。`BondOrders.bond_orders` 是稳定标识符到
`BondOrderMatrix` 的字典。`scheme` 是可扩展字符串；自旋通道、来源标签、打印阈值、
缺失原因和程序元数据保存在对应记录中，不另设按名称关联的平行字典。

```python
import numpy as np
from molop.io.base_models.DataClasses import BondOrderMatrix, BondOrders

orders = BondOrders(bond_orders={
    "mayer_bond_order": BondOrderMatrix(
        scheme="mayer",
        values=np.array([[np.nan, 0.9], [0.9, np.nan]]),
        source_label="Mayer bond orders larger than 0.1",
        print_threshold=0.1,
        missing_reason="未打印的原子对",
    ),
})
matrix = orders["mayer_bond_order"].values
```

新增键级方案直接增加字典记录，不修改 serializer 或导出字段清单。
各矩阵须为同尺寸、非空方阵；帧有结构时，尺寸还须与源原子数一致。
`bond_order_items()`、`bond_order_names` 和 `get_bond_order()` 提供通用访问；
property bundle 和 RDKit 嵌入均遍历这些记录。RDKit 跳过未知项，对已有键保留已观测的零值。

旧调用 `BondOrders(mayer_bond_order=matrix)` 迁移为上述字典构造；
`frame.bond_orders.mayer_bond_order` 改为 `frame.bond_orders["mayer_bond_order"].values`。
旧平铺字段不再接受，避免记录被忽略。序列化的矩阵位于
`bond_orders[记录名]["values"]`，其 NaN 仍导出为 JSON `null`。

## 解析器和模型的分工

1. 按照[文件解析器契约](../contracts/parser.md#file_parser)识别格式、定位原文区间，提取文件或作业的元数据。
   将定位到的每一帧交给帧解析器。
2. 解析程序特有语法并构造公共结构化容器。尚无公共字段的程序细节保存在 `options` 中。保留原始关键词与资源指令以便核对原文。
3. 由[模型](../contracts/model.md)同步兼容字段。继承 `CommonQMFields` 的模型在校验后自动同步。
   ORCA 使用 `ORCACommonQMFieldsMixin` 和 `ORCAOutputQMFieldsMixin` 统一处理。
   复用现有的模型钩子可以避免重复同步。
4. 一起测试结构化字段和兼容字段，覆盖空值及旧值残留的情形。参见 `tests/test_common_qm_data_containers.py`。
