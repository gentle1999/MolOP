# 结构恢复

从元素、三维坐标、电荷和多重度恢复分子键、键级、形式电荷与自由基状态。

已有分子图时，可以用 `Molecule.from_rdmol(mol)` 保留原图。若 RDKit 分子没有构象，
`coords.shape` 为 `(0, 3)`，仍可获取 SMILES。导出 XYZ 需要每个原子都有坐标。
模型回读时不会用拓扑记录中的绘图坐标补全缺失的几何结构。

如果你已知各原子之间没有键，请显式传入 `bonds=[]`，并提供与原子顺序一致的
`formal_charges` 和 `formal_num_radicals`。例如，下面的离子对无需坐标即可生成 SMILES。

```python
from molop.io.base_models.Molecule import Molecule

ions = Molecule(atoms=[11, 17], bonds=[], formal_charges=[1, -1], formal_num_radicals=[0, 0])
assert ions.rdmol.GetNumBonds() == 0
```

如果希望 MolGR 从坐标推断连接关系，调用 `Molecule.from_coords()` 时省略 `bonds`。

## 金属配合物示例

示例使用一个 Gaussian 16 单点计算：[下载 `mn_complex_sp.log`](../../assets/examples/mn_complex_sp.log)。
源文件没有分子图；第一次访问 `frame.rdmol` 时，MolOP 调用 MolGR 恢复拓扑。

```python
from rdkit import Chem

from molop import AutoParser

frame = AutoParser("mn_complex_sp.log", n_jobs=1)[0][-1]
mol = frame.rdmol

if mol is None:
    raise RuntimeError("结构恢复失败")

mn = next(atom for atom in mol.GetAtoms() if atom.GetSymbol() == "Mn")
dative_count = sum(bond.GetBondType() == Chem.BondType.DATIVE for bond in mol.GetBonds())

print(frame.formula)
print(f"{mol.GetNumAtoms()} atoms, {mol.GetNumBonds()} bonds")
print(f"Mn charge {mn.GetFormalCharge():+d}, degree {mn.GetDegree()}")
print(f"{dative_count} dative bonds")
print(frame.topology_reconstruction_backend, frame.topology_reconstruction_status)
```

??? example "真实输出与分子图"

    ```text
    C12H15MnO3P+
    32 atoms, 36 bonds
    Mn charge +1, degree 8
    8 dative bonds
    cpp succeeded
    ```

    ![金属配合物的原始坐标、RDKit 距离连通性与 MolGR 重建结果](../../assets/examples/mn_complex_graph_reconstruction.svg)

    | 处理方式 | 键数 | Mn 配位 | 结果 |
    | --- | ---: | --- | --- |
    | 原始 XYZ | 0 | 无 | 只有元素和坐标 |
    | RDKit `DetermineConnectivity` | 36 | 8 条 `SINGLE` | 只有距离连通性，没有键级语义 |
    | RDKit `DetermineBonds(charge=1)` | - | - | Mn 没有预定义价态，抛出 `ValueError` |
    | MolGR | 36 | 8 条 `DATIVE` | 同时恢复配体键级、形式电荷与配位键 |

    SVG 由同一计算的三种真实分子对象通过 MolOP 默认的 `rdkit-dof` 绘制器生成。
    脚本不手工编辑 SVG 路径。

这个例子的区分点不在“是否连上 36 条键”，而在恢复出的化学语义。RDKit 可以按距离连接原子，
但不能为 Mn 分配价态；MolGR 则把 8 条 Mn-C 键表示为配位键，并完成配体内部的键级与电荷分配。

## 全局配置恢复策略

在首次访问分子图前，用 `molopconfig` 设置进程默认值。

```python
from molop import molopconfig

molopconfig.graph_reconstruction_backend = "python"  # 默认值为 "cpp"
molopconfig.reconstruction_failure_policy = "return_suspicious"  # 默认值为 "raise"
molopconfig.make_dative_bonds = False  # 默认值为 True
molopconfig.make_stereochemistry = False  # 默认值为 True
molopconfig.prewarm_topologies = True  # 默认值为 False
```

单次解析可以传入 `parse_options=ParseOptions(reconstruction_failure_policy="return_suspicious")`。
MolOP 将实际使用的设置记录在帧上。不同策略的帧分组重建，互不影响。

默认策略 `"raise"` 由 MolGR 报告求解错误。访问 `frame.rdmol` 时，MolOP 会捕获该错误，
返回 `None` 并记录 `failed`。原始坐标始终保留。`"return_suspicious"` 只用于检查 MolGR
能提供的可疑候选图。电荷和多重度与电子数不相容时，两种策略都会记录 `failed`。

通过 `frame.rdmol` 检查可疑候选图。MolOP 不会从可疑图生成 SMILES、SDF 或 Gaussian 连接表。

## 可选的原生并行预热

依赖分子图的操作默认采用惰性重建。MolOP 的进程并行入口使用 spawn-like `loky` worker，因此
使用分子图的 worker 可以直接生成它，不再需要单独的主进程预热步骤。需要预先填充主进程缓存的
工作流可以设置 `molopconfig.prewarm_topologies = True`。已有分子图或已经尝试过惰性重建的 frame
会跳过；backend、配位键或立体化学策略不同的 frame 会拆成配置一致的原生批次，保证 provenance 正确。

开启后，以下操作会触发预热：

- 批量 `format_transform()` 使用图级 writer（`sdf`、`smi`、`cml`）；
- `format_transform("gjf", add_gjf_connectivity=True)`；
- 文件或批量的 frame 级 `to_summary_df()`；
- 轨迹、振动和 TS 振动动画；
- TS 前后体候选推断及其摘要/导出路径保持惰性：这些端点是在任务运行中动态生成的，因此 fresh
  loky worker 可以沿用正常路径重建临时候选，不再接收主进程生成的候选映射。
- `filter_custom()` 和 `groupby()` 任意回调。由于回调内容不可静态判断，MolOP 会在向 loky
  分发前预热当前输入快照中的全部可重建 frame，即使某个回调实际上只读取元数据。

源证据捕获明确不触碰分子图：附加 source span、hash、parser provenance 和解析诊断时不会读取
`frame.rdmol`，也不会调用 MolGR。拓扑保持惰性，只有后续的分子图相关操作显式请求时才会重建。

存在可枚举源 frame 集合的任务仅在开启选项时才会先在主进程使用 MolGR 原生 batch 预热，再启动
外层 joblib/loky 进程。TS endpoint 这类运行中动态生成候选的任务保持普通公开调用路径，允许
fresh loky worker 内进行单分子惰性重建。worker 必须由 spawn/loky 创建；fork 子进程会在进入原生
代码前被 MolGR 的 PID 门禁拒绝。

该边界也适用于显式选择的 `threading` 后端和嵌套并行调用：如果回调在 MolOP 并行任务运行期间
尝试触发未预热的重建，MolOP 会立即抛出并发错误，而不是等待可能自锁的线程池。此类调度错误
不会把分子标记为失败，之后仍可重新预热。

调用 MolGR 前，请先读完并行结果。若提前结束遍历，请对结果生成器调用 `close()`。
只要 joblib 的可复用 loky 进程池仍有待处理任务，预热就会被拒绝。MolOP 只回收自身创建的
空闲进程池，调用方创建的空闲进程池可以继续接收任务。
若要在遍历 `iter_parse_outcomes` 时立即读取每帧的 `rdmol`，建议使用 `n_jobs=1`，
避免惰性重建与尚未完成的多文件并行任务重叠。

仍有通过 `fork` 启动或启动方式不明的非托管子进程时，MolOP 也会拒绝重建。
通过 `spawn`、`forkserver` 或 loky 启动的独立子进程不受此项检查限制。
对于外部独立进程池，调用方仍需协调资源使用和任务生命周期。

不要在 MolGR 原生预热后调用 `os.fork()`，也不要为依赖分子图的任务切换到 fork 型
`multiprocessing` 后端。此类 fork 会复制原生运行时状态，无法由 Python 门禁完整兜底。
MolOP 管理的进程并行入口会显式选择 joblib 的 `loky` 后端；loky 使用独立解释器的 spawn-like
启动边界，不会通过 POSIX `fork` 继承主进程中的 MolGR 原生运行时状态。这里刻意不修改 Python
全局 `multiprocessing` start method，也不把 joblib 的 legacy `multiprocessing` 后端包装为标准
`spawn`，以免破坏 notebook、交互式入口和调用方自己的进程配置。MolOP 入口只会把外层的
joblib legacy `multiprocessing` 配置归一到 loky；外层 threading 和第三方 backend 不会被覆盖，
调用方直接传给 MolOP 并行 API 的显式 backend 也仍作为兼容覆盖保留。依赖图的任务应保留
loky；源 frame 使用已预热缓存，动态候选则允许在 worker 内单独惰性重建。原生 batch 适配器
仍只在主进程运行，worker 内调用会被拒绝，避免嵌套 MolGR 原生线程池。

MolOP 会检查原生批次是否返回每个请求的结果。重复或未知的结果会触发批次错误。若迭代器
意外结束，缺少结果的帧会记录为 `failed`。显式设置 `raise_on_error=True` 后因单帧错误停止
时，尚未收到结果的帧仍可重试。

外层 joblib 迭代器耗尽或关闭后会释放进程池门禁。MolGR 目前没有提供 Python 层的超时或
强制中断接口。如果原生调用挂起，需要通过进程隔离来处理。

可疑候选图只存放在私有缓存中。如果序列化时省略了该缓存，回读后 `frame.rdmol` 返回
`None`，帧上仍保留 `suspicious_fallback` 状态和诊断信息。

开启选项时，可枚举批量摘要和格式转换沿用操作本身的 `n_jobs` 作为原生预热上限。纯坐标的
`xyz`、ORCA input 和 Gaussian 坐标输出仍保持惰性，不会仅因为格式转换而强制重建。

## 状态含义

| 状态 | 含义 |
| --- | --- |
| `provided` | 源格式已提供键、形式电荷和自由基信息 |
| `succeeded` | MolGR 从坐标得到正常候选 |
| `suspicious_fallback` | MolGR 返回可疑候选图，仅供复核 |
| `failed` | 未能得到 RDKit 分子，`rdmol` 为 `None` |
| `None` | 尚未触发结构访问，或当前对象没有状态 |

MolGR 返回非致命单项失败或可疑 fallback 时，`frame.topology_reconstruction_diagnostics`
会保留稳定的 `code`、`stage`、`backend`、`counts`、`details` 和 cause 字段。该字段是普通字典，
预热后的 frame 序列化到 loky worker 时不会丢失。

## 逐帧处理重建失败

下面两帧的坐标相同。第一帧把中性氢分子的多重度设为 2，与电子数不相容。

1. 先调用 `reconstruct_topologies_batch`，让每帧保留自己的结果。
2. 查看失败帧的 `code` 和 `stage`。即使没有分子图，仍可测量距离、键角和二面角，或导出 XYZ。

```python
from molop import AutoTextParser
from molop.io.base_models.Molecule import reconstruct_topologies_batch

frames = AutoTextParser(
    """2
charge 0 multiplicity 2
H 0 0 0
H 0 0 0.74
2
charge 0 multiplicity 1
H 0 0 0
H 0 0 0.74
""",
    parser_detection="xyz",
)
reconstruct_topologies_batch(frames)
for index, frame in enumerate(frames):
    diagnostic = frame.topology_reconstruction_diagnostics or {}
    distance = frame.geometry_analysis([0, 1])
    print(index, frame.topology_reconstruction_status, diagnostic.get("code", "-"), distance)
```

??? example "运行结果（省略日志警告，距离单位为 Å）"

    ```text
    0 failed INVALID_ELECTRONIC_TARGET 0.74
    1 succeeded - 0.74
    ```

再次访问同一帧会复用失败记录。修改坐标、电荷或多重度后，下一次请求分子图时会重新求解。
若要在遇到首个错误时停止，首次批量调用时传入 `raise_on_error=True`。MolOP 会记录出错帧并
抛出 `ReconstructionError`，尚未收到结果的帧仍可重试。

给 `frame.coords` 赋值时请使用带长度单位的有限坐标，每个原子一行。
将同一组坐标换算成其他长度单位，或写回相同的电荷、多重度及键记录，都会保留原分子图。
例如，`frame.coords = frame.coords.to("bohr")` 会保留输入文件中的手性标记。
请直接编辑 `frame.coords.m`。通过 `np.asarray` 取得的共享视图可以绕过赋值检查。

## 为什么结果需要复核

仅从几何恢复拓扑不是唯一问题。近距离接触、离子对、自由基、金属配合物和异常几何可能有
多个合理成键方案。`suspicious_fallback` 不等于无法使用，但不应无检查地进入高可信数据库。

用 `probe.compare_rmsd(reference, map=[(0, 2), (1, 1), (2, 0)])` 可以指定原子对应关系。
每对索引依次指向待测分子和参考分子，从 0 开始。设置 `ignore_H=True` 时，按去氢后的
分子图编号。多个候选映射可放入同一列表，每组映射中的原子必须一一对应。

## 指定电荷和多重度

源文件缺少可靠电荷信息时可在解析入口覆盖：

```python
batch = AutoParser(
    "radical.xyz",
    total_charge=0,
    total_multiplicity=2,
)
mol = batch[0][0].rdmol
```

这些值决定结构恢复所用的电子态。对于 SDF、MOL 和 SMILES，MolOP 从已有分子图推算电荷和多重度。
SDF 和 MOL 的计算会考虑有效的 `MolOP_COUPLED_SPIN` 记录。
`reset_atom_index()` 和 `standard_orient()` 保留原分子的电荷和多重度。
如果覆盖值与图中记录冲突，单文件和内存解析会抛出 `ParseError`。
批量处理时，可以用 `AutoParser(..., return_report=True)` 查看每个文件的失败原因。

## 导出前检查

```python
frame = batch[0][-1]
mol = frame.rdmol

if mol is not None and frame.topology_reconstruction_status != "suspicious_fallback":
    print(frame.to_canonical_SMILES())
```

??? example "输出形状（由输入决定）"

    ```text
    <canonical SMILES>
    ```

SDF、SMILES 和 CML 等图级 writer 依赖可用分子图；XYZ 和坐标模式的 Gaussian/ORCA input
可在不保留完整拓扑语义时仍导出坐标。

## 下一步

- [格式转换与导出](conversion.md)
- [SDF/MOL 格式](../reference/formats/sdf.md)
- [结构恢复 API](../reference/api/structure.md)
