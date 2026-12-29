# 结构恢复

从元素、三维坐标、电荷和多重度恢复分子键、键级、形式电荷与自由基状态。

有显式键表的 [CML](../reference/formats/cml.md)、SDF/MOL 记录和 SMILES 字符串
可以直接提供分子图。查看 `frame.topology_reconstruction_status == "provided"` 即可确认。
CML 读取器保留给出的连接关系、键级、形式电荷、氢原子数和支持的立体化学信息。
只有坐标的 CML 记录仍可能需要重建分子图。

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

解压[上手示例包](../../assets/examples/quickstart.zip)，从 `jobs/` 中选出锰配合物的 Gaussian 单点计算。
同批的 xTB 优化文件也提供了最终坐标。下面先查看两份文件的图重建状态，
再检查锰配合物的配位键。

```python
from rdkit import Chem

from molop import AutoParser

batch = AutoParser("jobs/*", n_jobs=1)
for name in ("jobs/xtb_opt.out", "jobs/mn_complex_sp.log"):
    frame = batch[name][-1]
    graph = frame.rdmol
    print(name, frame.topology_reconstruction_status, graph.GetNumAtoms() if graph else None)

frame = batch["jobs/mn_complex_sp.log"][-1]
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
    jobs/xtb_opt.out succeeded 13
    jobs/mn_complex_sp.log succeeded 32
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

    三栏采用同一组坐标和同一视角。左栏按 XYZ 中的原子逐个标出元素符号，保留全部氢。
    中栏和右栏分别画出 RDKit 和 MolGR 为这些原子确定的连接关系。

两种方法在本例中都找到 36 对相连的原子。MolGR 将 8 条 Mn-C 键表示为配位键，
并分配配体内部的键级与形式电荷。RDKit 的距离判据只确定连接关系。

## 跨晶胞成键与键级 {#periodic}

高分子体系的单个晶胞可能只包含重复单元。`frame.rdmol` 表示有限分子图，
查询相邻晶胞中的成键关系需使用 `frame.periodic_topology`。
`frame.infer_periodic_bonds()` 会用按距离推断的接触替换原有周期键表。
若还需要键级，调用 `frame.reconstruct_periodic_bonds()`。周期键表独立于 `frame.bonds`。

下面使用同一示例包中的 `extras/polyacetylene.xyz`。
重建时，MolOP 自动扩胞和封端，再把 MolGR 的成键关系和键级映射回原胞。
`inplace=False` 保持原帧不变。

```python
from molop import AutoFileParser

chain = AutoFileParser("extras/polyacetylene.xyz")[0]
result = chain.reconstruct_periodic_bonds(inplace=False)
periodic = result.require_success()
print(periodic.topology.dimensionality)
print([bond.bond_order for bond in periodic.periodic_bonds])
print(len(chain.periodic_bonds))
```

??? example "一维链"

    ```text
    1
    [1.0, 2.0, 1.0, 1.0]
    0
    ```

处理新结构时，先检查 `result.ok`，再查看 `result.issues` 和 `result.attempts`，
了解每次扩胞的结果。使用默认的 `inplace=True` 时，重建成功才会更新帧中的周期键。[周期结构与跨晶胞成键](../reference/periodic.md#polyacetylene)
介绍了晶胞偏移、收敛性检查及二维层状、三维网络示例。

## 全局配置恢复策略

`molopconfig` 中的设置会影响同一进程中的后续任务。需要更改默认值时，在解析文件和访问分子图之前设置相应属性。

| 属性 | 默认值 | 用途 |
| --- | --- | --- |
| `graph_reconstruction_backend` | `"cpp"` | 可切换为 `"python"` 后端 |
| `reconstruction_failure_policy` | `"raise"` | 设置 `"return_suspicious"` 可检查可疑候选图 |
| `make_dative_bonds` | `True` | 重建配位键 |
| `make_stereochemistry` | `True` | 推断立体化学 |
| `prewarm_topologies` | `False` | 按需在主进程预先重建分子图 |

只需要复查一份文件时，可以单独传入失败策略。下面检查 xTB 结构的恢复状态和实际使用的策略。

```python
probe = AutoFileParser(
    "jobs/xtb_opt.out", reconstruction_failure_policy="return_suspicious"
)[-1]
graph = probe.rdmol
print(probe.topology_reconstruction_status, probe.topology_reconstruction_failure_policy)
```

??? example "输出"

    ```text
    succeeded return_suspicious
    ```

MolOP 将实际使用的设置记录在帧上。不同策略的帧会分组重建。

默认策略 `"raise"` 由 MolGR 报告求解错误。访问 `frame.rdmol` 时，MolOP 会捕获该错误，
返回 `None` 并记录 `failed`。原始坐标始终保留。`"return_suspicious"` 只用于检查 MolGR
能提供的可疑候选图。电荷和多重度与电子数不相容时，两种策略都会记录 `failed`。

通过 `frame.rdmol` 检查可疑候选图。MolOP 不会从可疑图生成 SMILES、SDF、CML 或 Gaussian 连接表。

## 可选的原生并行预热

依赖分子图的操作默认采用惰性重建。MolOP 的进程并行入口使用 spawn-like `loky` worker，因此
使用分子图的 worker 可以直接生成它，不再需要单独的主进程预热步骤。需要预先填充主进程缓存的
工作流可以设置 `molopconfig.prewarm_topologies = True`。已有分子图或已经尝试过惰性重建的 frame
会跳过；backend、配位键或立体化学策略不同的 frame 会拆成配置一致的原生批次，保证 provenance 正确。

启用预热后，MolOP 可在主进程中为以下操作预先生成分子图。

- 文件和批量 `format_transform()` 导出 `sdf`、`smi`、`cml`，或用
  `add_gjf_connectivity=True` 写出 Gaussian 输入。预热在执行阶段发生，
  `check_export()` 只准备转换计划。
- 对文件或批次调用 `to_summary_df()` 汇总帧数据。
- 绘制轨迹、振动和过渡态振动动画。
- `filter_custom()` 和 `groupby()`。回调可以访问任意帧，因此系统在向 loky
  分发任务前会预热全部符合条件的帧。

过渡态前后体候选在运行时生成。推断、汇总和导出时，新启动的 loky 工作进程可以按需重建
这些临时分子图。MolGR 在通过 `fork` 创建的子进程中会拒绝原生重建。
采集源文本位置、哈希、解析来源和诊断信息时不会访问 `frame.rdmol`。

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
| `provided` | 已显式提供分子图 |
| `succeeded` | MolGR 从坐标得到正常候选 |
| `suspicious_fallback` | MolGR 返回可疑候选图，仅供复核 |
| `failed` | 未能得到 RDKit 分子，`rdmol` 为 `None` |
| `None` | 尚未触发结构访问，或当前对象没有状态 |

MolGR 返回非致命单项失败或可疑 fallback 时，`frame.topology_reconstruction_diagnostics`
会保留稳定的 `code`、`stage`、`backend`、`counts`、`details` 和 cause 字段。该字段是普通字典，
预热后的 frame 序列化到 loky worker 时不会丢失。

对于非周期的 NH₃⁺、H₂O⁺ 和 HF⁺ 二重态，若 MolGR 返回
`NO_VALID_ORGANIC_CANDIDATE`，MolOP 会在默认严格策略下检查单中心结构。
只有各氢原子均可唯一归属、键长合理，且电荷、自由基和多重度通过校验时，
才接受该分子图。成功时状态为 `succeeded`，诊断中的 `recovery` 为
`"hydride_radical_cation"`，原失败信息保存在 `molgr_failure` 中。

## 逐帧处理重建失败

xTB 结果中的中性分子具有奇数个电子，原始多重度为 2。将它的末帧导出成 XYZ，复制一份并故意把多重度改成 1。两帧的几何相同，只有第二帧的电子态正确。

1. 先调用 `reconstruct_topologies_batch`，让每帧保留自己的结果。
2. 查看失败帧的 `code` 和 `stage`。即使没有分子图，仍可测量距离、键角和二面角，或导出 XYZ。

```python
from molop import AutoTextParser
from molop.io.base_models.Molecule import reconstruct_topologies_batch

xyz = batch["jobs/xtb_opt.out"][-1].format_transform("xyz")
incorrect = xyz.replace("multiplicity 2", "multiplicity 1", 1)
frames = AutoTextParser(incorrect.rstrip() + "\n" + xyz, parser_detection="xyz")

reconstruct_topologies_batch(frames)
for index, frame in enumerate(frames):
    diagnostic = frame.topology_reconstruction_diagnostics or {}
    distance = round(frame.geometry_analysis([0, 1]), 4)
    print(index, frame.topology_reconstruction_status, diagnostic.get("code", "-"), distance)
```

??? example "运行结果（省略日志警告，距离单位为 Å）"

    ```text
    0 failed INVALID_ELECTRONIC_TARGET 1.0288
    1 succeeded - 1.0288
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
默认的 `ignore_H=False` 会保留显式氢。每对索引依次指向待测分子和参考分子，
沿用各自原分子图中从 0 开始的编号。多个候选映射可放入同一列表，每组映射都要一一对应。
只有显式设置 `ignore_H=True` 时，才使用 RDKit 的 `RemoveHs` 返回的分子图中的原子编号。

## 指定电荷和多重度

有些 XYZ 只提供元素和坐标。这里去掉上例 XYZ 注释中的电子态信息，再把 xTB 原始结果的电荷和多重度传给解析器。

```python
lines = xyz.splitlines()
lines[1] = ""
original = batch["jobs/xtb_opt.out"][-1]
job = AutoTextParser(
    "\n".join(lines) + "\n",
    parser_detection="xyz",
    total_charge=original.charge,
    total_multiplicity=original.multiplicity,
)
print(job[0].charge, job[0].multiplicity)
```

??? example "恢复的电荷和多重度"

    ```text
    0 2
    ```

这些值决定结构恢复所用的电子态。对于 SDF、MOL、SMILES 和提供了分子图的 CML，MolOP 会核对电荷和多重度是否与图一致。
SDF 和 MOL 的计算会考虑有效的 `MolOP_COUPLED_SPIN` 记录。
`reset_atom_index()` 和 `standard_orient()` 保留原分子的电荷和多重度。
如果覆盖值与图中记录冲突，单文件和内存解析会抛出 `ParseError`。
批量处理时，可以用 `AutoParser(..., return_report=True)` 查看每个文件的失败原因。

## 导出前检查

```python
frame = job[0]
mol = frame.rdmol

if mol is not None and frame.topology_reconstruction_status != "suspicious_fallback":
    print(mol.GetNumAtoms(), frame.topology_reconstruction_status)
```

??? example "原子数和重建状态"

    ```text
    13 succeeded
    ```

若只需预检而暂不重建分子图，使用 `check = frame.check_export("sdf")`。
当 MolOP 需要从单个晶胞推断有限分子图时，已有的跨晶胞键会在预检阶段触发失败。
若仅有坐标和周期晶胞，则在执行阶段搜索跨晶胞接触。
可用 `frame.format_transform(check, return_report=True)` 查看失败原因。
对于周期结构，可选用周期格式。需要保留晶胞偏移和键级时，
请[保存周期结构 JSON](../reference/periodic.md)。

## 下一步

- [取代基替换](substituent-replacement.md)
- [格式转换与导出](conversion.md)
- [SDF/MOL 格式](../reference/formats/sdf.md)
- [结构恢复 API](../reference/api/structure.md)
