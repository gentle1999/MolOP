# Source evidence 与序列化

把 MolOP 的文件级 metadata、frame 结果和 source evidence 导出给数据库或审计系统。普通分析使用
`AutoParser`、`to_summary_df` 或 frame 字段；需要跨系统保存解析事实时再使用本页接口。

## 导出 payload

```python
from molop import AutoParser

batch = AutoParser(
    "water_mp2.out",
    capture_source_evidence=True,
    release_file_content=True,
    n_jobs=1,
)
chem_file = batch[0]
file_payload = chem_file.to_unitless_dump_with_unit_keys(exclude_none=True)
frame_payloads = [
    frame.to_unitless_dump_with_unit_keys(exclude_none=True)
    for frame in chem_file
]

print(file_payload["schema_version"], file_payload["source_format"])
print(len(frame_payloads), frame_payloads[0]["file_frame_index"])
```

??? example "真实输出"

    ```text
    molop-calculation-export-v1 orcaout
    1 0
    ```

文件 payload 和 frame payload 分开保存。文件 payload 负责来源与文件级 metadata；frame payload
负责坐标、拓扑、科学结果和 frame 级 source locator。

`topology_v3000_molblock` 用 V3000 键型 4 表示芳香键，键型 9 表示有方向的配位键。
四面体和双键立体化学采用标准 CTAB 表示。方平面、三角双锥和八面体中心的构型另存于该原子的
`MolOP_COORDINATION_STEREO` DAT 数据组。字段先给出 SP、TB 或 OH 排列编号，再按参考顺序列出从 1
开始的配体原子编号。例如，`SP3 1 3 4 5` 表示相对于这四个配体的第 3 种方平面排列。
读取端可以从数据组取出该值。

## 数值与单位

frame payload 在容器内部保留带单位的键，例如坐标 `coords (angstrom)`。汇总表将容器、字段和单位
拼成列名。用同一个 frame 读取两种表示中的能量：

```python
energy = frame_payloads[-1]["energies"]["total_energy (hartree)"]
summary = batch.to_summary_df(frame=-1, brief=False, flatten_columns=True)
print(energy, summary.loc[0, "Energy.total_energy.hartree"])
```

??? example "输出"

    ```text
    -74.999374598107 -74.999374598107
    ```

数组默认导出为列表，需要 NumPy 数组时传入 `array_mode="ndarray"`。
列表或元组中的物理量会统一换算为首个非空值的单位。例如，`[1 nm, 2 Å, None]`
导出为 `[1, 0.2, None]`，键名以 `(nanometer)` 结尾。单位不兼容、物理量与无单位数值混用，
或导出后出现重名键时，接口会抛出 `ValueError`。

Gaussian 用星号（`***`）标示超出打印范围的转动常数。模型中该项保留正无穷，
去单位导出时，列表中该项为 `null`，NumPy 数组中为 `NaN`，其余轴的数值保持不变。

只需要电荷和坐标时，使用 `frame.to_unitless_dump_with_unit_keys(include={"charge", "coords"})`
可以避免触发拓扑重建。选择 `bonds` 时，MolOP 会按需恢复分子图。

如果要在 Python 中用 `type(frame).model_validate(...)` 重新构造模型，先调用
`frame.model_dump(round_trip=True)`。导出的字段保留单位、数值缺失标记和溢出标记。
加上 `exclude_defaults=True` 可以省略与默认值相同的字段，包括空数组。
回读时需要用类型标签区分 Gaussian 的附加输入段，因此这些标签仍会保留。

如果帧已有可信分子图，且图中的原子顺序与来源一致，导出结果还包含
`topology_v3000_molblock`。回读时，MolOP 用它恢复同位素和立体化学信息。
这个操作不会触发拓扑重建。私有缓存和 SMILES 等其他计算属性不会导出。
传入 `exclude_computed_fields=True` 可省略 V3000 字段，此时仅凭键表可能无法恢复完整分子图。

| 对象 | 用途 | 稳定字段 |
| --- | --- | --- |
| 文件 payload | 文件 identity、来源、parser provenance | `schema_version`、`source_format`、`parser_provenance` |
| frame payload | 结构和计算结果 | `file_frame_index`、`source_span`、`parse_presence` |
| source evidence | 回溯原文位置和摘要 | `source_segments`、`source_block_sha256` |

## 索引与边界

- 用 `file_frame_index` 表示源文件中的稳定 frame 顺序。
- `frame_id` 属于当前保留的 frame 集合；筛选或重排后不应作为全局 identity。
- `capture_source_evidence=True` 才会请求额外的 source locator 和 parser provenance。
- 捕获 source evidence 不会读取 `frame.rdmol`，也不会重建分子图；拓扑保持惰性，直到分子图相关操作
  显式请求时才会重建。
- MolOP 提供解析事实，不负责数据库 identity、payload 校验、数组编码、artifact 校验或 admission/QC。

详细的 source span 和 parser lifecycle 规则见[完整 Parser 契约](../../developer/contracts/parser.md)。

## 相关页面

- [API 契约](../../developer/contracts/api.md)
- [按科学性质查找字段](../model_fields.md)
- [格式支持概览](../format_support.md)
