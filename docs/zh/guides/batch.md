# 批量汇总

解压[上手示例包](../../assets/examples/quickstart.zip)，在包含 `jobs/` 的目录启动 Python。
先把 8 份文件的末帧写入 CSV，再比较不同的帧选择方式。

## 生成完整的末帧表

```python
from molop import AutoParser

batch = AutoParser("jobs/*", n_jobs=1)
summary = batch.to_summary_df(
    frame=-1, brief=False, flatten_columns=True, n_jobs=1
)
summary.to_csv("batch-final.csv", index=False)
print(summary.shape)
```

??? example "行数和列数"

    ```text
    (8, 70)
    ```

`batch-final.csv` 每个文件占一行，包含这批结果中出现的全部字段。单个文件缺少的结果留空。
可在[解析报告](parsing.md#outcomes)中查看没能进入批次的文件。

## 批处理并行 {#parallel}

解析和批处理默认使用 `n_jobs=-1` 自动分配进程。下面把并行上限设为 2。

```python
normal = batch.filter_state("normal", n_jobs=2)
normal_rows = normal.to_summary_df(
    frame=-1, brief=False, flatten_columns=True, n_jobs=2
)
normal_rows.to_csv("normal.csv", index=False)
print(len(batch), len(normal_rows))
```

??? example "原始文件数和正常结束的文件数"

    ```text
    8 7
    ```

自动并行（`n_jobs <= 0`）按本次处理的文件数决定并行度。只有一个文件时，筛选、汇总和
转换都在当前进程中执行，包括自定义回调。即使该文件有多帧，文件级任务也只有一个。
拓扑预热按帧分配工作，仍可并行处理多帧。

文件解析和普通批处理的进程数上限为 `effective_max_jobs`。逐帧汇总、依赖分子图的格式转换、
TS 端点导出、`groupby` 和 `filter_custom` 还受 MolGR 上限
`max(1, floor(2 * available_cpu_count / 3))` 限制。显式传入的正数也受对应上限约束。
排查解析器或原生库问题时可使用 `n_jobs=1`。CLI 的解析和后续操作分别默认为 `-1`。

[按帧筛选](filtering.md#ts-frames)时，`filter_state(..., mode="frame")` 按文件分配任务。
并行时各线程共享原数据，返回的列表保留原帧引用，省去了在进程间传输坐标和网格的开销。

`filter_value` 将末帧的电荷或多重度与有限数值比较。
`batch.filter_value("charge", "0")` 与 `batch.filter_value("charge", 0)` 选出的文件相同。
按 `format` 筛选时，使用包含开头点号的扩展名字符串，例如 `.log`。

需要对每个文件执行自定义操作时，使用 `parallel_execute` 并显式返回结果：

```python
def file_format(job):
    return job.filename, job.detected_format_id

rows = batch.parallel_execute(file_format, n_jobs=2, return_results=True)
for name, fmt in rows:
    print(name, fmt)
```

对随文档提供的样例，结果为：

??? example "输出"

    ```text
    OUTCAR vaspout
    cp2k_water.out cp2kout
    cu_ts.log g16log
    mn_complex_sp.log g16log
    psi4_water.out psi4out
    pyscf_water.out pyscfout
    water_mp2.out orcaout
    xtb_opt.out xtbout
    ```

## 完整表格输出

[Notebook 02](../examples/02-batch-summary-filter-select.ipynb) 读取同一批文件，
用 `display(summary)` 展示全部 70 列。Notebook 的表格和 CSV 用文件名标识来源。
本页 Python 示例写出的 `batch-final.csv` 保留完整路径。

<!-- notebook-output: examples/02-batch-summary-filter-select.ipynb#batch-summary -->

## 最后一帧与全部 frame

```python
final_rows = batch.to_summary_df(frame=-1, n_jobs=1)
all_rows = batch.to_summary_df(frame="all", n_jobs=1)
selected_rows = batch.to_summary_df(frame=[0, -1], n_jobs=1)
print(final_rows.shape, all_rows.shape, selected_rows.shape)
```

??? example "输出"

    ```text
    (8, 24) (32, 24) (16, 24)
    ```

`on_missing_frame="skip"` 默认跳过不存在的索引。逐帧汇总只将选中的帧发给工作进程，
没有匹配帧的文件会跳过。汇总保留选择顺序和重复项，因此 `[0, -1]` 会为单帧文件返回两行。
需要在缺少帧时报错时，使用 `on_missing_frame="error"`。

## 简要与完整字段

```python
brief = batch.to_summary_df(brief=True, flatten_columns=True, n_jobs=1)
print(brief.shape, summary.shape)
print("Energy.total_energy.hartree" in summary.columns)
```

??? example "简要表与完整表的形状，以及完整表是否包含总能量列"

    ```text
    (8, 24) (8, 70)
    True
    ```

完整摘要按实际存在结果增加 `Energy.*`、`Thermal.*`、`Vibration.*` 等列。
启用 `capture_source_evidence=True` 时，`Energy.observations` 列会保留能量来源记录。
每条记录用 `value (hartree)` 表示数值和单位，可直接用 `to_json(orient="records")` 导出。

## 扁平列与 MultiIndex

```python
flat = batch.to_summary_df(flatten_columns=True, n_jobs=1)
print(flat["General.Charge"].tolist())

multi = batch.to_summary_df(flatten_columns=False, n_jobs=1)
print(multi[("General", "Charge", "")].tolist())
```

??? example "输出"

    ```text
    [0, 0, 0, 1, 0, 0, 0, 0]
    [0, 0, 0, 1, 0, 0, 0, 0]
    ```

CSV/JSON 和普通分析脚本优先使用扁平列；需要明确分组、字段和单位三层语义时保留 MultiIndex。

## 分组、抽样与预览

这些操作仍然返回或使用 batch，适合在正式导出前检查数据：

```python
from xml.etree import ElementTree

groups = batch.groupby(lambda job: job.detected_format_id, n_jobs=1)
print(len(groups), groups["g16log"].file_names)
sample = batch.sample(n=2, seed=1)
print(sample.file_names)
grid = groups["g16log"].draw_grid_image(useSVG=True, n_jobs=1)
print(type(grid).__name__, ElementTree.fromstring(grid).tag.rsplit("}", 1)[-1])
```

对随文档提供的样例，文本输出为：

??? example "输出"

    ```text
    7 ['cu_ts.log', 'mn_complex_sp.log']
    ['cu_ts.log', 'psi4_water.out']
    str svg
    ```

`useSVG=True` 时默认返回 SVG 字符串。上例读取 XML 根元素，兼容有无 XML 声明的输出。
`useSVG=False` 时默认返回栅格图像对象。在 IPython 中，标准 RDKit 绘制器也按
`maxMols` 选择文件，不受笔记本默认预览 50 个分子的限制。
对应的命令行操作是 `draw-grid-image --out structures.svg` 和 `draw-grid-image --out structures.png`。
两种绘制器都可以通过 `filename` 保存图片，默认按扩展名选择格式。显式指定的
`useSVG` 必须与扩展名一致。绘制栅格图时，`return_image=False` 返回 PNG 字节，
即使保存的文件是 JPEG。即使只预览前几项，也不能覆盖该批次中的输入文件或其链接。
网格图和命令行汇总表都在编码成功后才替换目标文件。

`copy_to()` 和 `move_to()` 只把路径传给工作进程。复制文件或跨文件系统移动时，
每个文件复制成功后才写入目标位置。写出前会检查新建父目录后是否覆盖输入文件，
包括路径中含有 `..`、软链接或硬链接的情况。
切片、抽样、筛选、分组和 `copy.copy(batch)` 都保留自定义别名。
各批次的键可以独立修改，文件对象仍然共享。
用 `batch.update(other_batch)` 按键合并条目时，同名键的值会更新。
用 `left + right` 按文件路径合并时，每条路径只保留首次出现的条目。
若不同文件的别名相同，或某个别名占用了另一文件的路径，冲突的别名改用文件路径。
调用 `move_to()` 后，所有共享这些对象的批次都会更新成功移动的路径键，
保留自定义别名。移动失败的文件仍可通过原路径访问。

`move_to()` 会调整相对软链接，使它仍指向同一文件。要一起移动链接和目标文件，
请同时选中两者。只要该组有一个目标名称已被占用，整组都会留在原处。
其他文件仍可移动，请逐项检查返回结果中是否有异常。
未选中的软链接不会更新，单独移动它的目标文件可能使链接失效。

目录软链接后面带 `..` 时，路径按本机文件系统的规则解析。
在 POSIX 系统中，`link/../file.xyz` 指向链接目标目录的上一级中的文件。
Windows 通常在跟随软链接前先处理 `..`。跨平台使用同一批次时，建议直接写明目标目录。

MolOP 默认使用 `rdkit-dof`。调用 `draw_grid_image()` 时传入 `render_mode="publication"`
和 `hydrogen_mode="compact"`，可以缩小这张图中显式氢的标签。所有显式氢都保留，默认配置不变。
网格图使用各文件末帧的 RDKit 分子图，保留原有构象和原子顺序。
请按批次顺序提供 `legends`、`highlightAtomLists` 和 `highlightBondLists`。
MolOP 先按 `maxMols` 限制文件数，再跳过没有可用分子图的文件及其图例和高亮。
原子和键的编号取自分子图，包含显式氢原子。
将 `molopconfig.use_dof_effect_drawer` 设为 `False` 可改用标准 RDKit 绘制器绘制网格图。
若要同时切换 IPython 中 RDKit 分子的显示方式，调用 `molopconfig.set_dof_effect_drawer(False)`。

## 导出 JSON

```python
summary.to_json("summary.json", orient="records", indent=2)
print("summary.json")
```

??? example "生成文件"

    ```text
    summary.json
    ```

## 大批量建议

- 先用 5-20 个代表性文件和 `n_jobs=1` 检查字段。
- 确认格式后再提高 `n_jobs`；机械硬盘或超大文件不一定随进程数线性加速。
- 只要最终结果时使用 `only_last_frame=True`，但不要用于优化轨迹分析。
- 调用 `AutoParser` 时设置 `return_report=True`，可[查询解析失败的输入](parsing.md#outcomes)。
- 对不同理论水平分组后再比较 `total_energy`。

## CLI 等价操作

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  to-summary-df --full --flatten-columns --out cli-batch-final.csv
```

??? example "生成文件"

    ```text
    cli-batch-final.csv
    ```

## 下一步

- [过滤与选择](filtering.md)
- [导出能量和热化学 CSV](../tutorials/energy-csv.md)
- [按科学性质查找字段](../reference/model_fields.md)
- [CLI 常用任务](cli-recipes.md)
