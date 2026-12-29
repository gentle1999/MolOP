# API 契约

本页按调用路径整理 batch、frame 选择、格式转换、汇总和 CLI 的公开契约。解析与写出的实现规则
见[解析器契约](parser.md)和[模型与写出契约](model.md)。

## 快速索引

| 需求 | API | 结果 |
| --- | --- | --- |
| 解析单个文件 | [`AutoFileParser(...)`](#autofileparser) | file 级对象 |
| 解析已加载的文本或 bytes | [`AutoMemoryParser(...)`](#automemoryparser) | 内存 file 级对象 |
| 解析文件和 glob | [`AutoParser(...)`](#autoparser) | `FileBatchModelDisk` |
| 逐条流式解析 | [`iter_parse_outcomes(...)`](#iter_parse_outcomes) | `FileParseOutcome` 迭代器 |
| 选择 frame | [Frame 选择](#frame-selector) | 规范化后的 frame 索引 |
| 追溯一次计算 | [`file.calculation`](#calculation) | 关联原始帧的 `Calculation` 视图 |
| 检查导出 | [`check_export(...)`](#check_export) | `ExportOutcome` 或 `ExportReport` |
| 格式转换 | [`format_transform(...)`](#format_transform) | 文本、文件集合、路径映射或报告 |
| 绘制轨迹 | [`draw_animation(...)`](#draw_animation) | GIF 或动画 SVG |
| 导出 TS 前后体 | [`save_pre_post_ts(...)`](#save_pre_post_ts) | 前后体路径映射 |
| 生成表格 | [`to_summary_df(...)`](#to_summary_df) | `pandas.DataFrame` |
| 对每个文件运行函数 | [`parallel_execute(...)`](#parallel_execute) | 结果或 `None` |
| 使用命令行 | [CLI 命令参考](../../reference/cli.md) | 末端操作结果 |

## `AutoFileParser`

文件和批量示例使用 [water_mp2.out](../../../assets/examples/water_mp2.out)。
请将样例保存在当前目录，后文会用到这里创建的 `parsed_file` 和 `batch`。

```python
from molop import AutoFileParser

parsed_file = AutoFileParser("water_mp2.out")
```

`AutoFileParser` 只接受一个已存在的文件路径，会探测 reader 候选并直接返回 file 级对象。
它不会展开 glob、构造 batch parser 或调度 worker 进程，适合由调用方自行控制进程或任务模型。
默认 `parser_detection="auto"`，也可以显式传入格式 ID。文件不存在、不支持的格式、格式不匹配
和解析失败都会抛出异常。

## `AutoMemoryParser`

```python
from molop import AutoBytesParser, AutoTextParser

xyz = "3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n"
parsed_text = AutoTextParser(xyz, parser_detection="xyz")
raw_bytes = xyz.encode("utf-8")
parsed_bytes = AutoBytesParser(raw_bytes, parser_detection="xyz")
```

`AutoMemoryParser` 接受文本、类字节对象或文本流、二进制流，返回内存中的文件模型。
字符串会被当作原文，流从当前位置开始读取。使用附加文件需要磁盘输入。
`AutoTextParser` 和 `AutoBytesParser` 可以显式区分输入类型。已知格式时可指定 `parser_detection`。
默认的 `"auto"` 会尝试已注册的内存读取器及其内容探测。字节输入按 `source_encoding` 解码。
设置 `capture_source_evidence=True` 后，哈希和偏移量以源字节为准。
需要复现原始字节时，请另行保存输入。公开解析接口默认清空 `file_content` 和 `frame_content`，
传入 `release_file_content=False` 可保留解码后的文本。
默认严格解码。对仅有局部非法字节的 UTF-8 文件，可通过 `source_decode_errors="surrogateescape"`
保留原始字节及其精确偏移。提取出的文本字段用 U+FFFD 表示无法解码的字节，便于按 UTF-8
保存。Gaussian 日志解析器会先拼接跨行的归档记录，恢复被换行拆开的字符。
可以用 [water_opt_freq.log](../../../assets/examples/water_opt_freq.log) 试用该解码选项。

```python
from molop import AutoParser

batch = AutoParser(
    "water_opt_freq.log",
    parser_detection="g16log",
    source_decode_errors="surrogateescape",
)
```

## `AutoParser`

```python
from molop import AutoParser

batch = AutoParser("water_mp2.out", n_jobs=1)
```

输入可以是单个路径、`os.PathLike`，或由路径和 glob 组成的一维 iterable。MolOP 负责展开
glob，将匹配项转为绝对路径、去重，并按规范化路径排序；不保留输入分组和输入顺序。

未匹配的 glob 不产生文件；空 iterable 返回空 batch。不存在的普通路径交给 batch parser，
随后告警并跳过。嵌套 iterable 或非路径成员会抛出带输入索引的 `TypeError`。解析选项应用于
每个展开后的路径。

默认仅返回成功解析的文件。传入 `return_report=True` 后会得到 `BatchParseResult`，
其中 `batch` 包含成功项，`outcomes` 为展开去重后的每条路径各保留一条解析记录。
对于支持附加文件的格式，`sidecars=True` 会在主文件所在目录查找附加数据。
显式指定的相对路径也以主文件目录为准。见[计算视图](#calculation)。

可以从 `molop` 导入 `ParseOptions`，通过 `parse_options=ParseOptions(...)` 复用解析设置。
其中的 `total_charge`、`total_multiplicity`、`only_extract_structure`、`only_last_frame`、
`capture_source_evidence`、`source_encoding`、`release_file_content` 优先于单独传入的同名参数。
调用时指定的 `source_decode_errors`、`force_unit_transform` 等附加设置可以覆盖对象中的对应选项。
对于磁盘输入，传入 `sidecars=True` 或显式路径会替换对象中的选择，传入 `sidecars=False` 会保留原选择。

## `iter_parse_outcomes` {#iter_parse_outcomes}

```python
from molop import iter_parse_outcomes

for outcome in iter_parse_outcomes(["water_mp2.out", "missing.out"], n_jobs=1):
    print(outcome.input_index, outcome.status)
```

??? example "输出"

    ```text
    0 ok
    1 missing
    ```

每个展开后的输入路径都产生一个 `FileParseOutcome`，重复路径会产生重复结果。示例用单进程
固定输出顺序。并行执行时，结果按完成顺序返回，使用 `input_index` 可还原输入顺序。提前关闭
迭代器会回收 MolOP 创建的 worker 和结果流。设置 `fail_fast=True` 时，首个非 `ok` 结果会
抛出 `BatchParseError`，并取消剩余工作。

## `calculation`

`file.calculation.primary` 指向文件本身。`stages` 按解析器识别的阶段排列，每个阶段的
`frame_count` 是原始帧数，`frames` 只包含实际保留的帧。`input` 通过首阶段的首个保留帧提供
计算设置，`results` 指向末阶段的最后一帧。对应阶段或设置缺失时返回 `None`。
`batch.calculations` 只合并实际关联的附加文件，批量转换和索引仍以文件为单位。

`sources_for(field, frame=None)` 默认查询最终结果。指定整数可按保留帧的位置查询。
附加文件用 `provided_fields` 记录提供的字段，`merged_fields` 记录与已有数据合并的字段，
`checked_fields` 记录参与一致性检查的字段。一个字段可以既经过核对又被用于结果。
来源反映解析时的选择，后续手动编辑不会重新计算来源。

## Frame 选择 {#frame-selector}

Python 转换和汇总 API 使用同一种选择器：`int | Sequence[int] | "all"`。

| 值 | 含义 |
| --- | --- |
| `-1` | 最后一个 frame；负整数从末尾计数。 |
| `0`、`[0, 2]` | 单个 frame 或显式 frame 列表。 |
| `"all"` | 全部 frame。 |

索引对应**实际保留的帧**。例如，`only_last_frame=True` 只保留末帧，它在当前文件模型中的
位置为 `0`。要查询原始位置，解析时启用 `capture_source_evidence=True`，再读取 `file_frame_index`。
选择器保留指定顺序和重复索引，不接受布尔掩码和 `slice`。异常处理见[错误与边界](#errors-and-boundaries)。

## `check_export`

帧和文件返回 `ExportOutcome`，批量返回 `ExportReport`。预检报告中的 `value` 为 `None`，
批量报告的 `outputs` 为 `{}`。同一对象可以把原始报告当作转换计划，传给 `format_transform(check)`。

| 阶段 | 调用 | 成功时的状态 | 这一步做什么 |
| --- | --- | --- | --- |
| 预检 | `check_export("cube", **options)` | `ready` | 选择写出方式，校验所需字段、参数、形状、单位和网格上限。按需检查输出路径。 |
| 生成 | `format_transform(check, return_report=True)` | `rendered` | 首次执行时计算并渲染。报告可包含新的警告，例如 SMILES 读回后自旋多重度变化。 |
| 写盘 | `format_transform(check, write_to_disk=True, return_report=True)` | `written` | 生成内容或复用仍然有效的结果。确认目标仍允许写入后再发布文件。 |

任何阶段都可能返回 `failed`。`ready` 只表示预检通过。MolGR 能否成图、周期性接触是否跨胞、
波函数采样是否溢出等需要实际计算才能判断。`missing` 列出缺少的数据，
`failure` 包含错误代码、原因和可用的处理建议。见[分步写盘示例](../../guides/conversion.md#reuse)。

- 预检时指定帧、合并方式、格式参数和目标路径。执行时只传原始报告和关键字参数
  `write_to_disk`、`return_report`。批量可另传 `n_jobs` 覆盖预检时的设置。预检在当前进程完成。
- 计划按写出器声明跟踪写出、校验和诊断用到的字段。传参已完全替代的字段只有在仍影响校验
  或提示时才参与检查。复用时会重新判断可用的数据来源，能发现缺项补齐、优先级更高的表示出现
  或写出方式切换。只用于提示信息丢失的字段通常只需比较有无。见[修改数据后复用计划](../../guides/conversion.md#refresh)。
- 可选的仅限关键字参数 `strict: bool = False` 决定如何检查这些字段。默认比较版本、对象身份、
  形状、单位和已存值。直接修改 MolOP 的坐标、晶胞、轨道系数或网格数组会更新版本。
  无版本号的小数组也会检查内容。默认模式不会为比较版本而扫描整个大数组。
- `strict=True` 还会在创建和复用计划时分块计算所选数组的内容指纹。读取量与这些数组的大小成正比，
  无需复制整个数组。通过 `np.asarray`、共享缓冲区或外部程序写入时，建议启用此选项。
  显式提供的 RDKit 和 Open Babel 分子图也会逐项检查原子、键和坐标。
- 计划记录预检时选定的绝对帧索引。批量和多帧写出只重新预检有变化的选中帧，
  重新组合文件时仍会检查跨帧约束。原地修改共享参数，如 `grid` 或 `incar`，会使使用它的记录都失效。
  共享参数也可以只跟踪部分字段。例如写出 KPOINTS 时指定了 `title`，修改
  `kpoints` 字典中被覆盖的 `title` 不会触发预检。
  修改帧选择、目标路径或传入另一组参数时，需要新建计划。
- 旧插件未声明字段或诊断依赖时，MolOP 会保守检查已存数据。动态属性或外部状态发生变化时，
  由提供方更新 `__molop_revision__` 或 `revision`，或重新调用 `check_export`。
- 计划会缓存结果或失败诊断。检测到修改后，MolOP 会清除失效的缓存，在下次执行前自动重新预检。
  如果预检在生成警告前就因缺项失败，只改变警告的字段不会触发重检。补齐缺项后，
  新报告会反映这段时间内其他选中帧的警告变化。
  初次报告的 `ok` 和 `status` 保持不变，最新结果见 `format_transform(check, return_report=True)`。
  修复缺失字段后可复用原计划。输入未变时，如需重试计算，请新建计划。
- 计划借用源帧数据，并在首次执行后继续持有显式传入的可变参数，供重新预检使用。
  请在两次调用之间修改输入，避免在预检或渲染期间并发写入。用完后释放原报告即可释放计划和缓存。
  `to_dict()`、复制或序列化得到的报告只保留元数据。
- 要写盘，请在预检时传入 `file_path`、`output_dir` 或 `write_to_disk=True`。
  `check_export` 的 `write_to_disk` 默认为 `None`，指定目标路径就会检查。显式传 `False` 会关闭路径检查。
  相对路径以预检时的工作目录为准，也可以规划尚未创建的目录。即使预检指定了路径，
  执行仍默认只在内存中生成内容。执行时传 `write_to_disk=True` 才会写盘。发布前会再次核对目标、权限和输入文件冲突。
  目标发生变化后，包括成功写盘后，需重新预检才能再次写盘。
- 批量复用须传回整个 `ExportReport`，并保持输入路径及其顺序不变。`outcomes` 按输入顺序排列，
  `succeeded` 和 `failures` 可分别筛选。某个文件转换失败时仍可写出其他成功项，路径冲突会阻止整批写盘。
  若希望全批生成成功才写盘，请先在内存中执行，再判断执行报告的 `ok`。命令行 `--check` 只汇总诊断。

`outcome.writer_modes` 按所选帧首次使用的顺序列出写出方式，重复方式只出现一次。
`outcome.writer_requirements` 以相同顺序提供对应的 `WriterMode` 声明。若在选择写出方式之前
就失败，或插件未声明要求，这两项可以为空。`to_dict()` 保留方式名，省略完整声明。

如果只想查询目标格式，无需加载源文件。调用 `molop.io.codec_registry.get_writer_requirements("cube")`
即可获取该写出器的全部方式。默认查询文件接口，传 `domain="frame"` 查询单帧接口。
各方式的 `required`、`optional` 和 `allowed_args` 对应[转换矩阵](../../reference/conversion_matrix.md)
中的必需信息、可选信息和允许传入的格式参数。

## `format_transform`

帧、文件和批量对象都可以直接调用 `format_transform("xyz")`。每次按格式名调用都会用当前数据
运行一次与 `check_export` 相同的写出器预检，随后执行通过预检的转换。传入 `format_transform(check)`
会检查计划是否仍然有效，复用未发生变化的部分。`return_report` 只控制返回内容和诊断方式。

=== "Python"

    ```python
    rendered = batch.format_transform(
        "xyz",
        frame=-1,
        embed_in_one_file=True,
        write_to_disk=False,
        n_jobs=1,
    )
    print(type(rendered).__name__, len(rendered))
    ```

=== "CLI"

    ```bash
    molop -q parse "water_mp2.out" \
      format-transform --format xyz --frame -1 --no-write
    ```

??? example "返回形状"

    ```text
    dict 1
    ```

    对单个输入文件，Python 调用返回包含源路径和渲染文本的 `dict`。CLI 在终端输出源路径和
    渲染文本，不创建 `.xyz` 文件。需要处理 glob 时，把示例路径替换为 `results/*.out`。

| 参数 | 适用层级 | 默认值 | 契约 |
| --- | --- | --- | --- |
| `format` | frame、file、batch | 必填 | 已注册的写出格式名，或同一对象的 `check_export` 返回值。 |
| `frame` | file、batch | `-1` | `int`、整数序列或 `"all"`。 |
| `embed_in_one_file` | file、batch | `True` | writer 支持时，将所选 frame 合并到一个输出。 |
| `write_to_disk` | frame、file、batch | `False` | 写入文件；未提供路径时，磁盘对象使用由源文件推导的路径。 |
| `file_path` / `output_dir` | frame/file / batch | `None` | 内存对象写盘须提供 `file_path`。按格式名直接批量写盘时，除目录格式外，`output_dir` 须已存在。复用预检计划时可在执行阶段创建目录。 |
| `n_jobs` | batch | `-1` | 批量执行时的并行任务数。预检时传入的设置会随转换计划保存。 |
| `return_report` | frame、file、batch | `False` | 设为 `True` 时，返回与 `check_export` 相同类型的报告，成功时还保留写出内容。 |
| `**kwargs` | frame、file、batch | - | writer 专用选项，例如 Gaussian route 或 link-0 参数。 |

单文件格式每条结果返回 `str`。目录格式（如 [`vaspinp`](../../reference/formats/vaspinp.md)）每条结果返回
`FileBundle`，可按文件名读取 `str` 或 `bytes`。拆帧时返回列表。批量转换以源文件绝对路径为键。
默认情况下，单帧和文件会抛出转换异常，批量转换会记录单个文件的错误并为它返回空字符串或空列表。
目标路径冲突等影响整批的错误可能在处理第一个文件前就抛出。
使用 `return_report=True` 时，按文件记录失败原因。可通过 `outcome.value` 或 `report.outputs` 获取成功的转换结果。

writer domain、frame 组合和格式专用行为见[转换行为](../../reference/behavior/transforms.md)。

## `draw_animation`

```python
animation = parsed_file.draw_animation(
    image_format="gif",
    file_path="trajectory.gif",
    duration=120,
)
```

`draw_animation` 会渲染所有能够得到 RDKit 分子图的 frame；无法绘制的 frame 会被跳过。默认
legend 保留 frame ID，并在可用时加入 TS 标记和总能量。`image_format` 支持 `"gif"` 与
`"svg"`。`duration` 使用正整数毫秒，也可以按原始 frame 提供序列。SVG 保留毫秒值。
GIF 向下取整到 10 毫秒的倍数，最短为 10 毫秒，单帧最大为 655350 毫秒。
编码器合并连续相同画面时，合并后的时长也受此上限约束。发生跳帧时，
`duration`、`legends` 和 highlight 列表等按 frame 对齐的序列会同步过滤。

## `save_pre_post_ts`

本节使用[过渡态日志](../../../assets/examples/ts_endpoint_additional_sampling.log)。
前面的水分子单点计算没有可导出的过渡态。

```python
from molop import AutoParser

ts = AutoParser("ts_endpoint_additional_sampling.log", n_jobs=1)
file_exports = ts[0].save_pre_post_ts("ts-endpoints", format="sdf")
batch_exports = ts.save_pre_post_ts("ts-endpoints-batch", format="sdf", n_jobs=2)
print(list(file_exports))
```

??? example "已导出的帧号"

    ```text
    [12]
    ```

文件级返回 `{frame_id: (pre_path, post_path)}`；batch 级返回值再增加源文件路径这一层。混合
batch 中不支持该操作的文件会记录 warning 并跳过。唯一 source stem 保持原名；重复 stem 会追加
稳定的源路径摘要，避免覆盖其他文件的结果。导出的前后体是基于几何的候选，不是优化后的真实
反应物或产物。前后体推断默认在每个振动方向上采样 `steps=8` 个振幅，范围为
`min_ratio=0.6` 至 `max_ratio=1.4`；每侧选择出现频次最高的拓扑，再将碎片数更多的候选
判为前体。`sampling_method` 默认为 `"harmonic_potential"`，对振幅平方等距采样，从而在
简谐近似下使势能（虚频模式取势能降低量的绝对值）等距。设为 `"amplitude"` 可恢复按振幅线性等距采样。
该参数同样适用于 `additional_pre_post_ts`、`to_diff_rdmol` 和
`save_pre_post_ts`。

标准前后体结果不会被额外采样替代。保留标准前后体的三维构象后，可调用
`additional_pre_post_ts(pre, post)` 生成额外采样的一对表示；成键或断键相关原子固定在原前后体坐标，
其余原子沿虚频振动模式重新扫描。如果不存在键变化，则直接返回传入的前后体。

## `to_summary_df`

```python
summary = batch.to_summary_df(
    mode="frame",
    frame=-1,
    brief=False,
    flatten_columns=True,
    on_missing_frame="skip",
)
print(summary.shape)
```

??? example "输出"

    ```text
    (1, 23)
    ```

| 参数 | 默认值 | 契约 |
| --- | --- | --- |
| `mode` | `"frame"` | 汇总所选 frame；使用 `"file"` 时每个文件一行。 |
| `frame` | `-1` | frame 选择器；仅在 frame 模式使用。 |
| `brief` | `True` | `True` 使用紧凑字段；`False` 请求展开后的结果字段。 |
| `flatten_columns` | `False` | 将三级列索引转换为 `Energy.total_energy.hartree` 等名称。 |
| `on_missing_frame` | `"skip"` | 丢弃缺失 frame，或用 `"error"` 抛出 `IndexError`。 |
| `n_jobs` | `-1` | 批量汇总使用的进程数，受 CPU 配置上限和任务数限制。 |
| `**kwargs` | - | 转发给 `to_summary_series` 的其他选项。 |

返回 `pandas.DataFrame`；没有可选行时返回空 DataFrame。[批量汇总指南](../../guides/batch.md)
和[批量汇总 Notebook](../../examples/02-batch-summary-filter-select.ipynb) 展示共享样例的
完整表格及其全部生成列。

## `parallel_execute`

```python
def describe(parsed_file):
    return parsed_file.filename, parsed_file.detected_format_id

rows = batch.parallel_execute(
    describe,
    n_jobs=1,
    return_results=True,
)
print(list(rows))
```

??? example "输出形状"

    ```text
    [('water_mp2.out', 'orcaout')]
    ```

MolOP 对 batch 中每个文件调用一次 `func(diskfile, *args, **kwargs)`。`n_jobs` 控制执行并行
度，`desc` 设置进度说明，`return_as` 接受 Joblib 的 `"list"`、`"generator"` 和
`"generator_unordered"`。默认的 `return_results=None` 会将只含 `None` 的非空结果列表转为 `None`。
设为 `True` 保留全部结果，设为 `False` 则完成所有任务后返回 `None`。
回调函数或 Joblib 抛出的异常会传递给调用方。

`_diskfiles_snapshot` 是 MolOP 内部操作用于保持结果对齐的参数，普通应用代码不应使用。

## CLI 与序列化

- [CLI 命令参考](../../reference/cli.md)说明解析、筛选、汇总和转换的命令链。
- [来源证据与序列化](../../reference/behavior/serialization.md)说明如何把文件级 metadata 与 frame 记录导出给
  数据库或审计系统。

## 错误与边界 {#errors-and-boundaries}

| 情况 | 行为 |
| --- | --- |
| 输入或解析器不支持 | 单源解析接口抛出异常。`AutoParser` 跳过失败文件，`return_report=True` 时保留诊断信息。 |
| 帧选择器非法 | 非法字符串抛出 `ValueError`，序列成员非整数抛出 `TypeError`。导出报告可以把这些错误记录为失败项。 |
| 汇总时缺少指定帧 | 默认跳过。`on_missing_frame="error"` 会抛出 `IndexError`。 |
| 写出器不支持或校验失败 | 单文件和单帧转换默认抛出异常。设置 `return_report=True` 可查看失败记录。 |
| 批量转换时某个文件失败 | 默认记录警告，并为该文件返回空字符串或空列表。设置 `return_report=True` 后可查看 `report.failures`。 |

## 相关页面

- [解析文件](../../guides/parsing.md)
- [批量汇总](../../guides/batch.md)
- [转换行为](../../reference/behavior/transforms.md)
- [来源证据与序列化](../../reference/behavior/serialization.md)
- [格式支持](../../reference/format_support.md)
- [解析器契约](parser.md)
- [模型与写出契约](model.md)
