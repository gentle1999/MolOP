# 模型与写出契约

**文件模型和帧模型负责存储数据，也负责目标格式的写出。**
读取时，[解析器](parser.md)提供字段。写出时，目标模型从源帧和调用参数中取得所需数据。
例如，把 XYZ 帧写成 CP2K 输入时，帧提供原子和坐标，调用方可以补充计算设置。
判断能否写出时只检查这些输入，源文件的扩展名和类型不参与判断。

## 标准格式的四个模块 { #format_layout }

| 层级 | model 保存数据并实现写出 | parser 实现读取 |
| --- | --- | --- |
| 单帧 | [`frame_model`](#frame_model)<br>`frame_models/*FileFrame.py` | [`frame_parser`](parser.md#frame_parser)<br>`frame_parsers/*FileFrameParser.py` |
| 文件 | [`file_model`](#file_model)<br>`models/*File.py` | [`file_parser`](parser.md#file_parser)<br>`parsers/*FileParser.py` |

## 选择数据容器

文件模型是可重复遍历的帧序列。`BaseChemFile` 管理 `frames`、索引、追加和文件级元数据。
`BaseChemFileFrame` 管理 `frame_id`、`prev` 和 `next`。把每个构型或作业独有的字段放在帧上，
把整个文件共享的字段放在文件模型上。

| 存储内容 | 文件基类 | 帧基类 |
| --- | --- | --- |
| 控制参数，如 INCAR 和 KPOINTS | `BaseChemFile` | `BaseChemFileFrame` |
| 元素、坐标和电子态 | `BaseCoordsFile` | `BaseCoordsFrame` |
| 计算任务与资源设置 | `BaseQMInputFile` | `BaseQMInputFrame` |
| 能量、振动等计算结果 | `BaseCalcFile` | `BaseCalcFrame` |

磁盘类使用 `DiskStorageMixin`，内存类使用 `MemoryStorageMixin`，两者共享字段与校验逻辑。
解析器负责提取数据，模型验证器负责单位换算、字段规范化和派生属性。
公开解析接口默认清空 `file_content` 和 `frame_content`。传入 `release_file_content=False`
可保留解码后的文本。调用 `release_file_content()` 后，结构化字段仍应可用。
只读格式也需要文件与帧模型。只写格式可以复用已有模型，省去两层解析器。

## 在 model 中实现 writer

以下两段代码来自可运行的 [MYFMT 示例包](../extensions/plugins.md#format_layout)。
同一包中的[帧解析器](parser.md#frame_parser)和[文件解析器](parser.md#file_parser)负责把文本读回这两个模型。

- 在帧类上声明 `writer_requirements` 和 `export_profile`。预检、转换能力矩阵和输入跟踪共用 `WriterMode` 声明。`ExportProfile` 定义提示规则和更新提示所需的额外依赖。
- 预检时按参数选择字段，检查必需数据。缺少数据时抛出 `MissingExportData`，说明缺少哪些字段、可以怎样补齐。
- 返回 `WriterPlan(render)`，让 `render` 在执行时计算和生成文本。大数组保留引用，分块校验。
- 文件容器处理共享段、记录顺序和拆分规则。通用适配器提供 `prepare` 和 `write`，并处理文件与单帧两个入口。
- 用帧容器的 `_render` 签名和文档字符串说明可用参数和返回类型。类型生成脚本会读取它们。

### 帧模型 `frame_model` { #frame_model }

`frame_models/MyFmtFileFrame.py` 继承 `BaseCoordsFrame` 的原子和坐标字段。
`_plan_export` 接受任意来源的帧。它先检查缺项、单位、形状和原子数，再返回延迟执行的计划。
`render` 在实际写出时才生成坐标行。`_render` 复用相同的计划逻辑，供直接渲染模型时调用。
两个声明常量的实现见[输入要求与信息损失](../extensions/plugins.md#writer)。

```python
--8<-- "docs/assets/examples/molop-myfmt/src/molop_myfmt/frame_models/MyFmtFileFrame.py"
```

### 文件模型 `file_model` { #file_model }

`models/MyFmtFile.py` 声明帧的类型和分隔符，在模块末尾注册 writer。
示例的各帧相互独立，通用文件适配器按选择顺序执行帧计划。`embed_in_one_file=True`
时按 `file_frame_separator` 拼接文本，设为 `False` 时逐帧返回。
如果多帧共用文件头或计算参数，文件模型还要检查这些字段能否合并。

```python
--8<-- "docs/assets/examples/molop-myfmt/src/molop_myfmt/models/MyFmtFile.py"
```

## 多帧如何组成文件

| 文档结构 | 文件容器负责的工作 | 参考实现 |
| --- | --- | --- |
| 独立帧按分隔符连接 | 通过 `FileMixin.file_frame_separator` 定义分隔符。 | `coords/models/XYZFile.py` |
| 每份文档只容纳一帧 | 继承 `SingleRecordFileMixin`，指定 `_frame_type`，由 `SingleRecordFrameMixin` 绑定单帧参数。 | `vasp/input/models/INCARFile.py` |
| 多帧共享头部或区块 | 继承 `PlannedFileMixin`，用 `_plan_export` 检查共享字段并按索引组装。 | `cp2k/input/models/CP2KInpFile.py` |
| 需要投影到目标输入模型的作业 | 用 `_prepare_record_export` 复用单帧准备结果并组装文件。 | `psi4/input/models/Psi4InpFile.py` |

## 预检与渲染

`check_export` 只准备计划。写出格式声明的字段既决定能否写出，也决定诊断信息和计划何时失效。
可选字段缺失时，仍应按所选方式写出。调用参数可以补齐的字段应在合并参数之后再检查。
对于 MYFMT，文件适配器从文件模型取得分隔符，并对选中的帧调用帧模型。

```mermaid
sequenceDiagram
    participant IO as MolOP
    participant FM as file_model
    participant M as frame_model
    loop 按索引去重后的每一帧
        IO->>M: _plan_export(source)
        M-->>IO: WriterPlan
    end
    IO->>FM: 获取文件分隔符
    Note over IO,M: check_export 到此返回报告
    opt format_transform
        IO->>IO: 执行计划，合并或拆分各帧
    end
```

复用 `check_export` 报告时先核对依赖。计划有效时直接执行或返回缓存结果。
相关输入改变时，只重新预检受影响的记录。通用适配器对同一帧索引只准备一次，生成结果时保留重复项。
自行实现文件组装时，可用 `prepare_record` 和 `render_records` 复用单帧结果，
含共享段的记录也可用 `prepare_part`。版本跟踪、严格指纹和失效条件见[计划复用规则](api.md#check_export)。

`molop.io.codecs._export` 负责计划执行和缓存。`prepared.py` 组装计划，
`records.py` 复用单帧结果，`revision.py` 跟踪字段版本和内容指纹，
`refresh.py` 对已失效的记录重新预检。格式校验和渲染仍由各格式的模型实现。
插件通过 `molop.io.codec_types` 中的 `WriterPlan` 和[注册入口](../extensions/plugins.md#registration)接入。
`codecs._shared` 和 `codecs._export` 下的辅助函数属于内部接口。

## 注册 writer { #writer_registration }

在 `models/*File.py` 中调用 `register_writer`，传入本模块定义的文件类和对应的帧类。
`frame_models/*FileFrame.py` 提供单帧校验与 `_render`。`_requirements.py` 声明
`<FORMAT>_MODES`，`_diagnostics.py` 声明 `<FORMAT>_PROFILE`。旧的
`codecs/*_reader.py` 和 `codecs/*_codec.py` 只用于兼容导入。新增转换统一使用
`check_export` 和 `format_transform`。已有的 `to_XYZ()` 和 `to_SMILES()` 等方法保留兼容性，
新格式无需增加专用转换方法或独立的写出器类。

注册时传入磁盘文件和帧类。内存容器复用相同的实现。需要分子图的格式用 `required_level`
和 `default_graph_policy` 指定图策略。通用适配器优先调用目标容器的 `_plan_export`。
使用目标模型做字段规范化的格式，也可以在投影后的帧上实现 `_prepare_export`。

以 `cp2kinp` 为例，`cp2k/input/frame_models/CP2KInpFileFrame.py` 为每帧准备一个
`FORCE_EVAL`。`cp2k/input/models/CP2KInpFile.py` 注册两个入口，并在合并多帧时检查
`GLOBAL` 等共享段是否一致。共享段不一致时，用 `embed_in_one_file=False` 分开写出。

## 选择文件和单帧入口

文件和单帧是两个独立的注册项。查找时只实例化请求的 writer。

- 两个入口共用配置时，省略 `domain`。例如 CML 注册一次，文件容器负责合并 XML，帧容器负责单个分子。
- 两边的优先级或图策略不同时，分别指定 `domain="file"` 和 `domain="frame"` 调用两次。只支持一种入口时，注册一次即可。调用未注册的入口会抛出 `UnsupportedFormatError`。
- 如果单帧输出也需要完整的文件头，可以像 FakeG 一样设置 `frame_as_file=True`。这时单帧入口用一个记录组装完整文档。

## 一条记录包含多个文件时

[VASP 输入目录](../../reference/formats/vaspinp.md) 的每一帧对应一次计算。
`vasp/input/frame_models/VASPInputFileFrame.py` 复用 POSCAR、INCAR 和 KPOINTS 的预检及渲染逻辑。
`vasp/input/models/` 下的 `VASPInputFile.py`、`INCARFile.py` 和 `KPOINTSFile.py`
各自注册对应的文件和帧容器。兼容入口 `VASPInputFile.register()` 会依次调用这三个注册逻辑。

- 在 `writer_requirements` 中列出每种写出方式的必需信息、可选信息和参数。
- 在 `output_members` 中列出所有可能的文件名，包括条件写出的文件。文件名不能含路径。
- 每条记录的 `render` 返回一个 `FileBundle`。键是本次实际生成的文件名，值是文本或原始字节。
  在 `WriterPlan.bundles` 中为每条记录提供对应的 `BundleLayout`，让预检在渲染前就能核对文件名、
  受保护的输入和覆盖规则。拆帧时文件适配器按选择顺序返回列表，由统一的写出流程写盘。
- 如果写出时还要读取本地文件，用 `FileBundle(input_paths=..., files=...)` 记录这些路径，
  同时实现 `additional_inputs(frame, options)`。批量写出会在启动进程前用它检查跨任务路径冲突。
- `file_path` 指向输出目录。默认保护已有文件。`FileBundle` 的 `overwrite=True` 只允许
  替换本次生成的普通文件，源文件、链接和本次省略的已有成员仍受保护。

## 验证模型与写出

1. 确认文件可重复遍历，帧号和相邻帧链接在复制后仍然正确。
2. 对文件和单帧分别验证必需字段、可选字段、参数补齐和诊断信息。
3. 核对多帧选择、重复索引、合并与拆分，以及复用计划后修改相关字段的结果。
4. 可读写格式应做[往返测试](../extensions/plugins.md#roundtrip)，核对实际保留的字段和单位。

## 同步类型声明 { #typing }

新增内置格式、修改注册方式或调整帧模型的 `_render` 签名后，重新生成类型声明。
生成脚本静态读取源码。调用 `register_writer` 时，使用格式 ID 字面量，用类名指定
`frame_cls`，若显式传入 `domain`，也使用字面量。第三方插件入口不参与内置重载生成。

- `uv run python scripts/generate_io_typing_catalog.py`
- `uv run python scripts/generate_chemfile_format_transform_stubs.py`

用架构测试核对实际注册的四个模块，再运行示例插件的往返测试和类型声明检查。

- `uv run pytest -q tests/test_io_codec_architecture.py tests/test_parser_style_invariants.py tests/test_developer_format_example.py --no-cov`
- `uv run python scripts/generate_io_typing_catalog.py --check`
- `uv run python scripts/generate_chemfile_format_transform_stubs.py --check`
