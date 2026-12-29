# 格式开发与插件注册

**reader 实现在 parser 中，writer 实现在 model 中。** 内置格式和独立发行的插件共用这套结构。
两者的区别在于 MolOP 如何找到注册函数。注册函数只把已有的 parser 和 model 接到 `Registry`。

## 标准格式的四个模块 { #format_layout }

以示例包 `docs/assets/examples/molop-myfmt/` 为例。教学格式 `myfmt` 每帧以一行 `MYFMT` 开始，
随后每个原子占一行，依次写原子序数和三个以 Å 为单位的笛卡尔坐标。一个文件可以有多帧。

```text
molop_myfmt/
├── frame_models/MyFmtFileFrame.py
├── frame_parsers/MyFmtFileFrameParser.py
├── models/MyFmtFile.py
├── parsers/MyFmtFileParser.py
├── _requirements.py
├── _diagnostics.py
└── __init__.py
```

| 模块职责 | 要实现的行为 |
| --- | --- |
| [`frame_model`](../contracts/model.md#frame_model) | 保存一帧的原子和坐标，预检并渲染一条记录。 |
| [`frame_parser`](../contracts/parser.md#frame_parser) | 把一个原文块解析为帧模型字段。 |
| [`file_model`](../contracts/model.md#file_model) | 管理帧集合和分隔符，在模块中注册 writer。 |
| [`file_parser`](../contracts/parser.md#file_parser) | 识别文件、定位各帧，在模块中注册 reader。 |

`file_model` 和 `file_parser` 对应的目录名是 `models/` 和 `parsers/`。
`_requirements.py` 和 `_diagnostics.py` 供帧模型引用，分别声明输入要求和信息损失。
示例的各子目录都有一个空的 `__init__.py`。只读格式可以省去写出钩子，只写格式只需两层模型。
格式专用逻辑保留在这些模块及同包的辅助函数中，通用注册表、转换流程和 CLI 通过声明与适配器调用它们。

## 分别注册读取和写出 { #registration }

1. 在 `parsers/MyFmtFileParser.py` 的 `register(registry)` 中调用 `register_parser_reader`，
   传入磁盘和内存两种文件解析器。它们通过 `_frame_parser` 和 `_chem_file` 绑定相应的帧解析器和文件模型。
2. 在 `models/MyFmtFile.py` 的 `register(registry)` 中调用 `register_writer`，
   传入目标 `file_cls` 和 `frame_cls`。通用适配器提供 `prepare` 和 `write`，格式逻辑留在模型里。

写出与读取可独立启用。例如只新增 INCAR 写出时，注册相应的文件和帧容器即可。
`domain="file"` 和 `domain="frame"` 分别表示从文件和单帧发起转换。两种入口配置相同时，
像示例一样省略 `domain` 即可同时注册。只有一种入口时显式指定它。

| 部署方式 | 如何加载这两个模块的 `register(registry)` |
| --- | --- |
| 内置格式 | 放在 `src/molop/io/logic/` 下。catalog 自动发现公开的 `parsers/*FileParser.py` 和 `models/*File.py`。以 `coords/` 下的 XYZ 为例，见[读取注册](../contracts/parser.md#registration_rules_for_new_formats)和[写出注册](../contracts/model.md#writer_registration)。 |
| 独立发行的包 | 在包自己的 `pyproject.toml` 中声明 `molop.codecs` 入口，由入口函数分别调用两个模块。 |
| 宿主应用手动加载 | 应用启动时对目标 `Registry` 调用一次包的 `register(registry)`。避免再用同一入口自动加载。 |

## 把格式打包为插件 { #package }

示例包的 `pyproject.toml` 把 `myfmt` 指向 `molop_myfmt:register`。向 MolOP 仓库添加内置格式时，无需修改项目的 `pyproject.toml`。

```toml
--8<-- "docs/assets/examples/molop-myfmt/pyproject.toml"
```

`src/molop_myfmt/__init__.py` 的入口只调用前面两个模块的注册函数。

```python
--8<-- "docs/assets/examples/molop-myfmt/src/molop_myfmt/__init__.py"
```

示例依赖当前源码中的 `molop.io.codecs._shared` 辅助函数。这些内部接口可能随版本变化。
发布插件前，请把 `molop` 依赖限定在实际测试过的版本范围内。参见[文档版本](../release/versioning.md)。

## 从 XYZ 写出并读回两帧 { #roundtrip }

激活已安装当前仓库版本 MolOP 的独立测试环境，然后从仓库根目录安装示例包。

```bash
uv pip install --no-deps ./docs/assets/examples/molop-myfmt
```

注册表首次查询后会缓存已加载的插件。请在同一环境中启动新的 Python 进程。
预检只生成计划，执行转换后再把文本交给同一格式的解析器。

```python
from molop import AutoTextParser

source = AutoTextParser("1\nfirst\nHe 0 0 0\n1\nsecond\nHe 0 0 1\n", parser_detection="xyz")
check = source.check_export("myfmt", frame="all")
assert check.ok and check.value is None
text = source.format_transform(check)
restored = AutoTextParser(text, parser_detection="myfmt")
assert len(restored) == 2
assert restored.format_transform("myfmt", frame="all") == text
print(text)
```

??? example "写出的两帧 MYFMT"

    ```text
    MYFMT
    2 0.0 0.0 0.0
    MYFMT
    2 0.0 0.0 1.0
    ```

输入的两帧来自 XYZ。目标帧模型只读取原子和坐标，调用方无需构造 `MyFmtFileFrameDisk`。
改用 `restored[0].format_transform("myfmt")` 可以单独写出第一帧。
如果找不到 `myfmt`，请检查运行示例的 Python 解释器能否导入 `molop_myfmt`。
重新同步项目环境时，手动安装的包可能被移除。

## reader 的识别与错误处理 { #reader }

文件解析器通过 `format_id` 声明规范名称。磁盘入口用 `allowed_formats` 和 `allowed_filenames`
声明扩展名和固定文件名。`register_parser_reader` 生成的适配器负责传递 `ParseOptions`，
将文件模型包装成 `ParseResult`，并设置 `detected_format` 和 `StructureLevel.COORDS`。

### 自动识别

在文件解析器的 `_quick_check_file_format` 中检查廉价的格式特征。
示例检查首行的 `MYFMT`。只有在多个候选格式需要消歧时，才需要在文件解析器模块中定义
`confirm_header` 等规则，向 `register_parser_reader` 传入
`detection=ReaderDetection(confirm_header=confirm_header)`。从 `molop.io.codec_types` 导入 `ReaderDetection`。

- `confirm_header(prefix)` 确认文件头。返回 `True` 时只尝试该格式，保留其解析错误。
- `defer_result(value)` 暂存证据较弱的成功结果，让后续 reader 有机会解析更完整的记录。
- `fallback_only=True` 表示已有暂存结果时跳过此 reader。
- `allow_fallback(filename)` 根据小写文件名决定是否追加 Open Babel 候选。
- `exclusive_filename=True` 表示自动识别命中指定文件名后，跳过仅靠扩展名匹配的候选和 Open Babel 后备入口。例如，`vasprun.xml` 会交给 VASP 解析器。

`unmatched=True` 注册磁盘后备读取器。若还需自动识别文本或字节，必须提供
`confirm_header`。注册表先检查具名读取器，只有它们都未确认文件头时才检查
后备读取器。无明确特征的文本仍可显式指定 `parser_detection`。

### 解析异常与警告

首行不匹配时抛出 `FormatMismatchError`，自动识别可以继续尝试其他候选。
首行已经是 `MYFMT` 但坐标行损坏时，帧解析器抛出带帧内行号的 `ParseError`。内存文本有多种可能格式时，
自动识别仍可继续尝试其他读取器。确认文件头或显式指定 `parser_detection="myfmt"` 后，只处理 MYFMT。
底层 `ReaderCodec` 返回的 `ParseResult.warnings` 会进入 `AutoParser(..., return_report=True)`
的逐文件报告。默认 `AutoParser()` 返回成功解析的 batch。

### 解析状态与源加载

帧解析器通过不可变的 `FrameParseContext` 获取元数据和选项。当前原文块、游标和上下文只在本次解析中使用。
磁盘解析器通常调用 `parse(path)`。上层已加载原文时，可用 `parse_bytes(..., file_path=...)`
或 `parse_decoded_source(..., file_path=...)` 保留磁盘来源和精确偏移。
更多细节见[帧解析器契约](../contracts/parser.md#frame_parser)。

## 在模型上声明 writer 的输入 { #writer }

在 `frame_model` 上设置 `writer_requirements = MYFMT_MODES` 和 `export_profile = MYFMT_PROFILE`。
文件和单帧入口共用这两份声明。`_requirements.py` 中的 `positions` 方式要求元素和坐标。

```python
--8<-- "docs/assets/examples/molop-myfmt/src/molop_myfmt/_requirements.py"
```

`_diagnostics.py` 声明写出时可能丢失的信息。MYFMT 可以保存坐标，但无法保存键、电荷或自旋多重度。
这类信息缺失时仍能写出。源帧带有非默认电荷或多重度时，预检会提示相应的信息损失。

```python
--8<-- "docs/assets/examples/molop-myfmt/src/molop_myfmt/_diagnostics.py"
```

其他格式可用 `WriterMode.optional` 声明可选数据，用 `extra_args` 声明允许额外传入的选项，
用 `required_args` 声明必传参数。例如周期性格式可将 `CELL.accepting("cell")` 放入 `required`，
允许用 `cell=` 补齐缺失的晶胞。`accepting("method", "basis_set")` 表示一组参数，
在返回的新字段上继续调用 `accepting("route_section")` 可声明另一种补充方式。
`accepting` 保留原字段不变，请把返回的新字段传给 `WriterMode`。

模型在预检中选择写出方式，解析默认值和原生输入段，调用 `mode.missing_fields(data, options)`
和 `mode.missing_args(options)` 检查缺项。对缺失信息抛出 `MissingExportData(message, *missing)`。
再核对形状和单位，用 `record_writer_mode(mode)` 记录选中的方式。按条件重建分子图时，
可用 `WriterMode(graph_when=...)` 声明触发条件，供批量预处理和渲染共用。

### 声明计划要跟踪的字段

默认情况下，计划跟踪 `required`、`optional` 及其替代表示。若参数已补齐一组信息，
计划跳过这一组的帧字段。只补齐一部分时，仍跟踪其余字段。例如 `charge=0` 只替代电荷，
多重度仍从帧读取。仅用于校验或推断的字段可以写入 `WriterField.extra_paths` 或
`WriterMode.extra_paths`。这些路径不会增加矩阵中的必需项。

示例的 `position_inputs` 回调使用 `atom_paths`，与帧模型调用的 `frame_atom_sequence`
遵循相同的选择顺序。存在 `atoms` 时读取原子序数，缺少时才查看 `atom_symbols`。

回调接收已存字段的只读视图、调用参数和该方式的全部候选路径，返回本次需要跟踪的路径。
它接管默认的参数替代逻辑。MolOP 在创建和复用计划时都会执行回调，因此能识别新增的
`atoms`。用点号指定嵌套字段，如 `energies.reference_energy`。`comments.items.0.text`
只选中第一行的文本。让回调与模型的预检钩子共用选择规则，避免读取计算属性、验证大数组或渲染。

字典中的记录可以按列跟踪。`rows.*.values` 跟踪键和顺序，以及每条记录的 `values`。
`rows.*` 只跟踪键和顺序。对行列表使用 `rows.*.0` 可以只跟踪每行的第一列。例如 KPOINTS 的选项名非法时，修正键名才会进入点表校验。
`source.is_dynamic("atoms")` 可以识别按需计算的属性，无需在依赖回调中触发加载。
动态值由提供方通过 `__molop_revision__` 或 `revision` 标记变化。

默认跟踪传入的全部选项。若嵌套选项的一部分会被覆盖，可以声明
`WriterMode.option_dependencies(options)`，返回相对参数字典的路径。
例如写出 KPOINTS 时，显式 `title` 会覆盖 `kpoints.title`，此时仍需跟踪点表和显式标题。
同一批文件共享这个选择结果，因此回调只能使用参数。所有候选方式都声明回调时，
计划跟踪它们返回的路径并集。只要一种方式缺少声明，计划就保留全部选项。

如果写出器提供 `export_profile`，也要声明哪些变化会改变提示。
在 `molop.io.codecs._shared.export_diagnostics` 中，`@loss_flags` 适合根据已存值判断会丢失哪些字段的轻量规则。
只依赖上述路径和参数的规则可用 `@diagnostic_inputs()`。
需要额外字段时，用 `@diagnostic_inputs(probe)`，在 `probe(result, source)` 中将路径加入
`result.paths`。旧规则未声明依赖时，计划会保守检查已存数据。

当提示取决于每帧实际选中的方式时，在准备该帧时调用一次
`record_writer_mode(mode, per_frame=True, fields=("selective_dynamics",))`。
这里的 `fields` 记录本次实际使用的条件字段。诊断规则可以读取 `result.mode` 和
`result.selection.fields`，无需再次求值。预检前的依赖探测还没有选中方式，
应处理 `result.selection is None` 的情况。

### 在模型中准备写出计划

注册表先检查参数名。通用适配器的 `prepare` 调用目标模型的预检钩子。
示例使用[帧模型的 `_plan_export`](../contracts/model.md#frame_model)，直接读取源帧，返回 `WriterPlan(render)`。
需要先把数据规范化到目标帧的格式，也可在该帧上实现 `_prepare_export`。
直接调用 `format_transform("myfmt")` 时，MolOP 自动执行一次预检，然后按计划生成文本。

- `format_transform(check)` 首次执行计划时才调用 `render`。输入未变时，同一份报告会复用执行结果。
  请在 `writer_requirements` 中列出所有读取的字段、可选字段及其替代表示，供计划检测变化。
  对于通过属性动态提供数据的第三方对象，可用普通字段 `__molop_revision__` 或 `revision`
  保存整数版本号，数据变化后递增。检测变化时，MolOP 不调用可能触发计算的属性。
  只保留写出所需字段的引用，分块校验大数组。若算法会修改输入，在 `render` 中为受影响的字段创建工作副本。
  保留的对象无法跨进程传递时，设置 `in_process=True`。
- 目录写出器在 `output_members` 中声明所有可能的成员名。给 `WriterPlan` 的 `bundles` 传入
  `BundleLayout(members, input_paths, overwrite)` 元组，每条记录一个，列出本次实际文件、要保护的输入和覆盖策略。
  渲染时按相同顺序返回 `FileBundle`，由 MolOP 负责写盘。
- 通过 `Registry.writer_factory` 直接注册、只实现 `write` 的旧插件仍可用。预检只能核对声明、可检查的签名和预留路径。
  这类插件到执行时才读取原对象并确定实际写出的目录成员。若数据只存在于外部状态中，
  请更新对象的版本号或重新调用 `check_export`。

[CLI](../contracts/cli.md) 根据声明识别可用参数，从 `write()` 和
`_render()` 的签名及文档读取类型、默认值和帮助。未声明的旧插件仍按签名推导。
发布的转换矩阵只收录内置写出器。

## 加载与优先级

磁盘自动识别时，按文件名、复合扩展名、较短后缀的顺序查找候选。例如 `.molden.input`
优先于 `.input`。每组内按 `priority` 从高到低排列，同优先级保留注册顺序。
写出时先根据调用入口和图策略选择候选组，再比较优先级。请专门测试与现有格式冲突的情况。

默认情况下，每个 `Registry` 在首次查找时先加载内置格式，再加载已安装的插件。
多个线程同时访问同一实例也只加载一次。插件可在 `register()` 中查询当前实例里已经注册的格式。
单独测试手动注册的插件时，可创建 `Registry(autoload_defaults=False)`，并把该实例传给插件的
`register` 函数。公开解析和转换接口使用 `codec_registry.default_registry`。

第三方 entry point 按名称和值排序后加载。插件导入失败、缺少可调用的 `register()`
或注册失败时，MolOP 会发出 `CodecPluginWarning` 并继续加载其余插件。
如果 `register()` 抛出异常，MolOP 会撤销本次调用对当前注册表的修改。
插件自行写入的文件或对外部状态的修改仍由插件处理。插件测试应把这些警告当作安装或兼容性错误处理。

## 验证清单

至少覆盖以下行为：

1. entry point 安装后能够被默认 registry 发现，且仅注册一次。
2. 显式 `parser_detection="myfmt"` 和基于扩展名的自动选择都能解析 fixture。
3. probe 不匹配时能回退到下一个 reader，真实解析错误不会被吞掉。
4. `ParseOptions` 能到达 file/frame parser，reader warning 能出现在结构化报告中。
5. 返回的 disk file model 能加入 batch，并支持 summary、frame 选择和 `format_transform()`。
6. writer 覆盖字符串渲染、写盘、命名、file/frame domain 和失败行为。
7. 在最低支持 MolOP 版本和当前主线各运行一次契约测试。

新增内置格式时，同步更新中英文格式页和用户示例，并运行[质量门禁](../contributing/quality.md)。
在 `tests/format_feature_coverage/support_matrix.py` 中记录通过测试的能力和证据。
如果支持写出，请配合实际声明[更新矩阵示例与快照](../contributing/documentation.md)。
