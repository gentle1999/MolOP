# 解析器契约

**reader 由文件解析器和帧解析器共同实现。** 文件解析器识别格式、定位原文并创建文件模型。
帧解析器将选中的原文块转换为字段，再由基类创建帧模型。
模型字段、预检和写出见[模型与写出契约](model.md)。

## 标准格式的四个模块 { #format_layout }

| 层级 | model 保存数据并实现写出 | parser 实现读取 |
| --- | --- | --- |
| 单帧 | [`frame_model`](model.md#frame_model){ #frame_model }<br>`frame_models/*FileFrame.py` | [`frame_parser`](#frame_parser)<br>`frame_parsers/*FileFrameParser.py` |
| 文件 | [`file_model`](model.md#file_model){ #file_model }<br>`models/*File.py` | [`file_parser`](#file_parser)<br>`parsers/*FileParser.py` |

同一格式的模块放在同一个包中，磁盘和内存入口共用解析逻辑。相关格式可以共用模块。
只读格式保留两层模型，可以省略写出钩子。只写格式可以省略两个解析器。

下面以 [MYFMT 示例包](../extensions/plugins.md#format_layout)为例。每帧以 `MYFMT` 开头，
后接至少一行原子序数和三个以 Å 为单位的坐标。

## 在 parser 中实现 reader

内置格式和外部插件都在文件解析器模块中注册 reader。磁盘和内存入口共用下列方法。

| 所属类 | 必需成员 | 职责 |
| --- | --- | --- |
| file parser mixin | `format_id` | 声明小写、去空格后的规范格式标识。 |
| file parser mixin | `_quick_check_file_format()` | 用文件开头的稳定特征快速识别格式。 |
| file parser mixin | `_locate_segments()` | 返回原文中所有源文本段及其 帧的精确字符区间。 |
| frame parser mixin | `_parse_block_to_result()` | 运行帧状态机或调用共享解码器，返回 `ModelParseResult`。 |
| frame parser mixin | `_parse_frame()` | 将解析结果转换为帧模型的字段映射。 |
| `*FileParser.py` 模块 | `register(registry)` | 用一个工厂注册磁盘和内存两种解析入口。 |

磁盘和内存文件解析器都要用 `_frame_parser` 和 `_chem_file` 绑定对应存储方式的帧解析器与
文件模型。两种帧解析器都要设置 `_file_frame_class_`。解析混合轨迹时，
`_frame_model_for(fields)` 可以根据字段选择专门的帧子类。磁盘文件解析器还需声明
`allowed_formats`，必要时声明 `allowed_filenames`。选择[配套的文件和帧基类](model.md#format_layout)，
将解析得到的字段映射到对应的模型属性。

由 `_locate_segments()` 统一确定源文本段和帧的边界，基类据此切出传给帧解析器的原文。
新解析器中不要再实现旧钩子 `_split_file()`、`_parse_metadata()`。

### 定位器约束

`_locate_segments()` 必须返回非空的 `Sequence[LocatedSourceSegment]`。一个源文本段（segment）可以包含多帧。

- `LocatedTextBlock(start_char, end_char)` 使用原始 `file_content` 上的非空半开字符区间 `[start_char, end_char)`。
- 各段按原文顺序排列且互不重叠。每帧必须完全位于所属段内，段内各帧也要按原文顺序排列且互不重叠。
- 段内有帧时，各帧区间必须覆盖段内全部非空白字符。允许纯空白间隙，例如 SMILES 记录之间的空行。没有帧的段可以保留作业元数据。
- 根据原文计算区间。先调用 `.strip()`、修改换行或拆分后拼接文本都可能改变偏移。优先使用正则匹配的 `match.span()`，或用 `splitlines(keepends=True)` 累计字符偏移。
- 普通多构象文件通常只有一段，里面包含多帧。多作业输入和输出通常每个作业各占一段，输出中一段可能包含多个构型。
- 未打印坐标的计算作业可以没有帧。保留空的帧序列，避免伪造帧或借用相邻作业的坐标。
- 找不到合法的段，或格式要求至少一帧但没有找到时，抛出 `FormatMismatchError` 或明确的解析错误。定位器只返回区间。

定位器接收解码后的文本。基类将单独的 CR 替换为 LF，保留 CRLF 的两个字符，确保字符偏移不变。
帧解析阶段另用统一为 LF 的文本视图。启用 `capture_source_evidence=True` 时，基类根据原始输入
生成 `SourceSpan` 和 SHA-256 哈希。禁用来源记录时，定位器仍须返回字符区间。
默认严格解码，`source_decode_errors="surrogateescape"` 可以在遇到非法字节时保留偏移。

`_quick_check_file_format()` 在完整解析前执行，识别到格式不符时抛出 `FormatMismatchError`。
自动识别时，磁盘与内存的探测方式有所不同。

- 默认的 UTF-8 磁盘探测最多使用前 `20_000` 个字符检查文件头。文件更长时，
  `_quick_check_file_prefix()` 接收截取的前缀，默认再调用 `_quick_check_file_format()`。
  如果截断记录无法通过完整检查，可单独实现前缀检查。其他编码跳过这一步 UTF-8 探测。
- 内存适配器检查统一换行后的完整文本。两个入口都可以通过 `ReaderDetection.confirm_header`
  对前 `20_000` 个字符做独立检查，区分多个候选格式。
- 缺少稳定头部特征时可跳过快速检查，仍须由定位器或帧解析器拒绝不匹配的输入。

### 解析阶段

使用 `BaseFileParser` 的磁盘和内存入口共用文件状态机。它先读取文件级元数据，再定位所有作业和帧，
解析作业元数据，创建文件模型，按需记录来源信息。随后逐个处理选中的作业和帧，最后汇总文件级结果。
使用 `only_last_frame=True` 时，保留的末帧在文件模型中为 `frame_id=0`。
启用 `capture_source_evidence=True` 后，`segment_frame_index` 和 `file_frame_index` 分别
记录它在原始作业和文件中的位置。如果后续作业在输出坐标前失败，文件级计算状态仍可反映这次失败。

每次解析独立保存帧状态。根据当前作业实际包含的记录选择下一阶段，完成后进入 `DONE`。
只读结构时可以在读完原子信息后结束。跳过大型表格时按记录边界定位。
对于 FCHK 等声明数组长度的格式，即使跳过数值转换，也要核对元素个数。

- Gaussian、Psi4、PySCF 和 Q-Chem 日志在帧解析器中调度各阶段。元数据阶段已解码的记录可通过
  `context.source_records` 复用。
- Molden、WFN、Cube 和 ORCA JSON 各自的解码器同时用于独立文件和附加文件。
  帧解析器将解码结果封装为 `ModelParseResult`。
- 测试要覆盖完整读取、提前结束和损坏的记录。`tests/test_parser_style_invariants.py`
  会从注册表检查两种入口能否到达相应的状态机。

### 帧解析器 `frame_parser` { #frame_parser }

`frame_parsers/MyFmtFileFrameParser.py` 只处理一个原文块。`_parse_block_to_result`
检查文件头，逐行解析原子序数和坐标，到达 `MyFmtParsePhase.DONE` 后结束。
`_parse_frame` 调用解析结果的 `.model_data()`，返回与帧模型字段同名的映射。
基类用 `_file_frame_class_` 指定的类构造帧。两种存储方式共用同一个解析过程。

```python
--8<-- "docs/assets/examples/molop-myfmt/src/molop_myfmt/frame_parsers/MyFmtFileFrameParser.py"
```

### 文件解析器 `file_parser` { #file_parser }

`parsers/MyFmtFileParser.py` 用文件头排除其他格式，再按各行的原始长度累计字符偏移。
它把整个文件视为一个 segment，每行 `MYFMT` 标记一个新 frame。
基类按选择条件调用 `_frame_parser`，把解析出的帧加入 `_chem_file` 指定的文件模型。
模块末尾的 `register` 只注册 reader。

```python
--8<-- "docs/assets/examples/molop-myfmt/src/molop_myfmt/parsers/MyFmtFileParser.py"
```

### 文件解析器的可选钩子

| 钩子 | 适用场景 |
| --- | --- |
| `_default_frame_indices()` | 选择默认读取的帧，保留全部原文位置。`only_last_frame=True` 优先。 |
| `_parse_artifact_metadata()` | 提取软件名称、版本等适用于整个文件的元数据。 |
| `_parse_segment_metadata()` | 提取路由、运行时间、终止状态等作业元数据。 |
| `_parse_located_segment_metadata()` | 读取单个作业时使用原文范围，例如保留 CML 布局。 |
| `_postprocess_segment_metadata()` | 解析多个作业之间的依赖关系，保持作业数不变。 |
| `_prepare_file_metadata()` | 合并文件级元数据和所选作业的元数据。 |
| `_postprocess_frame_configuration()` | 根据作业元数据补全单帧的计算设置。 |
| `_postprocess_parsed_frame()` | 将帧加入文件模型前，执行格式特有的跨帧修正。 |
| `_source_frame_role()` | 用 `initial`、`intermediate`、`terminal`、`single_point` 等值标明帧的用途。 |
| `_source_frame_fields()` | 填充 `coordinate_source` 等格式专用来源字段。 |
| `_update_file_metadata_from_frames()` | 在所有帧解析后，从首帧或末帧回填文件字段。 |

按需实现钩子。默认情况下，`_parse_located_segment_metadata()` 把统一换行后的文本传给
`_parse_segment_metadata()`。如果需要原文区间，可重写前者。对 Gaussian 日志等后续作业可能继承
前一作业设置的格式，可设置 `_parse_unselected_segment_metadata = True`，只读末帧时仍解析前序作业的
元数据。终止状态属于作业，只有明确对应到某帧时才应写入该帧。

如果解析后续帧和回填文件字段时只需要先前帧的结构化数据，可以在具体的磁盘和内存解析器类中
分别声明 `_release_frame_text_early = True`。子类需要单独声明。
调用方要求释放原文时，启用该选项的解析器会逐帧完成后处理、
记录来源并将帧加入文件模型，随后清空该帧的 `frame_content`。如果后续步骤还要读取先前帧的原文，
请保留默认值 `False`。调用方传入 `release_file_content=False` 时，所有帧都保留原文。

帧解析器收到的是统一换行符后的文本切片和不可变的 `FrameParseContext`。
偏移量与哈希值始终根据原文计算。通过 `context.additional_data` 读取元数据。
组装帧模型时，同名字段采用上下文中的值。帧解析器可用 `provided_topology` 提供完整分子图。
基类会在模型校验前取出该项，拒绝与分子图冲突的电荷或自旋多重度覆盖值，再将图附到校验后的帧上。
当前切片和上下文只在本次解析中使用。

### 其他文件解析器示例

- `coords/parsers/XYZFileParser.py` 定位多帧坐标。
- `gaussian/input/parsers/GJFFileParser.py` 区分多个输入作业。
- `gaussian/log/parsers/G16LogFileParser.py` 处理多个作业的计算输出。

以上路径相对于 `src/molop/io/logic/`。内置格式和独立包的加载方式见[分别注册读取和写出](../extensions/plugins.md#registration)。

## 注册与验证 { #registration_rules_for_new_formats }

内置目录只从 `logic/` 下公开的 `parsers/*FileParser.py` 和 `models/*File.py` 发现注册入口。
`parsers/*FileParser.py` 中的 `register(registry)` 调用 `register_parser_reader`，
绑定同一格式的磁盘和内存解析器。匹配优先级和共享扩展名的消歧规则由文件解析器声明，
详见[自动识别](../extensions/plugins.md#reader)。写出端在[文件模型中单独注册](model.md#writer_registration)。

`CMLFileParser` 定位全部外层分子。默认选择第一个，`only_last_frame=True`
时选择最后一个。`CMLFileFrameParser` 将原子 ID 映射为下标，通过
`provided_topology` 把完整分子图交给帧模型。只提供坐标时保留按需重建的路径。

`OpenBabelFileParser` 通过 `unmatched=True` 接受未匹配的磁盘文件。
文本和字节输入有明确的 MOL2 或 PDB 文件头时可自动选中它，
也可以显式指定 `parser_detection="openbabel"`。

对于 Open Babel 处理的二进制或流式格式，文件解析器将选中的记录交给帧解析器。
只有后端提供原文边界时才有字节区间。公开内存接口接收流时，会先将内容读入内存，再选择读取器。

新增 reader 时应验证以下行为。

1. 磁盘、字符串和字节输入都能创建对应的模型。开启来源记录后，源索引与原文中的帧号一致。
2. 用 LF、CRLF、非 ASCII 和多帧样例核对原文切片、字节区间和 SHA-256。
3. 确认探测前缀不匹配时抛出 `FormatMismatchError`，已识别的损坏输入报告具体解析错误。
4. [运行示例往返测试](../extensions/plugins.md#roundtrip)，并[同步类型声明](model.md#typing)。
