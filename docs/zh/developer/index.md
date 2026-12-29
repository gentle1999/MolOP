# 开发者文档

## 一个格式由哪些模块组成

**reader 实现在 parser 中，writer 实现在 model 中。** 以 `src/molop/io/logic/coords/` 下的 XYZ 为例，
读写一个格式通常要看四个模块。

| 职责 | XYZ 的实现 | 修改场景 |
| --- | --- | --- |
| [`frame_model`](contracts/model.md#frame_model) | `frame_models/XYZFileFrame.py` | 增加帧字段，调整单帧写出的输入检查和文本。 |
| [`frame_parser`](contracts/parser.md#frame_parser) | `frame_parsers/XYZFileFrameParser.py` | 从一帧的原文中读取原子和坐标。 |
| [`file_model`](contracts/model.md#file_model) | `models/XYZFile.py` | 管理多帧和输出分隔符，注册 writer。 |
| [`file_parser`](contracts/parser.md#file_parser) | `parsers/XYZFileParser.py` | 识别格式、定位各帧，注册 reader。 |

**读取**时，文件解析器找出每一帧在原文中的位置，调用帧解析器构造帧，再把帧加入文件模型。
公共模型统一保存跨格式使用的科学数据和单位。数据库标识、准入策略和反应路径构建由上层应用处理。

**写出**时，目标模型可以使用任意来源的帧。比如把 XYZ 转成 CP2K 输入文件，CP2K 帧模型读取原子和坐标。
调用方可补充新计算的参数，也可传入 `structure_only=True` 生成几何模板。合并作业时，
文件模型会检查各帧共享的设置是否一致。`check_export` 预检并生成计划，
`format_transform` 执行计划。直接指定目标格式也会自动预检。

[运行两帧往返示例](extensions/plugins.md#roundtrip)，可以看到内置格式和外部插件如何共用这套机制。

## 四个模块的依赖关系

实线表示类之间的调用或引用。虚线表示文件解析器和文件模型所在模块各自的注册入口。
图中省略了磁盘和内存类名的后缀。

```mermaid
flowchart TD
    subgraph parser
        FP["file_parser<br/>MyFmtFileParser"] --> FR["frame_parser<br/>MyFmtFileFrameParser"]
    end
    subgraph model
        FM["file_model<br/>MyFmtFile"] --> M["frame_model<br/>MyFmtFileFrame"]
    end
    FP -->|_chem_file| FM
    FR -->|_file_frame_class_| M
    FP -.-> R["register_parser_reader"]
    FM -.-> W["register_writer"]
    R --> Registry
    W --> Registry
    M --> WriterMode
    M --> ExportProfile
    M --> WriterPlan
```

## 开发入口

| 任务 | 文档 |
| --- | --- |
| 新增格式或注册插件 | [格式开发与插件注册](extensions/plugins.md) |
| 识别输入、定位作业和提取帧 | [解析器契约](contracts/parser.md) |
| 选择数据容器、预检和写出 | [模型与写出契约](contracts/model.md) |
| 修改文档 | [文档贡献](contributing/documentation.md) |
| 运行测试和质量门禁 | [开发环境与质量门禁](contributing/quality.md) |
| 理解 QM 公共数据模型 | [QM 公共数据模型](architecture/qm_data_model.md) |
| 查询某个格式支持的字段与读写限制 | [格式支持概览](../reference/format_support.md) |
| 理解公共数据容器与跨程序结果 | [数据容器与跨 QM 语义](../reference/data_model.md) |
| 查看写出器选择和声明的写出方式 | [注册表](extensions/registry.md) |
| 核对解析、选帧与转换行为 | [API 契约](contracts/api.md) |
| 检查 CLI 操作顺序和转换报告 | [CLI 链式契约](contracts/cli.md) |
| 核对页面对应的源码版本 | [文档版本](release/versioning.md) |

面向用户的说明应能独立使用。公共 API 有变化时，请同步更新用户指南和可执行示例。
