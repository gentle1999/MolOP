# 参考

在这里查询具体参数和行为。第一次使用时，可以从[快速开始](../getting_started/index.md)或[工作流](../guides/index.md)选择示例。

| 需要查询 | 入口 | 内容 |
| --- | --- | --- |
| 如何选择相近工具 | [工具选型](comparison.md) | 比较 MolOP、cclib 和 pymatgen 的定位与使用边界 |
| 配置默认值和全局策略 | [配置](config.md) | 日志、并行度、结构恢复和绘图配置 |
| CLI 参数和命令链规则 | [CLI 命令参考](cli.md) | 全局选项、解析选项、操作和 writer 参数 |
| 某种格式支持什么 | [格式支持概览](format_support.md) | 各格式的详细说明、读写支持、科学字段和限制 |
| 当前帧能写哪些格式 | [格式转换能力矩阵](conversion_matrix.md) | 逐项查看源帧必需数据、写出参数、样例结果和信息损失 |
| 理解数据容器与跨程序结果 | [数据容器与跨 QM 语义](data_model.md) | 公共容器、字段关系、单位、身份和跨 QM 语义规则 |
| 计算周期距离与配位数 | [周期结构与跨晶胞成键](periodic.md) | 晶胞、最短像、周期拓扑、扩胞和存档 |
| 某个科学字段在哪里 | [科学字段索引](model_fields.md) | 按性质查找公共字段 |
| Python 签名和成员 | [Python API](api/index.md) | 核心入口、模块 API 和源码生成参考 |
| 转换计划和文件路径 | [格式转换行为](behavior/transforms.md) | 预检、渲染、路径、报告和计划复用 |
| 保存结果和来源 | [来源证据与序列化](behavior/serialization.md) | 文件与帧的数据、源文件索引、单位和模型往返 |

## 参考页的使用方式

- 能力是否存在，以[格式支持概览](format_support.md)和格式页为准。
- API 名称、签名和默认值，以[Python API](api/index.md)及其源码生成页面为准。
- 单次调用优先使用显式参数；需要影响后续调用时才修改[全局配置](config.md)。
