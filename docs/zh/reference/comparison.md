# 如何选择 MolOP、cclib 和 pymatgen

先明确要取得什么结果。做格式转换时，既要核对所选帧里有哪些信息，也要查看目标格式的写出要求。

| 任务 | 入口 | 需要核对的内容 |
| --- | --- | --- |
| 汇总多个程序的计算结果 | MolOP [批量解析](../guides/parsing.md) | 查看逐文件报告，确认哪些帧含有所需性质、计算是否正常结束。 |
| 准备下一次计算或转换结构 | MolOP [格式转换能力矩阵](conversion_matrix.md) | 选择写出方式，补齐缺少的参数，检查报告中的信息损失。 |
| 恢复跨晶胞的成键关系 | MolOP [周期结构](periodic.md) | 保留晶胞、周期方向和晶胞平移，核对维度和推断的键级。 |
| 沿用接收 `ccData` 的脚本 | [cclib 解析指南](https://cclib.github.io/how_to_parse.html) | `cclib.io.ccread` 识别格式并解析文件，使用前需确认本次计算输出了哪些属性。 |
| 在材料分析中处理晶格和周期位点 | [pymatgen 使用指南](https://pymatgen.org/usage.html) | 用 `Structure` 表示周期位点，交换结构时核对晶格、坐标约定和位点顺序。 |

## 核对 MolOP 的处理流程

1. 在[格式支持概览](format_support.md)确认读取器覆盖哪些结果。一个程序的输出中可能只有部分信息能被读取。
   对照[科学字段索引](model_fields.md)找到帧上的相应字段。
2. `AutoFileParser` 返回包含多帧或单帧的文件模型，`AutoParser` 默认返回批次。文件和帧采用 Pydantic 模型，
   `FileBatchModelDisk` 是从路径到文件模型的可变映射。批量解析时指定 `return_report=True` 还能查看未成功解析的输入。
3. 用 `check = frame.check_export("sdf")` 预检。若 `check.ok` 为真，
   `frame.format_transform(check, return_report=True)` 会在内存中执行这份计划。
   批处理和命令行用法分别见[转换行为](behavior/transforms.md)和 [CLI 参考](cli.md)。

## 比较同一个物理量

例如，cclib 的[属性表](https://cclib.github.io/data.html)列出了 `scfenergies`。
在 MolOP 中查看包含电子相关能的计算时，要区分 `frame.energies.reference_energy` 和
`frame.energies.total_energy`。后者可能包含后自洽场方法计算的能量贡献。
比较前先对齐计算步、方法和单位，详见[跨程序数据约定](data_model.md)。

交换周期结构时，POSCAR 可以传递晶格和原子位置，但不记录通向邻胞的键。
处理一维链时，建议同时保存 `PeriodicStructure`，便于恢复原有的周期方向、键级和晶胞平移。
