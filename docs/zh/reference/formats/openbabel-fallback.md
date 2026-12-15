# OpenBabel Fallback

<!-- format-support:openbabel-fallback -->

| 项目 | 值 |
| ---- | -- |
| 格式 ID | 支持矩阵中为 `openbabel-fallback`；运行时 reader 报告 `openbabel` |
| 扩展名 | 未知扩展名路径，然后尝试 OpenBabel 支持的候选格式 |
| 读取 | 是 |
| 写入 | 否 |
| Registry 角色 | 特殊 fallback reader |
| 数据层级 | 坐标 |

当 OpenBabel 能解析源文件时，用于未知扩展名的 fallback reader。

```python
from molop import AutoParser

parsed = AutoParser("molecule.unknown")[0]
print(parsed.detected_format_id, len(parsed[-1].atoms))
```

??? example "输出约定"

    第一项为检测到的格式 ID，例如 `xyz`，第二项为原子数。

`openbabel` 只返回一个分子，默认取首个，设置 `only_last_frame=True` 时取最后一个。
显式指定的 `total_charge` 和 `total_multiplicity` 会覆盖检测值。可用格式取决于本机 OpenBabel。

| 特性 | 支持程度 | 支持范围 | 明确边界 |
| ---- | -------- | -------- | -------- |
| <!-- feature-area:Unknown-extension fallback -->未知扩展名读取 | 部分支持 | 未知扩展名可以通过 OpenBabel 兼容格式读取，并转换为带 detected format ID、且保留所选分子坐标的 `XYZFile`/`XYZFileFrame` 模型。 | 只转换一个分子的坐标层级数据，实际格式范围取决于 OpenBabel 安装。 |

## 属性来源与读取约定

<!-- parsing-basis:start -->

下表说明文件中的信息如何对应 MolOP 数据。公共单位、编号和缺失值说明见
[数据容器与跨 QM 语义](../data_model.md)。

参考资料：[Open Babel Pybel API](https://openbabel.org/docs/UseTheLibrary/Python_Pybel.html)。

| 属性 | 文件标记或数据来源 | 读取或写出约定 |
| ---- | ------------------ | -------------- |
| <!-- parsing-basis:Unknown-extension fallback -->未知扩展名读取 | Open Babel 检测的格式与 `pybel.readfile` 读取的所选分子；提取 XYZ 层级数据 | 保留检测格式 ID 及所选分子的 XYZ 几何和电荷/自旋投影；仅转入坐标层模型字段，不声明保存图及任意属性，具体行为依赖安装的 Open Babel 插件。 |

<!-- parsing-basis:end -->
