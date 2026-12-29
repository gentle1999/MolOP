# XYZ

<!-- format-support:xyz -->

| 项目 | 值 |
| ---- | -- |
| 格式 ID | `xyz` |
| 扩展名 | `.xyz` |
| 读取 | 是 |
| 写入 | 是 |
| 注册角色 | 读取、文件写出、单帧写出 |
| 数据层级 | 坐标 |

写出 XYZ 需要元素和每个原子的笛卡尔坐标。注释行也可记录电荷、自旋多重度和边界条件。

`frame.format_transform("xyz", blank_comment=True)` 和 `frame.to_XYZ()` 都将第二行留空，并使用固定的十位小数。此时不能同时传入 `comment=`，晶胞、周期轴和电子态也不会写入注释。

帧的原子和坐标列表都为空时，`to_XYZ()` 保留原有的零原子块 `"0\n\n"`。
`check_export("xyz")` 会列出缺少的 `atoms` 和 `coords`。补齐几何信息后才能用 `format_transform` 写出文件。

将[聚乙炔 XYZ 文件](../../../assets/examples/polyacetylene.xyz)保存到当前目录，就能查看它的原子数和周期方向。

```python
from molop import AutoFileParser

frame = AutoFileParser("polyacetylene.xyz")[0]
print(len(frame.atoms), frame.coords.shape, frame.charge, frame.multiplicity)
print(frame.pbc)
```

??? example "输出示例"

    ```text
    4 (4, 3) 0 1
    (True, False, False)
    ```

标准 XYZ 坐标行的第一列可用元素符号或原子序数，元素符号不区分大小写。
MolOP 用 `*` 表示取代位点的占位原子（原子序数 0）。生成 Gaussian 或 ORCA 输入前，
请先用实际元素替换占位原子。坐标行数超过声明的原子数时，读取器会报告格式错误。

注释行可以自由填写，也可以用 `charge -1 multiplicity +2` 这样的前缀声明电子态。
电荷必须为整数，多重度必须为正整数。声明中的数值无效时，读取器会报告格式错误。

写出时，`comment` 接受单行字符串。非空的自定义注释会替换整行，包括原有的电子态声明。
例如，`comment="sample"` 读回时会采用默认的中性单重态。若这会改变电荷或多重度，
`check_export("xyz", comment="sample")` 会在 `information_loss` 警告中列出受影响的字段。
保留电子态时可省略 `comment`，或写成 `comment="charge -1 multiplicity 2 sample"`。

如果注释行包含扩展 XYZ 的 `Properties` 声明，MolOP 按声明的列顺序读取坐标
（`pos:R:3`）和元素符号（`species:S:1`）或原子序数（`Z:I:1`）。
例如，`Properties=species:S:1:forces:R:3:pos:R:3` 中第 5 至 7 列才是坐标。
每行的列数必须与声明一致。元素符号和原子序数同时出现时，两者必须指向同一元素。
声明缺少必要的几何信息或存在冲突时，读取器会报告格式错误。

扩展 XYZ 的 `Lattice` 可按 a、b、c 顺序给出 9 个数或三行向量，单位为 Å。
例如 `Lattice="4 0 0 -0.5 5 0 0.75 0.15 6" pbc="T F T"` 表示仅沿 a、c 周期。
每帧单独读取。给出晶胞但省略 `pbc` 时，按扩展 XYZ 约定使用三维周期。
普通 XYZ 没有晶胞，写 POSCAR 或 XDATCAR 时可显式传入 `cell`。
若非周期方向用零向量表示，MolOP 发出警告并保留注释、方向和坐标，
需要完整晶胞的操作仍须提供三条线性无关的矢量。

读取时保留原始注释文本，跳过其他原子属性列，不提取能量或分子图。
写回已含晶胞声明的 XYZ 时，注释会反映对 `frame.cell` 和 `frame.pbc` 的修改。
原注释没有晶胞声明时，写出器不会自动添加晶格。
显式传入 `comment` 会替换保存的声明。请检查报告中是否有 `cell` 或 `pbc` 丢失。
写出时只保留元素和坐标四列，注释中已有的列声明也会相应更新为
`Properties=species:S:1:pos:R:3`。

## 属性来源与读取约定

<!-- parsing-basis:start -->

下表说明文件中的信息如何对应 MolOP 数据。公共单位、编号和缺失值说明见
[数据容器与跨 QM 语义](../data_model.md)。

详见 [XYZ 格式约定](https://openbabel.org/docs/FileFormats/XYZ_cartesian_coordinates_format.html)
和[扩展 XYZ 规范](https://github.com/libAtoms/extxyz)。

| 属性 | 文件标记或数据来源 | 读取或写出约定 |
| ---- | ------------------ | -------------- |
| <!-- feature-area:Reader --><!-- parsing-basis:Reader -->读取 | 原子数、注释行和坐标行 | 坐标单位为 Å，默认电荷为 0，多重度为 1。文件级电荷和多重度采用第一帧的值。 |
| <!-- feature-area:Writer and conversion --><!-- parsing-basis:Writer and conversion -->写出 | 元素、坐标和可选的注释 | 显式传入的注释会替换原注释。XYZ 不保留键级等分子图属性。 |
| <!-- feature-area:Format mismatch handling --><!-- parsing-basis:Format mismatch handling -->帧边界 | 正整数原子数 `N` 和 `N` 行坐标 | 帧不完整或坐标行超过声明的原子数时，读取会报错。 |

<!-- parsing-basis:end -->
