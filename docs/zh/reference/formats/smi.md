# SMILES

<!-- format-support:smi -->

| 项目 | 值 |
| ---- | -- |
| 格式 ID | `smi` |
| 扩展名 | `.smi`, `.txt` |
| 读取 | 是 |
| 写入 | 是 |
| 注册角色 | 读取、文件写出、单帧写出 |
| 数据层级 | 分子图和坐标 |

每条 SMILES 记录提供一张分子图。MolOP 保留形式电荷、氢数、同位素和立体标记，
并为分子生成二维坐标。行首的 `#` 注释不占用帧号，`C#N` 中的 `#` 仍表示三键。

明确禁用隐式氢的原子在写出时不会自动补氢。某些键型只能写成未指定键 `~`，
这时转换报告包含 `smi_bond_type`。若 SMILES 无法保留分子的自旋耦合，
请查看 `smi_spin` 警告和 [SDF 的自旋记录](sdf.md)。

写出可直接使用[已有的分子图](cml.md#graph-inputs)，无需坐标。
需要推断成键时，帧中必须提供元素、笛卡尔坐标、电荷和自旋多重度。

读写 SMILES 时，MolOP 默认保留单独写出的氢原子。例如，`[H]OC` 的分子图有 3 个原子，`OC` 有 2 个。
`[NH4+]` 中的 `H4` 是氮原子上的氢计数，读取时不会新增 4 个原子。

`frame.format_transform("smi")` 默认使用 `to_SMILES()`。需要紧凑写法时，传入
`keep_hydrogens=False`，或在 CLI 中加 `--no-keep-hydrogens`。
这时写出器使用 `to_canonical_SMILES()`，把普通氢合并到相邻原子的氢计数中。
带原子映射编号的氢和氘、氚仍保留为独立原子。

对[聚乙炔的单个晶胞](../periodic.md#polyacetylene)，`to_SMILES()` 可能只描述胞内片段，丢失延伸到相邻晶胞的键。
如果单个晶胞缺少完整的有限分子图，`check_export("smi")` 会根据已有的跨胞键报告缺少 `graph`。
若只有坐标和晶胞，`format_transform(check, return_report=True)` 才会搜索周期性接触并报告成图问题。
两种写法都会执行这项检查。

用 `AutoFileParser("molecules.smi")[0]` 可以读取文件中的第一条记录，也可以直接解析一行文本。

```python
from molop import AutoTextParser

frame = AutoTextParser("[H]OC methanol\n", parser_detection="smi")[0]
print(frame.atoms, frame.coords.shape)
print(frame.format_transform("smi"))
print(frame.format_transform("smi", keep_hydrogens=False))
```

??? example "输出示例"

    ```text
    [1, 8, 6] (3, 3)
    [H]OC
    CO
    ```

读取时忽略行尾名称，写出 SMILES 时不保留原始坐标。

孤立原子只有零个或一个电子时，未配对电子数等于电子总数。例如 `[Li+2]` 有一个
未配对电子，自旋多重度为 2。若未配对电子数超过按原子序数和形式电荷算出的电子总数，
解析会报错。

## 属性来源与读取约定

<!-- parsing-basis:start -->

字段、单位和索引规则见[公共数据模型](../data_model.md)，文件接口见
[RDKit 文档](https://www.rdkit.org/docs/source/rdkit.Chem.rdmolfiles.html)。

| 属性 | 文件标记或数据来源 | 读取或写出约定 |
| ---- | ------------------ | -------------- |
| <!-- feature-area:Reader --><!-- parsing-basis:Reader -->读取 | 每行的第一个字段、`MolFromSmiles` 和 `Compute2DCoords` | RDKit 提供分子图、形式电荷和自由基电子数。MolOP 生成二维绘图坐标。 |
| <!-- feature-area:Writer graph policy --><!-- parsing-basis:Writer graph policy -->写出 | `to_canonical_SMILES()` 或 `to_SMILES()` | 规范化可能改变字符串中的原子顺序。默认保留显式氢，`keep_hydrogens=False` 使用紧凑写法。 |
| <!-- feature-area:Registry conversion --><!-- parsing-basis:Registry conversion -->格式转换 | 已有分子图，或帧中的几何结构与电子态 | `check_export` 选择 `graph` 或 `infer`。需要重建时，请检查 `format_transform(check, return_report=True)` 返回的结果。 |

<!-- parsing-basis:end -->
