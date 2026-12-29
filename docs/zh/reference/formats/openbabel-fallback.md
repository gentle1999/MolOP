# Open Babel 备用读取器

<!-- format-support:openbabel-fallback -->

| 项目 | 值 |
| ---- | -- |
| 格式 ID | 矩阵使用 `openbabel-fallback`，运行时读取器为 `openbabel` |
| 扩展名 | 扩展名未匹配时，尝试 Open Babel 支持的候选格式 |
| 读取 | 是 |
| 写入 | 否 |
| 注册角色 | 备用读取器 |
| 数据层级 | 取决于源记录，可包含分子图 |

磁盘文件没有匹配到专用读取器时，MolOP 会尝试本机安装的 Open Babel 输入插件。
将[聚乙炔 XYZ 文件](../../../assets/examples/polyacetylene.xyz)另存为 `molecule.unknown`，
可以查看按文件内容识别的结果。

```python
from molop import AutoFileParser

parsed = AutoFileParser("molecule.unknown")
print(parsed.detected_format_id, len(parsed[-1].atoms))
```

??? example "输出示例"

    ```text
    xyz 4
    ```

默认读取第一个分子，设 `only_last_frame=True` 可选最后一个。磁盘输入返回
`OpenBabelFileDisk` 和 `OpenBabelFileFrameDisk`，分别继承 `XYZFileDisk` 和 `XYZFileFrameDisk`。
文本和字节输入可通过明确的 MOL2 或 PDB 文件头自动识别，也可在
`AutoTextParser` 或 `AutoBytesParser` 中指定 `parser_detection="openbabel"`。

## 来源决定可保留的信息

| 源记录 | 分子图与原子属性 |
| ------ | ---------------- |
| SDF/MOL、SMILES、CML | 复用相应的解析规则，保留原文明确给出的键、形式电荷和立体信息。 |
| MOL2 | 依据原子 ID 和 `BOND` 记录读取成键关系。`UNITY_ATOM_ATTR` 可提供形式电荷。原子行中的部分电荷不能用作形式电荷。若缺少氢或电荷导致芳香环无法保留，解析会报错。 |
| PDB | 按原子序号读取 `CONECT`，合并当前模型和文档共享连接表。缺少连接表时保留坐标和已知形式电荷。部分连接表只包含列出的键。 |
| 磁盘上的 `.inchi` 文件 | 优先使用 Open Babel 的 InChI 插件读取分子图。缺少该插件时，RDKit 读取选中的 InChI 记录，保留显式氢原子。 |
| XYZ 和其他只提供几何的记录 | 保留元素、坐标和可用电子态。读取时不把插件按距离猜出的键当成已提供的键。 |

MOL2 和 PDB 明确给出的交替单双键保持原键级。MOL2 环中的 `ar` 标记保留为芳香键。
读取 MOL2 时，若正常价态计算出的隐式氢数与插件给出的氢数一致，这些氢保持为隐式氢。
CML 和 SDF 可以区分上述表示方式。

当源记录提供分子图时，`total_charge` 或 `total_multiplicity` 与原图冲突会报错。
只有坐标时，仍可用这两个整数参数覆盖电子态。XYZ、SDF、SMILES、CML、MOL2 和 PDB
可以在载入的原文中定位选中帧。若插件仅能提供整个文档，来源范围覆盖整个文档。

| 特性 | 支持程度 | 支持范围 | 明确边界 |
| ---- | -------- | -------- | -------- |
| <!-- feature-area:Unknown-extension fallback -->未知扩展名读取 | 部分支持 | 保留检测到的格式、选中记录的几何和电子态，以及可核对的分子图。 | 每次只返回一个分子。可读格式取决于本机插件。 |

## 属性来源与读取约定

<!-- parsing-basis:start -->

下表说明文件中的信息如何对应 MolOP 数据。公共单位、编号和缺失值说明见
[数据容器与跨 QM 语义](../data_model.md)。

接口和格式说明见 [Open Babel Pybel](https://openbabel.org/docs/UseTheLibrary/Python_Pybel.html)、
[MOL2](https://openbabel.org/docs/FileFormats/Sybyl_Mol2_format.html) 和
[PDB 连接记录](https://www.wwpdb.org/documentation/file-format-content/format33/sect10.html)。

| 属性 | 文件标记或数据来源 | 读取或写出约定 |
| ---- | ------------------ | -------------- |
| <!-- parsing-basis:Unknown-extension fallback -->未知扩展名读取 | 检测到的格式、原子表、`BOND`、`CONECT` | 按源记录读取显式连接关系。仅有几何时，分子图仍可按需重建。 |

<!-- parsing-basis:end -->
