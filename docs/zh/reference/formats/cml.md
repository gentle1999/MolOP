# CML 结构

<!-- format-support:cml -->

| 项目 | 值 |
| ---- | -- |
| 格式 ID | `cml` |
| 扩展名 | `.cml`、`.xml` |
| 读取 | 是 |
| 写入 | 是 |
| 注册角色 | 读取、文件写出、单帧写出 |
| 数据层级 | 分子图或几何结构，写出需要分子图 |

化学标记语言（CML）可以直接记录分子图。文件给出键表时，MolOP 按原子 ID
读取成键关系和键级。`frame.topology_reconstruction_status` 为 `"provided"`，
写出时直接使用这张图。

## 读取分子

磁盘文件用 `AutoFileParser(path)`，字符串用 `AutoTextParser(text)`，字节数据用
`AutoBytesParser(data)`。三者都默认使用 `parser_detection="auto"`。
MolOP 根据 XML 根元素 `cml` 或 `molecule` 识别 CML。自动识别时，文件名
`vasprun.xml` 保留给 [VASP](vasprun.md)。要明确指定 CML 读取器，可设置
`parser_detection="cml"`。

默认读取第一个外层 `molecule`。设 `only_last_frame=True` 可选最后一个。
两种方式都只返回一帧，用 `[0]` 取出。同一外层分子内的独立组分共用一帧。
如果指定的整数 `total_charge` 或 `total_multiplicity` 与已给出的分子图冲突，解析会报错。

| 原文 | 帧中的信息 |
| ---- | ---------- |
| `atomArray`、`atom` | 按文档顺序保存原子。`atomRefs2` 按 ID 引用原子，`frame.bonds` 使用从零开始的下标。 |
| `x3`、`xyz3`、`x2`、`xy2` | 优先读取三维笛卡尔坐标。只有二维坐标时，第三列补零。 |
| `xFract`、`yFract`、`zFract` | 分数坐标需要同一分子内的 `crystal` 提供六个 `scalar`。用 `title` 标明 `a`、`b`、`c`（Å）和 `alpha`、`beta`、`gamma`（度），或按这个顺序给出。帧保存换算后的笛卡尔坐标，写出时不保留晶胞。 |
| `bondArray`、`bond` | 保留单键、双键、三键、芳香键和配位键。显式交替的单双键保留原键级。重复、自连和悬空引用会报错。 |
| `formalCharge`、`spinMultiplicity` | `formal_charges` 按原子排列。`charge` 和 `multiplicity` 表示整个分子的电荷和自旋多重度。 |
| `hydrogenCount` | 标准 CML 的计数包含已成键的氢原子。MolOP 扣除这些氢，避免重复添加。Marvin XML 按未单列的氢计数。 |
| `atomParity`、`bondStereo` | 按引用顺序读取四面体构型和双键顺反关系。明确标记优先于坐标。`frame.rdmol` 还保留同位素和氢数。 |
| `x2`、`y2` 或 `x3`、`y3`、`z3` | 坐标单位为 Å。二维坐标的第三分量为零。没有坐标时 `coords.shape` 为 `(0, 3)`。 |

仅有元素和坐标时，写出需要分子图的格式才尝试推断成键。显式空键表
`<bondArray/>` 表示原子之间没有键。隐式氢不占用原子下标，也没有独立坐标。
需要三维结构的计算还应核对原文中的三维坐标。

[楔键和虚楔键](https://www.xml-cml.org/convention/molecular)的尖端由
`bondStereo` 中的第一个原子决定，即使外层 `bond` 以相反的顺序列出两个原子。
如果既没有坐标也没有 `atomParity`，MolOP 只保留楔键方向，不指定绝对构型。

## 检查原始双键和氢数

下例中的乙烯没有坐标。`check_export` 选中 `graph` 路径，
读回后仍是两个碳原子、一条双键，每个碳带两个隐式氢。

```python
from molop import AutoTextParser

xml = """<molecule>
  <atomArray>
    <atom id="b" elementType="C" hydrogenCount="2"/>
    <atom id="a" elementType="C" hydrogenCount="2"/>
  </atomArray>
  <bondArray><bond atomRefs2="b a" order="D"/></bondArray>
</molecule>"""

frame = AutoTextParser(xml)[0]
plan = frame.check_export("cml")
again = AutoTextParser(frame.format_transform(plan))[0]
print(frame.topology_reconstruction_status, plan.writer_modes)
print(again.to_SMILES(), again.bonds)
assert again.formal_charges == [0, 0]
assert [a.GetNumImplicitHs() for a in again.rdmol.GetAtoms()] == [2, 2]
```

??? example "输出"

    ```text
    provided ('graph',)
    C=C [(0, 1, 2, 0)]
    ```

## 写出分子图需要哪些数据 {#graph-inputs}

CML、[SDF](sdf.md) 和 [SMILES](smi.md) 都能使用以下两组数据中的任意一组。
从 `plan.writer_modes` 可以查看实际选用的方式。

- `graph` 直接使用已有的 `rdmol` 或 `omol`，也接受完整的 `atoms`（或 `atom_symbols`）、
  `bonds`、`formal_charges` 和 `formal_num_radicals`。这种方式无需坐标。
- `infer` 要求帧中已有元素、笛卡尔坐标 `coords`、电荷 `charge` 和自旋多重度 `multiplicity`。
  请在 `check_export` 前补齐帧中的电子态。这三种格式不接受写出参数 `charge=` 和 `multiplicity=`。
  预检只检查输入数据。需要重建时，`format_transform` 才会尝试成图，此时仍可能失败。

周期体系要先确认分子图能否表示完整的有限分子。缺少这样的图且已有跨胞键时，预检会报告缺少
`graph`。如果帧中只有几何结构和周期方向，写出时才会搜索周期性接触。要保留跨胞位移，
请使用[周期结构 JSON](../periodic.md)。

## 写出并读回

下载 [ORCA 水分子样例](../../../assets/examples/water_mp2.out)，在文件所在目录运行以下代码。

```python
from molop import AutoParser, AutoTextParser

frame = AutoParser("water_mp2.out", n_jobs=1)[0][-1]
cml_text = frame.format_transform("cml")
print(frame.atom_symbols)

restored = AutoTextParser(cml_text, parser_detection="cml")[0]
print(restored.topology_reconstruction_status, len(restored.bonds), restored.charge, restored.multiplicity)
```

??? example "输出（省略进度条）"

    ```text
    ['O', 'H', 'H']
    provided 2 0 1
    ```

## 写出单帧或多帧

从文件写出时，默认选择最后一帧（`frame=-1`）。可用 `frame="all"` 或索引列表选择多帧。
默认将所有选定分子按选择顺序写入同一份 XML 文档。即使重复选择同一帧，
各分子的原子和键也使用独立的标识符。要逐个读回所有分子，可设置
`embed_in_one_file=False`，再分别解析返回的每份文档。

默认的 `engine="rdkit"` 写出 Marvin XML。Windows 上的 CML 写出只支持 RDKit。
如果在 Windows 上指定 `engine="openbabel"`，`check_export("cml", engine="openbabel")`
会返回失败报告，直接转换也会在渲染前报错。

Linux 和 macOS 上可以用 `engine="openbabel"` 写出标准 CML。如果 Open Babel
缺少 CML 写出插件，且 RDKit 提供 `MolToCMLBlock`，MolOP 会发出 `RuntimeWarning`
并改用该接口。已安装的插件在写出时发生的错误仍会直接报出。

如果原图没有坐标，RDKit 可能为 Marvin XML 自动绘制二维结构。MolOP 用
`MolOP_GENERATED_2D` 标记这张图。读回时，若坐标仍与标记相符，帧仍无坐标。
在外部修改过的坐标会作为新的几何数据读入。

写出时，若二维绘图或三维坐标会让未定型的双键看起来具有特定构型，MolOP
会用交叉双键提示读取器跳过判断。`MolOP_STEREO_NONE` 区分这种绘图提示和
原文中明确标为未知的构型。

遇到零级键、四重键或未指定的键级时，MolOP 会发出警告，改用 RDKit 的标准
CML 写出接口。MolOP 通过额外的 `scalar` 元素记录配位构型
（`MolOP_COORDINATION_STEREO`）和括号氢（`MolOP_EXPLICIT_H_COUNT`）。
其他软件可能忽略这些标记，也可能改变配位键或自旋耦合。

当所选帧都已有图时，`check_export("cml")` 可提前报告 `cml_coordination` 和
`cml_spin`。需要推断图时，请查看 `format_transform(plan, return_report=True)`
返回的 `warnings`。与其他软件交换配位结构时也可使用 [SDF](sdf.md)。

| 特性 | 支持程度 | 支持范围 | 明确边界 |
| ---- | -------- | -------- | -------- |
| <!-- feature-area:Reader -->读取 | 部分支持 | 从文件、字符串或字节读取元素、坐标、显式成键、原子电荷、氢数和立体标记。 | 每次返回一个外层分子。无法保留任意自定义 XML 元数据。 |
| <!-- feature-area:File and frame writer -->文件与帧写出 | 已支持 | 单帧、负数索引、多帧合并或逐帧写出。 | 需要已有或可重建的分子图。 |
| <!-- feature-area:Rendering engines and validation -->写出后端与校验 | 已支持 | 检查写出后端和帧选择。Windows 只支持 RDKit，Linux 和 macOS 还支持 Open Babel。 | 两种后端使用不同的 XML 文档结构。 |

## 数据来源与读写约定

<!-- parsing-basis:start -->

原子和键的引用规则见 [CML 分子约定](https://www.xml-cml.org/convention/molecular)。
[氢数](https://intenz.sourceforge.net/intenz-xml/xsdocs/schemas/cmlreact_xsd/attributeGroups/hydrogenCount.html)
和[四面体符号](https://intenz.sourceforge.net/intenz-xml/xsdocs/schemas/cmlreact_xsd/elements/atomParity.html)
由 CML 模式定义。后端接口见 [Open Babel 的 CML 文档](https://openbabel.org/docs/FileFormats/Chemical_Markup_Language.html)
和 [RDKit 文件接口](https://www.rdkit.org/docs/source/rdkit.Chem.rdmolfiles.html)。
公共单位、编号和缺失值说明见[数据模型](../data_model.md)。

| 属性 | 文件标记或数据来源 | 读取或写出约定 |
| ---- | ------------------ | -------------- |
| <!-- parsing-basis:Reader -->读取 | `molecule`、`atomArray`、`bondArray`、`atomParity`、`bondStereo` | MolOP 从 XML 原子表读取元素和坐标，按原子 ID 和键表构建 RDKit 分子图，保留形式电荷、氢数和构型。读取无需 Open Babel 的 CML 插件。 |
| <!-- parsing-basis:File and frame writer -->文件与帧写出 | 所选帧及其分子图 | MolOP 使用已有或重建的分子图，将每个选定帧写成一个分子节点。 |
| <!-- parsing-basis:Rendering engines and validation -->写出后端与校验 | `MolToMrvBlock`、`omol.write("cml")`、`MolToCMLBlock` | RDKit 默认写出 Marvin XML。Open Babel 和备用的 RDKit 接口写出标准 CML。 |

<!-- parsing-basis:end -->
