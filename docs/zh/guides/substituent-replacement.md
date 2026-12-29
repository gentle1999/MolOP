# 取代基替换

从[上手示例包](../../assets/examples/quickstart.zip)选出锰配合物，将磷上的一个甲基换成乙基，
再从原始结构出发替换全部三个甲基。解压后，在包含 `jobs/` 的目录运行
`python substitution.py` 或依次执行下列代码。

## 定位连接键

`[CH3]` 是匹配甲基碳的 SMARTS。`find_sites` 查找通过一条非环键连接到骨架的悬挂片段。
每对索引依次表示保留的骨架原子和将要替换的取代基原子，均从 0 开始。

```python
from pathlib import Path

from rdkit import Chem

from molop import AutoFileParser, AutoParser
from molop.structure.substitution_sites import find_sites, normalize_query

batch = AutoParser("jobs/*", n_jobs=1)
parent = batch["jobs/mn_complex_sp.log"][-1]
query = "[CH3]"
sites = find_sites(parent.rdmol, normalize_query(query))
print(parent.formula)
print([(site.scaffold_atom, site.substituent_atom) for site in sites])
```

??? example "母体分子式和三个位点"

    ```text
    C12H15MnO3P+
    [(19, 20), (19, 24), (19, 28)]
    ```

三个甲基都连在 19 号磷原子上，所以 `bind_idx=19` 仍会匹配三处。
要指定其中一处，用 `start_idx` 指向保留的磷原子，`end_idx` 指向要替换的甲基碳。
换用其他分子或调整原子顺序后，应重新查找位点。

## 替换一个或全部位点

替换片段的 SMILES 用一个 `[*]` 标记连接点。`[*]CC` 表示从第一个碳接入乙基。
同时给出两个索引时，MolOP 按指定的键选择替换侧，跳过 `query` 匹配。
使用 `replace_all=True` 时只处理原始母体的匹配位点。

```python
single = parent.replace_substituent(query, "[*]CC", start_idx=19, end_idx=20)
triple = parent.replace_substituent(query, "[*]CC", replace_all=True)

for molecule in (parent, single, triple):
    print(molecule.formula, molecule.coords.shape, molecule.atoms.count(1))
```

??? example "结构对比图、分子式、坐标形状和显式氢数"

    ```text
    C12H15MnO3P+ (32, 3) 15
    C13H17MnO3P+ (35, 3) 17
    C15H21MnO3P+ (41, 3) 21
    ```

    ![母体、单个甲基替换为乙基和全部甲基替换为乙基的锰配合物](../../assets/examples/mn_substituents.svg)

    左图红线标出选择的 P–C 键，中图和右图红线标出接入的乙基。
    三幅图采用同一视角，保留全部显式氢。每替换一个甲基，分子式增加一个 CH₂。
    [查看原尺寸 SVG](../../assets/examples/mn_substituents.svg)

两次调用分别返回新的 `Molecule`，母体保持不变。替换得到的是三维初始构型。
母体计算的能量、振动和布居只适用于原结构，衍生物需要重新优化和计算。

## 写出并核对配位键

```python
for name, molecule in (("monoethyl", single), ("triethyl", triple)):
    path = f"{name}.sdf"
    molecule.format_transform("sdf", file_path=path, write_to_disk=True)
    restored = AutoFileParser(path)[0]
    bonds = restored.rdmol.GetBonds()
    dative = sum(b.GetBondType() == Chem.BondType.DATIVE for b in bonds)
    print(path, restored.formula, restored.charge, restored.multiplicity, dative)
```

??? example "读回结果中的文件名、分子式、电荷、自旋多重度和配位键数"

    ```text
    monoethyl.sdf C13H17MnO3P+ 1 1 8
    triethyl.sdf C15H21MnO3P+ 1 1 8
    ```

两份 SDF 都保留了 8 条 Mn–C 配位键。生成下一步计算输入前，检查连接位置、局部拥挤和立体构型。
如果查询匹配了环的一部分或有多个外部连接，先检查匹配范围。
[Notebook 05](../examples/05-substituent-replacement.ipynb)展示了更复杂的位点、双键立体策略和实验性的双锚点替换。

## 为衍生物生成优化输入

把刚写出的两份 SDF 组成新批次，写出 ORCA 几何优化输入。这里用 `PBE0/def2-SVP` 演示参数写法，
提交计算前应根据体系核对方法、基组和电子态。

```python
derivatives = AutoParser(["monoethyl.sdf", "triethyl.sdf"], n_jobs=1)
directory = Path("substitution-inputs")
directory.mkdir(exist_ok=True)
derivatives.format_transform(
    "orcainp",
    method="PBE0",
    basis_set="def2-SVP",
    task="opt",
    output_dir=directory,
    write_to_disk=True,
    n_jobs=1,
)
for job in derivatives:
    path = directory / Path(job.filename).with_suffix(".inp")
    frame = AutoFileParser(path)[0]
    print(path.as_posix(), len(frame.atoms), frame.charge, frame.multiplicity)
```

??? example "读回输入文件后的原子数、电荷和自旋多重度"

    ```text
    substitution-inputs/monoethyl.inp 35 1 1
    substitution-inputs/triethyl.inp 41 1 1
    ```

SDF 保存了分子图，ORCA 输入提供计算所需的几何和参数。这个步骤只生成并读回输入文件，未运行 ORCA。

## 下一步

- [结构恢复](structure-recovery.md)
- [格式转换与导出](conversion.md)
