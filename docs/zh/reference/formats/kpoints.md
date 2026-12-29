# VASP KPOINTS

<!-- format-support:kpoints -->

`KPOINTS` 指定 VASP 在倒空间中的采样方式。只要给出网格或带权重的 k 点列表，
就能在没有结构帧的情况下创建文件。MolOP 的 `kpoints` 格式支持写出 `KPOINTS`
和 `.kpoints` 文件，暂不支持单独读取。如需同时准备结构和计算参数，请参阅
[创建 VASP 输入目录](vaspinp.md)。

## 写出规则网格

传入 `kpoints=(4, 4, 2)` 会生成以 Γ 点为中心、无偏移的网格。
如需 Monkhorst–Pack 网格或自定义偏移量，可改用字典。

```python
from molop.io.logic.vasp.input.frame_models.KPOINTSFileFrame import KPOINTSFileFrameMemory

sampling = {"mesh": (4, 4, 2), "scheme": "Monkhorst-Pack", "shift": (0, 0, 0)}
frame = KPOINTSFileFrameMemory(kpoints=sampling)
text = frame.format_transform("kpoints", title="Si mesh")
print(text, end="")
```

??? example "输出"

    ```text
    Si mesh
    0
    Monkhorst-Pack
    4 4 2
    0 0 0
    ```

第二行的 `0` 表示由 VASP 生成网格。第四行的三个正整数对应沿三个倒格矢方向的划分数。
`shift` 的各个分量以对应方向的网格间距为单位。请根据晶格检查网格密度和对称性。
如果希望 VASP 按 [INCAR](incar.md) 中的 [KSPACING](https://vasp.at/wiki/KSPACING)
生成网格，工作目录中应当没有 `KPOINTS` 文件。

## 逐点指定坐标与权重

每个 k 点都需要一个相对权重。也可以将权重写在每个点的第四列，省略 `weights`。
写出器要求所有权重非负，且至少有一个正值。

```python
from molop.io.logic.vasp.input.frame_models.KPOINTSFileFrame import KPOINTSFileFrameMemory

points = {"points": [(0, 0, 0), (0.5, 0, 0)], "weights": [1, 3]}
frame = KPOINTSFileFrameMemory(kpoints=points)
text = frame.format_transform("kpoints", title="Two points")
print(text, end="")
```

??? example "输出"

    ```text
    Two points
    2
    Reciprocal
    0 0 0 1
    0.5 0 0 3
    ```

默认情况下，三个坐标分量是 k 点在三个倒格矢上的展开系数。
使用 `"coordinate_mode": "Cartesian"` 时，请按 VASP 的单位 2π/a 提供坐标，
其中 a 是 [POSCAR](poscar.md) 第二行的缩放因子。MolOP 直接写出给定数值，不换算坐标。

## 复用文本或帧中的采样设置

如需写出能带路径（`Line-mode`）或带四面体数据的 k 点列表，可通过 `kpoints=` 传入完整文本。
MolOP 检查格式和行数后按原文写出。另传 `title=` 可替换第一行。

调用 `frame.format_transform("kpoints", kpoints=sampling, file_path="KPOINTS", write_to_disk=True)`
即可保存文件。省略 `kpoints=` 时，帧中需要有 `frame.kpoints`。
选择多帧时需设置 `embed_in_one_file=False`，每帧分别写出一个采样文件。
通过 `frame.check_export("kpoints", kpoints=sampling).warnings`
可以查看文件无法保留的帧字段，例如原子坐标和晶胞矢量。

## 数据来源与写出约定

<!-- parsing-basis:start -->

网格和坐标约定见 [VASP 的 KPOINTS 规范](https://vasp.at/wiki/KPOINTS)，
帧字段见[通用数据模型](../data_model.md)。

| 设置 | 数据来源 | 写出约定 |
| ---- | -------- | -------- |
| <!-- feature-area:VASP KPOINTS creation --><!-- parsing-basis:VASP KPOINTS creation -->倒空间采样 | `kpoints=` 或 `frame.kpoints`，可选 `title=` | 写出规则网格、带权重的 k 点列表或经检查的完整文本。写出器不会从晶胞推断网格。 |

<!-- parsing-basis:end -->
