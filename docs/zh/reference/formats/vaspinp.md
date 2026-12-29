# 创建 VASP 输入目录

<!-- format-support:vaspinp -->

用 `format_transform("vaspinp", ...)` 一次准备一个 VASP 计算目录。
输入可以是 `PeriodicStructure`、带元素和坐标的帧或已解析的文件。
文件默认取最后一帧，`frame=0` 选第一帧。原帧缺晶胞时可用 `cell=` 补入以 Å 为单位的 3×3 晶格矩阵。

## 1. 检查结构与计算参数

以下示例在内存中创建铝的原胞。网格仅用于演示，实际计算需检查采样和截断能的收敛性。

```python
from molop import PeriodicCell, PeriodicStructure

al = PeriodicStructure(
    cell=PeriodicCell(
        vectors=[[0, 2.025, 2.025], [2.025, 0, 2.025], [2.025, 2.025, 0]],
        pbc=(True, True, True),
    ),
    atoms=[13],
    coords=[[0, 0, 0]],
)
settings = {"incar": {"SYSTEM": "Al", "NSW": 0}, "kpoints": (6, 6, 6)}
check = al.check_export("vaspinp", file_path="run-al", **settings)
print(check.ok, check.writer_modes, [w.code for w in check.warnings])
preview = al.format_transform(check, return_report=True)
print(sorted(preview.value))
print(preview.value["INCAR"], end="")
```

??? example "输出示例"

    ```text
    True ('mesh',) ['missing_potcar']
    ['INCAR', 'KPOINTS', 'POSCAR']
    SYSTEM = Al
    NSW = 0
    ```

`check_export` 检查写出条件和目标路径。`check.ok` 表示通过预检，`check.output_paths` 列出计划写出的文件。
这里没有提供本地赝势，`missing_potcar` 提醒你在运行 VASP 前补齐 POTCAR。

默认返回的 `FileBundle` 可以按文件名取值，文本为 `str`，POTCAR 为 `bytes`。
示例在 `format_transform(check, return_report=True)` 中首次生成文件内容。
用 `preview.value` 查看各文件，`preview.warnings` 查看警告。

### 把结构和参数保存在同一帧

如果要多次调整计算设置，可以把上面的 `al` 和 `settings` 存入 `VASPInputFileFrameMemory`，
再把帧加入 `VASPInputFileMemory`。下面的代码修改 `ENCUT` 后复用原计划。MolOP 会重新检查受影响的帧。

```python
from molop.io.logic.vasp.input.frame_models.VASPInputFileFrame import VASPInputFileFrameMemory
from molop.io.logic.vasp.input.models.VASPInputFile import VASPInputFileMemory

job = VASPInputFileMemory()
job.append(VASPInputFileFrameMemory(periodic_structure=al, **settings))
plan = job.check_export("vaspinp")
job[0].incar["ENCUT"] = 400
result = job.format_transform(plan, return_report=True)
print(result.value["INCAR"], end="")
```

??? example "输出示例"

    ```text
    SYSTEM = Al
    NSW = 0
    ENCUT = 400
    ```

只需要参数或采样时，可分别使用 [INCAR 帧](incar.md) 和 [KPOINTS 帧](kpoints.md)。
这两种帧都不要求坐标和晶胞。也可以继续在其他来源的帧上调用 `format_transform`，并通过参数补齐数据。

## 2. 按 POSCAR 的物种顺序准备 POTCAR

将下面的 `"my-potentials"` 换成本地赝势库目录。这个例子会读取 `my-potentials/Al/POTCAR`。
新增赝势参数后需重新检查。`require_potcar=True` 会在缺少赝势时终止写出。

```python
with_potentials = al.check_export(
    "vaspinp",
    file_path="run-al",
    potential_dir="my-potentials",
    require_potcar=True,
    **settings,
)
files = al.format_transform(with_potentials, write_to_disk=True)
print(sorted(files))
```

??? example "输出示例"

    ```text
    ['INCAR', 'KPOINTS', 'POSCAR', 'POTCAR']
    ```

预检会核对物种对应的文件、访问权限和文件元数据。首次执行才读取赝势数据，核对元素、顺序和数据段边界。
如果文件在这期间被替换或修改，请重新预检。预览成功后，用同一计划写盘会复用已读取的字节。

三种本地来源任选一种。

| 参数 | 读取方式 |
| --- | --- |
| `potcar="prepared/POTCAR"` | 检查已拼好的文件是否与 POSCAR 的物种分组一致。 |
| `potcar={"Al": "library/Al/POTCAR"}` | 按元素给出各自的数据文件。 |
| `potential_dir="my-potentials"` | 默认查找 `元素/POTCAR`。可用 `potentials={"Fe": "Fe_pv"}` 指定库中的变体目录。 |

MolOP 保留原子顺序，按连续的同元素原子分组。例如 `Fe Fe O Fe` 的物种顺序是 `Fe O Fe`，
[POTCAR](https://vasp.at/wiki/POTCAR) 也需要依次包含三段数据。MolOP 核对元素标识和数据段边界，
保留原始字节。赝势的物理适用性、精度和与计算参数的相容性需要自行确认。

## 3. 核对采样和写出位置

- 提供非空的 [INCAR](incar.md)，另需提供 [KPOINTS](kpoints.md) 或在 INCAR 中指定正数 `KSPACING`。
  显式传入 `incar=`、`kpoints=` 会替换帧中的对应值。OUTCAR 和 vasprun.xml 中的部分输出参数不会自动用作新任务的 INCAR。
- 指定 `KSPACING` 时，MolOP 会忽略 `frame.kpoints`，不写出 KPOINTS，也不接受显式传入的 `kpoints=` 和 `kpoints_title=`。
  VASP 会优先使用目录中已有的 [KPOINTS](https://vasp.at/wiki/KPOINTS) 文件。
- [POSCAR](poscar.md) 保留原子顺序和选择性动力学标志。使用 `coordinate_mode="cartesian"` 可写出笛卡尔坐标。
  对低维体系请核对真空层。电荷和自旋多重度不会自动换算成电子数或磁矩。
- 默认保护已有文件。`overwrite=True` 仅允许替换输入清单中的文件。
  目标目录如有清单外的 KPOINTS 或 POTCAR，请改用干净的目录，避免旧设置影响计算。
- 单帧和文件的 `file_path` 就是计算目录。多帧可用 `frame="all", embed_in_one_file=False`，
  子目录名取原帧索引，如 `000/`、`001/`。批量写出时使用 `output_dir`，每个源文件生成一个
  `<源文件主名>.vaspinp/` 目录。`check_export` 返回的 `output_paths` 列出各个文件的路径。

## 数据来源与写出约定

<!-- parsing-basis:start -->

见 [MolOP 数据模型](../data_model.md) 和 VASP 的 [INCAR](https://vasp.at/wiki/INCAR)、
[KSPACING](https://vasp.at/wiki/KSPACING) 及 [POTCAR](https://vasp.at/wiki/POTCAR) 说明。

| 内容 | 来源 | 写出约定 |
| --- | --- | --- |
| <!-- feature-area:VASP input directory --><!-- parsing-basis:VASP input directory -->输入目录 | 元素、坐标、晶胞、INCAR 与采样设置，可选本地赝势 | 每个结构写出 POSCAR 与 INCAR。设置 `KSPACING` 时省略 KPOINTS。提供赝势时按物种顺序写出 POTCAR。 |

<!-- parsing-basis:end -->
