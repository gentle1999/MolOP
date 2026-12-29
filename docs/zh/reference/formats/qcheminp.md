# Q-Chem 输入

<!-- format-support:qcheminp -->

用 `AutoFileParser` 读取 Q-Chem 的 `.in`、`.inp`、`.qcin`、`.qin`、`.qchem` 和 `.qcheminp` 文件。MolOP 根据 `$molecule` 和 `$rem` 识别输入。写出到磁盘时默认使用 `.in`。

## 保留优化和频率计算的先后关系

<!-- feature-area:Molecules and batch jobs -->

把 [water.in](../../../assets/examples/qchem/water.in) 保存到当前目录。第一项任务优化水分子，第二项任务通过 `READ` 读取优化后的坐标。用 `frame="all"` 写出完整文件，给两个任务都设置 SCF 收敛阈值。

```python
from molop import AutoFileParser

job = AutoFileParser("water.in")
print(job.source_format, len(job))
print([frame.task_requests[0].task_type for frame in job])
deck = job.format_transform("qcheminp", frame="all", rem={"scf_convergence": 9})
print(deck.count("@@@"), "READ" in deck)
```

??? example "示例输出"

    ```text
    qcheminp 2
    ['opt', 'freq']
    1 True
    ```

每个由 `@@@` 分隔的任务对应一帧。默认只写最后一帧，因此本例中单独写出的频率任务仍依赖前一步的暂存文件。`job[1].input_geometry.read` 是空字符串，`job[1].atoms` 为空。要取得优化后的坐标，请读取 [Q-Chem 输出](qchemout.md)。`READ 文件名` 只保留路径，解析时不会打开该文件。

## 查看计算设置

<!-- feature-area:Calculation settings -->

`frame.rem` 保存小写键名和字符串值。`frame.sections` 按段名保存其余段的正文，例如 `frame.sections["comment"]`。在不同程序之间比较输入时，可以直接查看 `frame.model_chemistry`、`frame.task_requests`、`frame.excited_state_requests` 和 `frame.resource_request`。

`frame.coords` 给出真实原子的笛卡尔坐标。`frame.input_geometry` 还保存片段、虚原子、幽灵原子、变量和单位。按元素或原子指定的[混合基组](https://manual.q-chem.com/latest/Ch8.S5.SS1.html)和有效芯势见 `frame.model_chemistry.basis_sets`，其中原子编号从 0 开始。势能面扫描的坐标见 `task.scan_coordinates`。冻结字符串法（FSM）用 `****` 分隔两个端点，`frame.product_coords` 保存产物坐标。

## 从一帧坐标生成新输入

<!-- feature-area:Writing Q-Chem input -->

从笛卡尔坐标出发，帧中需有元素和坐标。缺少电荷或自旋多重度时，可用 `charge` 和 `multiplicity` 补齐。
同时指定 `method` 和 `basis_set` 会新建计算，默认为单点能任务（`task="sp"`）。本例取第一帧的初始结构计算梯度。需要沿用的内存、溶剂或约束设置要显式传入。

```python
from molop import AutoFileParser

frame = AutoFileParser("water.in")[0]
text = frame.format_transform(
    "qcheminp",
    method="HF",
    basis_set="cc-pVDZ",
    task="gradient",
    rem={"mem_total": 2000},
    sections={"comment": "Water gradient"},
)
print(text.split("$rem")[1].split("$end")[0].strip())
```

??? example "示例输出"

    ```text
    JOBTYPE   FORCE
       METHOD   HF
       BASIS   cc-pVDZ
       MEM_TOTAL   2000
    ```

`rem` 可添加原生参数，`sections` 只传各段的正文。也可以在 `rem` 中直接提供完整的计算请求。使用通用参数时，请勿在 `rem` 中重复指定方法、基组或任务。`task="opt+freq"` 会生成两个任务，第二个任务使用 `READ`。规范化写出可能改变缩进、大小写和行内注释。

## 解析依据

<!-- parsing-basis:start -->

[统一数据模型](../data_model.md)中的任务字段记录输入请求，计算结果来自输出文件。

| 内容 | 手册 | MolOP 的处理方式 |
| --- | --- | --- |
| <!-- parsing-basis:Molecules and batch jobs --> 分子和引用 | [Q-Chem $molecule](https://manual.q-chem.com/latest/sect_molinput_coords.html), [READ](https://manual.q-chem.com/latest/Ch3.S3.SS3.html) | 将笛卡尔坐标或 Z 矩阵转换为坐标，保留未解析的引用。 |
| <!-- parsing-basis:Calculation settings --> 任务设置 | [Q-Chem $rem](https://manual.q-chem.com/latest/Ch3.S4.SS1.html), [FSM](https://manual.q-chem.com/latest/sect_fstring.html) | 提取方法、基组、激发态、溶剂和路径设置，保留附加段。 |
| <!-- parsing-basis:Writing Q-Chem input --> 连续任务 | [Q-Chem @@@](https://manual.q-chem.com/latest/Ch3.S5.SS1.html) | 逐项写出任务，保留分隔符和对前序任务的依赖。 |

<!-- parsing-basis:end -->
