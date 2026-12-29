# Psi4 输入

<!-- format-support:psi4inp -->

用 `AutoFileParser` 读取静态 Psithon 输入，支持 `.dat`、`.in`、`.inp`、`.psi4`、`.psithon` 和 `.psi4inp`。MolOP 根据内容区分输入和 [Psi4 输出](psi4out.md)，无需安装 Psi4。写出到磁盘时默认使用 `.dat`。

## 读取优化和频率计算

<!-- feature-area:Molecules and job selection -->

把 [water.dat](../../../assets/examples/psi4/water.dat) 保存到当前目录。该文件在相同设置下连续调用 `optimize` 和 `frequency`，两个请求共用一帧。下面把 SCF 算法改成 `pk`。

```python
from molop import AutoFileParser

job = AutoFileParser("water.dat")
print(job.source_format, len(job))
print([task.task_type for task in job[0].task_requests])
text = job.format_transform("psi4inp", frame="all", options={"scf_type": "pk"})
print(text.splitlines()[-2:])
```

??? example "示例输出"

    ```text
    psi4inp 1
    ['opt', 'freq']
    ["optimize('b3lyp')", "frequency('b3lyp')"]
    ```

切换分子或方法通常会产生新帧。`frame.molecule_name` 标识当前分子，`frame.input_geometry` 保存片段、坐标变量、虚原子、幽灵原子、单位和对称性指令。`frame.coords` 来自输入中声明的几何。若前一步优化改变了结构，实际坐标需要读取输出文件。

默认只写出最后一帧。用 `frame="all"` 写出完整任务链时，后续计算会重新激活同一分子，沿用优化结果。单独写出其中一帧时会重新声明输入坐标。

## 查看选项和计算请求

<!-- feature-area:Options and driver calls -->

`frame.psi4_options` 记录调用时生效的设置。`scf__e_convergence` 只对 SCF 模块生效。`frame.drivers` 保存方法、参数、返回值名称，以及紧随其后的 `oeprop`、`molden` 或 `fchk` 等调用。`frame.psi4_blocks` 保存基组和 PCM 数据块。跨程序比较可用 `frame.model_chemistry`、`frame.task_requests` 和 `frame.excited_state_requests`。

解析器只读取能静态确定的声明和调用，包括使用字面量的 `psi4.geometry` 和 `psi4.set_options`。它不会执行 Python、导入输入文件中的模块或读取外部数据。循环、条件分支和运行时表达式会报错。对于这类脚本，运行计算后再读取日志。

## 从一帧坐标生成新输入

<!-- feature-area:Writing Psi4 input -->

从笛卡尔坐标出发，帧中需有元素和坐标。缺少电荷或自旋多重度时，可用 `charge` 和 `multiplicity` 补齐。
同时指定 `method` 和 `basis_set` 会新建计算，默认为单点能任务（`task="sp"`）。用 `options` 设置全局或模块参数，用 `memory` 指定总内存，用 `nprocs` 指定线程数。

```python
from molop import AutoFileParser

frame = AutoFileParser("water.dat")[0]
text = frame.format_transform(
    "psi4inp",
    method="HF",
    basis_set="cc-pVDZ",
    task="gradient",
    options={"scf__e_convergence": 9},
    memory="1 GB",
    nprocs=2,
)
print(text.splitlines()[-3:])
```

??? example "示例输出"

    ```text
    ['set scf e_convergence 9', 'set basis cc-pVDZ', "gradient('hf')"]
    ```

`task="opt+freq"` 会依次写出 `optimize` 和 `frequency`。写出时保留支持的静态请求，注释和打印标题可能省略。修改原输入时，如果方法名中已有基组或使用了基组块，请重新指定 `method` 和 `basis_set` 来更换基组。

## 解析依据

<!-- parsing-basis:start -->

[统一数据模型](../data_model.md)中的任务字段描述输入请求，轨迹和性质需要从计算输出中获取。

| 内容 | 手册 | MolOP 的处理方式 |
| --- | --- | --- |
| <!-- parsing-basis:Molecules and job selection --> 分子和几何 | [Psi4 Molecule](https://psicode.org/psi4manual/master/psithonmol.html) | 根据分子声明、激活顺序和显式分子参数确定每项任务的初始结构。 |
| <!-- parsing-basis:Options and driver calls --> 选项和调用 | [Psithon](https://psicode.org/psi4manual/master/psithoninput.html), [PsiAPI](https://psicode.org/psi4manual/master/psiapi.html), [Basis Sets](https://psicode.org/psi4manual/master/basissets.html) | 记录每次调用时的全局选项、模块选项、方法和基组。 |
| <!-- parsing-basis:Writing Psi4 input --> 连续计算 | [Psi4 optimize()](https://psicode.org/psi4manual/master/opt.html) | 写出完整任务链时让后续调用沿用同一个分子对象。 |

<!-- parsing-basis:end -->
