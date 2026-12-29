# VASP INCAR

<!-- format-support:incar -->

`INCAR` 保存计算参数，不含原子坐标和晶格矢量，因此无需提供结构帧就能创建。
MolOP 的 `incar` 格式支持写出 `INCAR` 和 `.incar` 文件，暂不支持单独读取。
如需同时准备结构、采样和计算参数，请参阅[创建 VASP 输入目录](vaspinp.md)。

## 写出计算参数

用 `incar=` 传入参数字典。下面的数值用于演示写法，收敛条件需按计算目标选取。

```python
from molop.io.logic.vasp.input.frame_models.INCARFileFrame import INCARFileFrameMemory

settings = {"system": "Si example", "EDIFF": 1e-6, "LWAVE": False}
frame = INCARFileFrameMemory(incar=settings)
text = frame.format_transform("incar")
print(text, end="")
```

??? example "输出"

    ```text
    SYSTEM = Si example
    EDIFF = 1e-06
    LWAVE = .FALSE.
    ```

MolOP 按字典顺序写出参数，将参数名转成大写，将布尔值写成 `.TRUE.` 或 `.FALSE.`。
参数值还可以是有限数值、单行字符串或非空的一维序列。例如，`"MAGMOM": [2, -2]`
会写成 `MAGMOM = 2 -2`。请对照 [POSCAR](poscar.md) 核对原子顺序。

如需保留注释、续行或同一行上的多条赋值语句，可传入完整文本，例如
`incar="LWAVE = F  ! skip WAVECAR\n"`。MolOP 检查赋值语句后按原文写出。
参数重名（不区分大小写）、缺少值或 `KSPACING` 非正时会报错。
MolOP 不会从帧中推断 `ENCUT`、`ISPIN` 或 `NELECT`，也不会判断整组参数是否适合该计算。

## 从帧或文件写出

调用 `frame.format_transform("incar", incar=settings, file_path="INCAR", write_to_disk=True)`
即可保存文件。显式传入的 `incar=` 会整体替换 `frame.incar`。两者都缺失时，写出器会提示补充参数。
选择多帧时需设置 `embed_in_one_file=False`，每帧分别写出一个控制文件。
通过 `frame.check_export("incar", incar=settings).warnings`
可以查看文件无法保留的帧字段，例如原子坐标和晶胞矢量。

如果希望通过 [KSPACING](https://vasp.at/wiki/KSPACING) 生成网格，请先检查工作目录。
目录中已有 [KPOINTS](kpoints.md) 文件时，VASP 优先使用该文件。

## 数据来源与写出约定

<!-- parsing-basis:start -->

赋值语法见 [VASP 的 INCAR 规范](https://vasp.at/wiki/INCAR)，
帧字段见[通用数据模型](../data_model.md)。

| 设置 | 数据来源 | 写出约定 |
| ---- | -------- | -------- |
| <!-- feature-area:VASP INCAR creation --><!-- parsing-basis:VASP INCAR creation -->计算参数 | `incar=` 或 `frame.incar` | 字典中的每个参数各占一行，完整文本经检查后按原文写出。结构和采样文件需另行准备。 |

<!-- parsing-basis:end -->
