# VASP OUTCAR

<!-- format-support:vaspout -->

用 `AutoFileParser` 逐帧读取 VASP 的 [OUTCAR](https://vasp.at/wiki/OUTCAR)。
每张 `POSITION / TOTAL-FORCE` 表对应一个离子步。开头重复列出的初始坐标不会额外增加帧数。
读取器识别 `OUTCAR`、`OUTCAR.*`、`OUTCAR-*` 以及扩展名为 `.outcar`、`.vaspout`、`.out` 和 `.log` 的文件。
需要指定格式时，传入 `parser_detection="vaspout"`。

解压[格式样例包](../../../assets/examples/format-examples.zip)，进入 `vasp/` 目录运行示例。

```python
from molop import AutoFileParser

job = AutoFileParser("OUTCAR")
for step, frame in enumerate(job, start=1):
    if frame.energies is not None:
        print(step, round(frame.energies.total_energy.m_as("eV"), 6))

last = job[-1]
if last.cell is not None:
    print(last.cell.m_as("angstrom")[0].tolist())
if last.forces is not None:
    print(last.forces.m_as("eV/angstrom")[0].tolist())
print(job.status.scf_converged, job.status.normal_terminated)
```

??? example "两个离子步的输出示例"

    ```text
    1 -18.76
    2 -19.26
    [4.1, 0.0, 0.0]
    [0.006, 0.008, 0.0]
    True True
    ```

只需最后一个结构时，传入 `only_last_frame=True`。固定晶胞的计算可能只打印一次晶格矢量，
最后一帧会沿用同一段计算中最近一次打印的晶胞。拼接多个 OUTCAR 时，通过
`job.calculation.stages` 区分各段。如果末段在输出结构前失败，`job.calculation.results`
为 `None`，`job[-1]` 仍可访问前一段的最后一帧。

## 选择能量

[VASP 的能量汇总](https://vasp.at/tutorials/latest/molecules/part1/)可能同时给出三种总能量。
`frame.energies.total_energy` 按下表顺序选取第一个可用值。需要特定定义时，直接读取对应字段。

| 优先级 | OUTCAR 记录 | 帧字段 |
| --- | --- | --- |
| 1 | `energy(sigma->0)` | `energy_sigma_zero` |
| 2 | `energy without entropy` | `energy_without_entropy` |
| 3 | `free energy TOTEN` | `free_energy` |

电子迭代也会打印 `TOTEN`。如果计算在力表后、离子步能量汇总前中断，帧的 `energies`
为 `None`。选用 `only_extract_structure=True` 时，读取器跳过力、能量、应力和计算状态。

## 解析依据

<!-- parsing-basis:start -->

字段和单位见[通用数据模型](../data_model.md)。电子收敛、几何优化收敛和作业正常结束分别记录。

| 数据 | 来源 | 解释 |
| --- | --- | --- |
| <!-- feature-area:Ionic steps --><!-- parsing-basis:Ionic steps -->离子步 | [POTCAR](https://vasp.at/wiki/POTCAR) 中的元素顺序、`ions per type`、`direct lattice vectors`、`POSITION` | `cell` 的每一行是一条晶格矢量，`coords` 为笛卡尔坐标，单位均为 Å。三个方向的 `pbc` 都为真。整段没有力表时，优先读取初始笛卡尔坐标，只有[分数坐标](https://vasp.at/wiki/POSCAR)时将其右乘晶胞矩阵。 |
| <!-- feature-area:Energies and forces --><!-- parsing-basis:Energies and forces -->能量和力 | 离子步能量汇总、`E-fermi`、`TOTAL-FORCE`、[应力](https://vasp.at/wiki/ISIF)行 `in kB` | `fermi_energy` 的单位为 eV。力保留文件中的原子顺序和符号。应力按 XX、YY、ZZ、XY、YZ、ZX 展开成对称矩阵，单位为 kbar，压缩为正。`ISIF=0` 或 `1` 时不提供完整应力矩阵。 |
| <!-- feature-area:Calculation status --><!-- parsing-basis:Calculation status -->计算状态 | [EDIFF](https://vasp.at/wiki/EDIFF)、[EDIFFG](https://vasp.at/wiki/EDIFFG)、`reached required accuracy`、计时和错误信息 | 电子收敛和作业终止缺少明确标记时为 `None`。负的 `EDIFFG` 给出最大力的阈值，正值给出能量变化的阈值。几何优化是否收敛以程序输出为准。CPU 时间和经过时间以秒记录。 |

<!-- parsing-basis:end -->

如果同时提供了 `ZVAL`、各类原子数和 [NELECT](https://vasp.at/wiki/NELECT)，
读取器用总价电子数减去 `NELECT` 计算晶胞电荷。整数电荷写入 `frame.charge`，
分数电荷保存在 `frame.model_chemistry.options["cell_charge"]`。
此格式只支持读取，不提供 OUTCAR 写出、能带或态密度解析。
