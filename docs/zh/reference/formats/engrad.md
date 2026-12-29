# engrad 能量与梯度

<!-- format-support:engrad -->

[ORCA](orcaout.md) 和 [xTB](xtbout.md) 都可以输出 `.engrad` 文件。
MolOP 可以识别 `job.engrad`，也可直接读取文件名为 `engrad` 的文件。
单独读取时格式 ID 为 `engrad`，`qm_software` 留空。需要计算方法或程序版本时，
用 `AutoFileParser("job.out", sidecars="job.engrad")` 读取主输出和对应的梯度文件。

解压[格式样例包](../../../assets/examples/format-examples.zip)，进入 `xtb/` 目录运行示例。

```python
from molop import AutoFileParser

frame = AutoFileParser("radical.engrad")[0]
print(frame.energies.total_energy.m_as("hartree"))
print(frame.forces.shape)
```

??? example "输出示例"

    每个原子对应三个力分量。

    ```text
    -75.961409123462
    (3, 3)
    ```

`only_extract_structure=True` 只读取原子和坐标。此格式只支持读取。

## 解析依据

<!-- parsing-basis:start -->

[ORCA 手册](https://www.faccts.de/docs/orca/6.1/manual/contents/moleculardynamics/moldyn.html)介绍了 `Dump EnGrad`。字段和单位见[公共数据模型](../data_model.md)。

| 数据 | 文件中的记录 | 读取规则 |
| --- | --- | --- |
| <!-- feature-area:Energy and gradient --><!-- parsing-basis:Energy and gradient -->能量与梯度 | `Number of atoms`、`The current total energy in Eh`、`The current gradient in Eh/bohr`、末尾的原子序数与坐标 | 按源原子顺序将 `3N` 个梯度分量取负得到 `forces`，单位为 `hartree / bohr`。坐标由 bohr 换算为 Å。 |

<!-- parsing-basis:end -->
