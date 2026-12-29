# CP2K Quickstep 输出

<!-- format-support:cp2kout -->

用 `AutoFileParser("water.out")` 读取 CP2K 主日志。只读格式 `cp2kout` 支持
`.out`、`.log`、`.stdout` 和 `.cp2kout`。从输入文件读取计算设置和初始坐标的方法见
[CP2K 输入](cp2kinp.md)。

下例读取水分子的 `RUN_TYPE ENERGY_FORCE` 计算结果。

解压[格式样例包](../../../assets/examples/format-examples.zip)，进入 `cp2k/` 目录运行示例。

```python
from molop import AutoFileParser

frame = AutoFileParser("water.out")[-1]
print(frame.atoms)
print(round(frame.energies.total_energy.m_as("hartree"), 8))
print(frame.forces.shape)
print(frame.status.scf_converged, frame.status.normal_terminated)
```

??? example "输出示例"

    ```text
    [8, 1, 1]
    -17.21768247
    (3, 3)
    True True
    ```

## 将坐标与能量对应起来

每次能量求值单独占一帧。几何优化结束时，程序可能在极小点重新计算一次能量，却没有再次打印力。使用前请检查 `frame.forces`。如果某一步缺少坐标，`frame.atoms` 为空，解析器也不填入该步的原子力和布居。

读取几何优化或分子动力学日志时，可用 `AutoFileParser("geo.out", sidecars=True)` 在日志同目录查找 `PROJECT-pos-1.xyz`。其中 `PROJECT` 来自日志中的项目名。也可以用 `sidecars="geo-pos-2.xyz"` 指定其他轨迹。轨迹可省略初始求值，其余步号须连续，能量和原子顺序须与日志相符。每十步才输出一次的轨迹无法直接关联。

## 解析依据

<!-- parsing-basis:start -->

单位和字段定义见 [CP2K 计算指南](https://manual.cp2k.org/trunk/getting-started/first-calculation.html)和[公共数据模型](../data_model.md)。

| 数据 | 源记录 | 解释 |
| --- | --- | --- |
| <!-- feature-area:Quickstep results --><!-- parsing-basis:Quickstep results -->Quickstep 结果 | `Total FORCE_EVAL`、`ATOMIC COORDINATES`、`ATOMIC FORCES`、晶格矢量、Mulliken 与 Hirshfeld 布居表、SCF 和程序运行消息 | 总能量换算为 hartree，坐标换算为 Å，力保留原符号。`charge_spin_populations` 按表头区分净电荷和自旋矩。SCF 收敛与程序正常结束分别判断，缺少依据的标志为 `None`。 |
| <!-- feature-area:Optimization and stress --><!-- parsing-basis:Optimization and stress -->优化与应力 | [几何收敛条件](https://manual.cp2k.org/trunk/CP2K_INPUT/MOTION/GEO_OPT.html)与[应力张量](https://manual.cp2k.org/trunk/CP2K_INPUT/FORCE_EVAL/PRINT/STRESS_TENSOR.html) | 即使程序最后又单独计算了一次能量，`job.geometry_optimization_status` 仍保留优化器给出的结论。位移用 bohr，梯度用 hartree/bohr。`frame.stress` 保存以 kbar 为单位的三行笛卡尔分量，保留原符号。 |
| <!-- feature-area:Position trajectories --><!-- parsing-basis:Position trajectories -->位置轨迹 | [位置轨迹](https://manual.cp2k.org/trunk/CP2K_INPUT/MOTION/PRINT/TRAJECTORY.html)的 XYZ 注释含 `i`、可选的 `time` 和 `E` | 日志有步号时逐步核对。各步能量误差须在 10⁻⁸ hartree 以内。若日志也打印了坐标，还需核对坐标。`sidecar_sources` 记录轨迹来源。 |

<!-- parsing-basis:end -->
