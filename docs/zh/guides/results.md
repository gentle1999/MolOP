# 读取计算结果

解压[上手示例包](../../assets/examples/quickstart.zip)，在包含 `jobs/` 的目录运行下列代码。
只解析一次，按需要读取不同帧的能量、振动、轨道和布居。

## 结构、电荷与多重度

```python
from molop import AutoParser

batch = AutoParser("jobs/*", n_jobs=1)
for job in batch:
    frame = job[-1]
    print(job.filename, frame.frame_id, len(frame.atoms), frame.charge, frame.multiplicity)
```

??? example "文件名、末帧编号、原子数、电荷和自旋多重度"

    ```text
    OUTCAR 1 3 0 1
    cp2k_water.out 0 3 0 1
    cu_ts.log 12 46 0 1
    mn_complex_sp.log 0 32 1 1
    psi4_water.out 5 3 0 1
    pyscf_water.out 6 3 0 1
    water_mp2.out 0 3 0 1
    xtb_opt.out 0 13 0 2
    ```

`frame.atoms` 按原子顺序保存原子序数，`coords` 的每一行是对应原子的笛卡尔坐标。
以 VASP 末帧为例，`cell` 的三行是三个晶格矢量。Pint 的 `m_as` 把长度换算为 Å。

```python
crystal = batch["jobs/OUTCAR"][-1]
print(crystal.atoms)
print(crystal.coords.m_as("angstrom").round(3).tolist())
print(crystal.cell.m_as("angstrom").round(3).tolist())
```

??? example "原子序数、坐标和晶格矢量"

    ```text
    [22, 8, 8]
    [[0.01, 0.01, 0.0], [2.275, 2.495, 0.0], [0.245, 2.495, 2.0]]
    [[4.1, 0.0, 0.0], [0.5, 5.0, 0.0], [0.0, 0.0, 4.0]]
    ```

## 最终能量

```python
for job in batch:
    energy = job[-1].energies
    if energy is not None and energy.total_energy is not None:
        print(job.filename, round(energy.total_energy.m_as("hartree"), 6))
```

??? example "末帧总能量（hartree）"

    ```text
    OUTCAR -0.707792
    cp2k_water.out -17.217682
    cu_ts.log -1614.78325
    mn_complex_sp.log -2182.472195
    psi4_water.out -74.965901
    pyscf_water.out -74.965901
    water_mp2.out -74.999375
    xtb_opt.out -25.324457
    ```

`total_energy` 选择当前容器中优先级最高的可用总能量。能量单位统一后仍需核对体系和理论方法。
要区分不同能量项，可以查找含 `mp2_energy` 的末帧，分别读取参考能、MP2 相关字段和 CCSD(T) 字段。

```python
for job in batch:
    energy = job[-1].energies
    if energy and energy.mp2_energy is not None:
        print(job.filename)
        print(energy.reference_energy.m_as("hartree"))
        print(energy.mp2_energy.m_as("hartree"))
        print(energy.ccsd_t_energy)
```

??? example "文件名和三个能量字段（hartree）"

    ```text
    mn_complex_sp.log
    -2180.78848151
    -2182.472195
    None
    water_mp2.out
    -74.96357424008319
    -74.999374598
    None
    ```

这两份文件都填充了 `mp2_energy`。锰配合物使用双杂化泛函，判断计算方法时还需要查看原始任务设置。

安装 Seaborn 后，在解析得到的文件对象上调用 `job.draw_energy_curve(unit="kcal/mol")`，
可以按帧绘制绝对总能量。单位还可以选 `kJ/mol`、`hartree` 或 `eV`。
绘图会跳过总能量缺失或非有限的帧，保留其余帧的原始编号。

## 热化学

按帧筛选热化学结果，即使后续还有其他计算步骤，也能读到记录零点振动能 `ZPVE` 的帧。

```python
for frame in batch.filter_state("thermal", mode="frame", n_jobs=1):
    thermal = frame.thermal_informations
    if thermal.ZPVE is not None:
        print(frame.filename, frame.frame_id, round(thermal.ZPVE.m_as("kcal/mol"), 3))
```

??? example "零点振动能（kcal/mol）"

    ```text
    cu_ts.log 12 238.386
    psi4_water.out 5 15.298
    pyscf_water.out 6 15.292
    ```

其他常用字段包括热校正 `TCE/TCH/TCG`、内能 `U_0/U_T`、焓 `H_T`、吉布斯自由能 `G_T`、熵 `S` 和热容 `C_V`。
读取前检查温度、压力和字段的单位。

## 频率、虚频与振动模式

```python
for job in batch:
    modes = job[-1].vibrations
    if modes is None:
        continue
    frequencies = modes.frequencies.m_as("cm^-1")
    print(job.filename, len(frequencies), modes.num_imaginary, frequencies.min().round(2))

modes = batch["jobs/cu_ts.log"][-1].vibrations
print(modes.frequencies.m_as("cm^-1")[modes.imaginary_idxs])
print(modes.vibration_modes[0].m_as("angstrom").shape)
```

??? example "模式数、虚频数和最低频率（cm⁻¹），以及铜配合物的虚频与位移形状"

    ```text
    cu_ts.log 132 1 -246.27
    psi4_water.out 3 0 2170.04
    pyscf_water.out 3 0 2170.0
    [-246.2736]
    (46, 3)
    ```

铜配合物的第一个模式就是虚频，位移数组按 46 个原子排列，每个原子有三个分量。
通常应按 `imaginary_idxs` 查找虚频。它也会收录源文件明确标记为虚频、数值却因舍入显示为零的模式。
确认候选时还需要[核对位移方向](../tutorials/transition-states.md)。

## 分子轨道

```python
for job in batch:
    orbitals = job[-1].molecular_orbitals
    if orbitals is None or orbitals.HOMO_LUMO_gap is None:
        continue
    print(job.filename, round(orbitals.HOMO_LUMO_gap.m_as("eV"), 3))
```

??? example "HOMO–LUMO 能隙（eV）"

    ```text
    cu_ts.log 3.91
    mn_complex_sp.log 8.736
    psi4_water.out 26.515
    pyscf_water.out 26.514
    water_mp2.out 26.979
    xtb_opt.out 2.086
    ```

单独的轨道能量在 `HOMO_energy` 和 `LUMO_energy` 中。占据数在 `alpha_occupancies` 中，
开壳层结果还可能包含 `beta_energies` 和 `beta_occupancies`。
轨道系数需要查看 `frame.wavefunction`，必要时读取[附加文件](parsing.md#sidecars)。

## 原子布居

```python
for job in batch:
    populations = job[-1].charge_spin_populations
    if populations and "mulliken_charges" in populations.population_names:
        charges = populations["mulliken_charges"].values
        print(job.filename, len(charges), charges[:3])
```

??? example "Mulliken 电荷数目与前三个值"

    ```text
    cp2k_water.out 3 [-0.218132, 0.109066, 0.109066]
    cu_ts.log 46 [-0.065911, 0.602356, -0.173587]
    mn_complex_sp.log 32 [-0.037113, -0.298456, 0.004809]
    water_mp2.out 3 [-0.361722, 0.180857, 0.180866]
    xtb_opt.out 13 [-0.113, 0.237, 0.242]
    ```

布居方案由源文件决定。先看 `population_names`，再按名称取出 `values`。
其他名称包括 `lowdin_charges`、`hirshfeld_charges`、`mulliken_spins`、`cm5_charges`、`npa_charges` 和 `esp_charges`。

## 偶极矩与极化率

```python
for job in batch.filter_by_codec_id("g16log", n_jobs=1):
    response = job[-1].polarizability
    if response and response.dipole is not None:
        print(job.filename, response.dipole.m_as("debye").round(3).tolist())
        if response.polarizability_tensor is not None:
            print(response.polarizability_tensor.m_as("bohr**3").tolist())
```

??? example "偶极矩分量（D）与极化率张量分量（bohr³）"

    ```text
    cu_ts.log [4.29, -3.195, -4.302]
    [229.495, -0.547384, 210.91, 4.99129, -2.21616, 174.589]
    mn_complex_sp.log [-15.061, -1.664, 0.133]
    ```

两份 Gaussian 日志都有偶极矩，只有铜配合物的日志提供极化率张量。

根据格式和打印区段，还可能有 `isotropic_polarizability`、`anisotropic_polarizability`、
`quadrupole` 及更高多极矩。

## NMR

本批次的末帧都没有 NMR 结果。换成自己的数据时，可以用下面的循环读取各向同性屏蔽值和 J 耦合。

```python
with_nmr = [job for job in batch if job[-1].nmr is not None]
print(len(with_nmr))
for job in with_nmr:
    nmr = job[-1].nmr
    for tensor in nmr.shielding_tensors:
        if tensor.isotropic is not None:
            print(tensor.atom_index, tensor.isotropic.m_as("ppm"))
    if nmr.spin_spin_coupling_j is not None:
        coupling_hz = nmr.spin_spin_coupling_j.m_as("Hz")
```

??? example "含 NMR 结果的末帧数"

    ```text
    0
    ```

部分 FCHK 文件只有约化耦合 `spin_spin_coupling_k`，缺少换算 J 所需的同位素信息。

## 优化与终止状态

```python
for job in batch:
    frame = job[-1]
    print(job.filename, job.is_error, frame.is_normal, frame.is_optimized, frame.is_TS)
```

??? example "文件错误状态，以及末帧的正常、优化和过渡态状态"

    ```text
    OUTCAR False True True False
    cp2k_water.out False True False False
    cu_ts.log False True False True
    mn_complex_sp.log False True False False
    psi4_water.out False True False False
    pyscf_water.out None True False False
    water_mp2.out False True False False
    xtb_opt.out False True True False
    ```

文件和帧的状态可以不同。`pyscf_water.out` 末帧有 SCF 收敛记录，文件的终止状态仍然未知。

需要明确的终止记录时，在 `frame.status` 存在的前提下查看 `frame.status.normal_terminated`。
证据不足时，`is_error` 和 `is_normal` 可能均为 `None`。缺少优化状态时 `is_optimized` 为
`False`，缺少频率时 `is_TS` 为 `False`。

处理优化轨迹时，`job.closest_optimized_frame` 与 `job.sort_by_optimization` 的首帧一致。
两者都跳过没有优化状态的帧，优先选择已收敛的帧。若所有帧都没有优化状态，
`closest_optimized_frame` 会抛出 `ValueError`。既未确认收敛又没有可用阈值的帧排在最后。
同组内依次比较未通过的指标数和有可用阈值的指标数，前者越少越好，后者越多越好。
若仍相同，MolOP 将各指标的绝对值除以对应的有效阈值，从最大的比值开始逐项比较，
比值越小越好。最后按默认单位比较各项指标的绝对值。完全相同时保留文件顺序。

## 下一步

- [按科学性质查找字段](../reference/model_fields.md)
- [格式支持概览](../reference/format_support.md)
- [批量汇总](batch.md)
