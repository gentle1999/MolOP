# 按科学性质查找字段

容器职责、字段关系和跨程序比较规则见[数据容器与跨 QM 语义](data_model.md)。

从 `frame = AutoParser(path)[0][-1]` 开始，按要提取的科学结果定位公共字段。

## 快速索引

| 结果 | 存在性检查 | 主要字段 | 常用单位 |
| --- | --- | --- | --- |
| 结构 | `len(frame.atoms) > 0` | `atoms`, `coords`, `rdmol` | angstrom |
| [周期结构](periodic.md) | `getattr(frame, "periodic_structure", None) is not None` | `periodic_cell`, `fractional_coords`, `periodic_bonds`, `periodic_topology` | 晶格矢量用 Å，分数坐标无量纲 |
| 电荷/多重度 | 直接读取 | `charge`, `multiplicity` | 无量纲 |
| 能量 | `frame.energies is not None` | `total_energy`, `reference_energy`, `mp2_energy`, `ccsd_t_energy` | hartree |
| 热化学 | `frame.thermal_informations is not None` | `ZPVE`, `U_T`, `H_T`, `G_T`, `S`, `C_V` | 字段自带单位 |
| 频率 | `frame.vibrations is not None` | `frequencies`, `num_imaginary`, `vibration_modes` | cm^-1, angstrom |
| 分子轨道 | `frame.molecular_orbitals is not None` | `HOMO_energy`, `LUMO_energy`, `HOMO_LUMO_gap`, `alpha_occupancies`, `beta_occupancies` | hartree，可转 eV |
| 原子布居 | `frame.charge_spin_populations is not None` | `population_names`, `populations[name].values` | 无量纲 |
| 偶极/极化率 | `frame.polarizability is not None` | `dipole`, `polarizability_tensor`, `quadrupole` | debye, bohr^3 |
| NMR | `frame.nmr is not None` | `shielding_tensors`, `spin_spin_coupling_j`, `spin_spin_coupling_k` | ppm, Hz |
| 波函数 | `frame.wavefunction is not None` | `basis`, `coefficients`, `occupations`, `orientation` | 见[波函数数据](data_model.md) |
| [标量网格](formats/cube.md) | `frame.grid is not None` | `origin`, `axes`, `values`, `kind`, `channel_ids` | 按网格几何与场类型核对 |
| 力/Hessian | 分别检查 `frame.forces` 和 `frame.hessian` | `forces`, `hessian` 及 axis metadata | hartree/bohr 等 |
| 状态 | 直接读取 | `is_normal`, `is_error`, `is_optimized`, `is_TS` | `True`、`False` 或 `None` |

`rdmol` 是受保护的 RDKit 图副本：修改 `frame.rdmol` 返回对象不会修改 frame 的缓存。需要编辑
结构时应修改 `atoms`、`coords` 或显式拓扑字段；这些修改会使派生拓扑和 SMILES 缓存失效。

## 单位化数值

下载 [ORCA 水分子单点计算文件](../../assets/examples/water_mp2.out)到当前目录。

```python
from molop import AutoParser

frame = AutoParser("water_mp2.out", n_jobs=1)[0][-1]
energy = frame.energies.total_energy
print(energy.m_as("hartree"))

if frame.vibrations is None:
    print("No frequency data")
else:
    print(frame.vibrations.frequencies.m_as("cm^-1"))
coords = frame.coords.m_as("angstrom")
```

??? example "输出"

    随文档提供的 ORCA 水分子单点样例输出：

    ```text
    -74.999374598107
    No frequency data
    ```

`.m_as(...)` 返回指定单位下的数值或 NumPy 数组。保留 quantity 本身可避免单位信息丢失。

用含频率的[过渡态样例](../../assets/examples/ts_endpoint_additional_sampling.log)查看虚频数及第一个振动频率：

```python
ts_job = AutoParser("ts_endpoint_additional_sampling.log", n_jobs=1)[0]
ts = ts_job[-1]
print(ts.vibrations.num_imaginary, ts.vibrations.frequencies.m_as("cm^-1")[0])
```

??? example "输出"

    ```text
    1 -246.2736
    ```

## 布居是开放集合

```python
populations = frame.charge_spin_populations
if populations:
    for name, series in populations.population_items():
        print(name, series.scheme, series.quantity, series.values[:3])
```

??? example "输出"

    随文档提供的 ORCA 水分子样例包含两种电荷布居方案：

    ```text
    mulliken_charges mulliken charge [-0.361722, 0.180857, 0.180866]
    lowdin_charges lowdin charge [-0.2507, 0.125348, 0.125352]
    ```

`ChargeSpinPopulations` 只有 `populations` 映射，不为每种方案增加固定属性。读取 Mulliken 电荷：

```python
values = populations["mulliken_charges"].values
```

先检查 `population_names`，因为源文件可能只提供 Lowdin、Hirshfeld、CM5、NPA 或 ESP 等方案。

## 帧状态与文件终止状态

ORCA 水分子样例的帧报告了 SCF 收敛，没有单独记录程序终止状态。
Gaussian 过渡态样例的倒数第二帧没有局部状态信息，整个任务仍然正常终止。

```python
print(frame.status.scf_converged, frame.status.normal_terminated, frame.is_normal)
print(ts_job[-2].is_normal, ts_job.status.normal_terminated, ts.is_TS)
```

??? example "输出"

    ```text
    True None True
    None True True
    ```

`is_normal` 和 `is_error` 取决于帧内的 SCF 收敛和终止标记。明确失败的标记优先。
两项都未知时，这两个属性都返回 `None`。判断程序是否正常结束请查看 `job.status.normal_terminated`。
频率和优化判据见[状态与缺失值](data_model.md)。

## 格式能力

字段存在不代表所有格式都能填充它。按格式核对：

- [Gaussian log](formats/g16log.md)
- [Gaussian fchk](formats/g16fchk.md)
- [ORCA output](formats/orcaout.md)
- [xTB output](formats/xtbout.md)
- [完整格式支持概览](format_support.md)

更多可运行代码见[读取计算结果](../guides/results.md)。
