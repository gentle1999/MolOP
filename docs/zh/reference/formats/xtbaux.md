# xTB 与 g-xTB 附加文件

<!-- format-support:xtbaux -->

附加文件可以单独读，也可以按需并入 [xTB](xtbout.md) 或[独立版 g-xTB](gxtbout.md)
的标准输出。`xtbaux` 只提供读取。文件仅包含性质时，`frame.atoms` 为空。
若能从数组推断原子数，可查看 `source_atom_count`。

解压[格式样例包](../../../assets/examples/format-examples.zip)，进入 `xtb/` 目录运行示例。

```python
from molop import AutoFileParser

h = AutoFileParser("calc/hessian")[0]
print(h.source_atom_count, h.hessian.shape)
print(h.hessian.m_as("hartree / bohr**2")[0, 0])

frame = AutoFileParser("calc/xtb.out", sidecars=True, capture_source_evidence=True)[-1]
print(sorted(source.kind for source in frame.sidecar_sources))
```

??? example "输出示例"

    水分子的 Hessian 有 9 行。最后一行取决于同一目录下的附加文件。
    `frame.sidecar_sources` 的每一项还提供文件路径 `path` 和哈希值 `sha256`。

    ```text
    3 (9, 9)
    0.4862668064
    ['charges', 'g98', 'hessian', 'molden', 'vibspectrum', 'wbo', 'xyz']
    ```

## 指定附加文件

默认只读传入的文件。`sidecars=True` 会在日志目录内按计算任务查找文件。
指定了 `--namespace job` 时查找 `job.hessian` 等名称。否则优先查找带日志主文件名的
文件，例如 `water.out` 对应 `water.hessian`，再查找 `hessian`。多个计算共用目录时，
建议列出具体文件。相对路径从日志所在目录开始解析，也可使用绝对路径。

```python
from molop import AutoFileParser

frame = AutoFileParser("calc/xtb.out", sidecars=["vibspectrum", "g98.out", "hessian"])[-1]
print(frame.vibrations.frequencies, frame.hessian.shape)
```

??? example "输出示例"

    带有三个振动模式的水分子计算结果如下。

    ```text
    [1602.7636 3617.0268 3673.3932] reciprocal_centimeter (9, 9)
    ```

命令行也可用 `--sidecars` 自动查找文件，或重复使用 `--sidecar PATH`
指定路径。下面两条命令分别展示这两种用法。

```bash
molop parse calc/xtb.out --sidecars --report
molop parse calc/xtb.out --sidecar hessian --sidecar g98.out --report
```

??? example "输出示例"

    报告的前三行将合并结果计为一份输入文件，并显示绝对路径。
    后续行列出计算阶段、附加文件以及各文件补充和核对的字段。

    ```text
    total=1  succeeded=1  failed=0
    status  format  path                       message
    ok      xtbout  /work/calc/xtb.out
    ```

合并要求磁盘上的单次计算。拼接日志可用 `only_last_frame=True` 选取最后一次计算。
合并时核对已有的原子数、顺序、坐标、总能量、轨道和频率等信息。出现冲突会报错。
`hessian` 本身没有元素、坐标或任务标识，维度一致不能保证来源相同。
`capture_source_evidence=True` 会为每份采用的附加文件记录 SHA-256。

## 选择文件

| 文件 | 可读取的结果 |
| --- | --- |
| `xtbopt.log`、`xtbopt.xyz`、`xtbhess.xyz`、`coord` | 优化轨迹各步、最终构型或坐标。单独读取 `xtbopt.log` 可获取完整轨迹。 |
| `gradient`、[`*.engrad`](engrad.md)、`energy` | 坐标、梯度取负得到的力或总能量，按文件实际提供的内容保存。 |
| `hessian`、`.hess`（含 `$hessian`） | 源原子顺序下的 `(3N, 3N)` 笛卡尔矩阵。 |
| `vibspectrum`、`vibspec` | 频率、IR 强度，以及有明确单位的 Raman 活性和散射截面。 |
| `g98.out` | 由 [Gaussian 日志](g16log.md)入口读取频率和振型。 |
| `charges`、`wbo`、`xtbout.json` | 电荷、稀疏键级、偶极矩、原子多极矩、轨道能量与占据数、振动数组等。 |
| `ceh.charges` | CEH 电荷单独保存在 `ceh_charges`。 |
| `xtblmoinfo`、`lmocent.coord` | 用于 xTB-IFF 的局域轨道中心。前者还含中心类型、前线能级和原子布居。 |
| `gfnff_charges`、`gfnff_lists.json` | GFN-FF 的 EEQ 电荷。JSON 中还可读取总能量和梯度范数。 |
| `molden.input`、`*.molden`、`*.wfn` | 自动查找时优先选取一份 [Molden](molden.md) 文件。找不到时再读取与日志同名或带指定命名空间的 [WFN](wfn.md) 文件，提取基组与轨道系数。 |
| `*.cube`、`*.cub` | 附加一份与日志同名或带指定命名空间的 [Cube 网格](cube.md)。单独读取网格时用 `cube`。 |

若波函数文件只包含占据轨道，`frame.wavefunction.coefficients` 只保存这些轨道的系数。
日志里的虚轨道能级仍可从 `frame.molecular_orbitals` 读取。读取器会逐个核对两份文件
共有的轨道能量和占据数。

读取无标题数表和局域轨道中心文件时，请保留原文件名。
普通的 `.xyz` 仍交给 XYZ 读取器。二进制重启文件不在支持范围内。

使用 `--lmo` 时，`frame.localized_orbitals` 保存日志中的类型、Fock 矩阵对角元、
中心坐标和原子贡献（索引从 0 开始）。`frame.lmo_info` 保存附加文件中的中心。
[xTB 对孤对中心的显示位置做了调整](https://github.com/grimme-lab/xtb/blob/v6.7.1/src/local.f90#L572-L612)，
两处坐标可能不同。

用 `AutoFileParser("lmocent.coord")` 读取时，MolOP 根据文件名将末尾连续的 `He` 行
识别为轨道中心。相同的内容也符合普通 `$coord` 坐标格式。没有文件名时，
`AutoTextParser` 和 `AutoBytesParser` 会将所有 `He` 行保留为氦原子。
如果真实原子列表以氦结尾，可直接读取 `xtblmoinfo`，或在读取主日志时同时指定
`xtblmoinfo` 和 `lmocent.coord`。前者提供的原子数可以确定轨道中心的起始行。

若 `xtbout.json` 含有原子多极矩，可从 `frame.atomic_dipole_moments` 读取
`x, y, z` 三个分量（e·bohr），从 `frame.atomic_quadrupole_moments` 读取
`xx, xy, yy, xz, yz, zz` 六个分量（e·bohr²）。顺序与
[xTB 的原子多极矩定义](https://github.com/grimme-lab/xtb/blob/v6.7.1/src/aespot.f90#L90-L91)一致。

单独运行 PTB 时，`xtbout.json` 中的 `source_orbital_count` 可以大于实际写出的
轨道数。[xTB 的 PTB 输出程序](https://github.com/grimme-lab/xtb/blob/v6.7.1/src/main/json.F90#L258-L276)
最多写到 HOMO 之后的第八个轨道。合并时保留日志中另外列出的能级，中间缺失的能级
保持未知。PTB 的零能量占位值不会用作总能量。
`frame.shell_charges` 按原子存放 JSON 中的壳层电荷。日志中打印的壳层布居则保存在
`frame.charge_spin_populations.populations["mulliken_charges"].metadata["shell_populations"]`。

## 解析依据

<!-- parsing-basis:start -->

字段和单位见[公共数据模型](../data_model.md)。文件约定见 [xTB 命令行手册](https://github.com/grimme-lab/xtb/blob/v6.7.1/man/xtb.1.adoc) 和 [Hessian 计算说明](https://xtb-docs.readthedocs.io/en/latest/hessian.html)。

| 数据 | 文件中的记录 | 读取规则 |
| --- | --- | --- |
| <!-- feature-area:Coordinates and derivatives --><!-- parsing-basis:Coordinates and derivatives -->坐标与导数 | `$coord`、`$grad`、`$energy`、`$hessian`、`engrad`、XYZ 注释 | 按源单位处理坐标，力用 Hartree/bohr，Hessian 用 Hartree/bohr²。拒绝不完整或非对称的 Hessian。 |
| <!-- feature-area:Vibrational data --><!-- parsing-basis:Vibrational data -->振动 | `$vibrational spectrum`、`vibspec`、`g98.out` | 线性分子通常投影 5 个自由度，非线性分子通常投影 6 个。负频率和对应强度、位移保持对齐。 |
| <!-- feature-area:Electronic data --><!-- parsing-basis:Electronic data -->电子性质 | `charges`、`wbo`、`xtbout.json` | 电荷按原子顺序排列，稀疏键级对称展开，未打印的原子对保持未知。JSON 轨道能量由 eV 转为 Hartree。 |
| <!-- feature-area:Source matching --><!-- parsing-basis:Source matching -->来源匹配 | `program call`、`--namespace`、显式路径 | 优先保留主日志坐标。相符的频率和光谱记录可以补足输出精度，文件来源见 `sidecar_sources`。 |

<!-- parsing-basis:end -->
