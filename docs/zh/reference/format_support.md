# 格式支持

<!-- format-support-overview -->

本页概览 MolOP 内置格式支持。每个具体格式的独立页面会说明可读取或写出的信息、
支持范围和已知边界；这些覆盖声明会在测试中与已注册 codec 保持同步。

=== "按工作流选择"

    - 结构文件从 [`xyz`](formats/xyz.md)、[`sdf`](formats/sdf.md) 或 [`smi`](formats/smi.md) 开始。
    - 计算输入使用 [`gjf`](formats/gjf.md)、[`orcainp`](formats/orcainp.md)、[`qcheminp`](formats/qcheminp.md)、[`psi4inp`](formats/psi4inp.md)。
    - 计算结果使用 [`g16log`](formats/g16log.md)、[`g16fchk`](formats/g16fchk.md)、
      [`orcaout`](formats/orcaout.md)、[`psi4out`](formats/psi4out.md)、[`psi4fchk`](formats/psi4fchk.md)、[`pyscfout`](formats/pyscfout.md)、[`qchemout`](formats/qchemout.md)、
      [`qchemfchk`](formats/qchemfchk.md) 或 [`xtbout`](formats/xtbout.md)。
    - ORCA 附加文件使用 [`orcahess`](formats/orcahess.md) 或 [`orcajson`](formats/orcajson.md)。
    - [`gxtbout`](formats/gxtbout.md) 读取独立版 g-xTB，[`xtbaux`](formats/xtbaux.md) 读取 xTB 和 g-xTB 附加文件。
    - 读写波函数文件使用 [`molden`](formats/molden.md) 或 [`wfn`](formats/wfn.md)。
    - 用 [`cube`](formats/cube.md) 读写轨道、密度和静电势网格。
    - 需要从已解析数据生成 Gaussian-like 文本时使用 [`fakeg`](formats/fakeg.md)。

=== "按扩展名选择"

    扩展名只用于提供候选 reader。`.out` 和 `.log` 可能属于不同 QM 输出格式，最终 reader
    仍由内容探测决定。完整的扩展名到 codec 映射见下表。

| 分组 | 格式 | 概要 |
| ---- | ---- | ---- |
| 结构格式 | [`xyz`](formats/xyz.md), [`sdf`](formats/sdf.md), [`smi`](formats/smi.md), [`cml`](formats/cml.md) | 坐标/分子图结构读取与渲染。 |
| QM 输入格式 | [`gjf`](formats/gjf.md), [`orcainp`](formats/orcainp.md), [`qcheminp`](formats/qcheminp.md), [`psi4inp`](formats/psi4inp.md) | 读写 Gaussian、ORCA、Q-Chem 和 Psi4 的输入文件。 |
| QM 输出格式 | [`g16log`](formats/g16log.md), [`g16fchk`](formats/g16fchk.md), [`psi4out`](formats/psi4out.md), [`psi4fchk`](formats/psi4fchk.md), [`pyscfout`](formats/pyscfout.md), [`qchemout`](formats/qchemout.md), [`qchemfchk`](formats/qchemfchk.md), [`orcaout`](formats/orcaout.md), [`orcahess`](formats/orcahess.md), [`orcajson`](formats/orcajson.md), [`engrad`](formats/engrad.md), [`xtbout`](formats/xtbout.md), [`fakeg`](formats/fakeg.md), [`gxtbout`](formats/gxtbout.md), [`xtbaux`](formats/xtbaux.md), [`molden`](formats/molden.md), [`wfn`](formats/wfn.md), [`cube`](formats/cube.md) | 读取量化结果和附加文件，读写波函数和实空间网格，支持从 Gaussian 输出生成 Gaussian-like 文本。 |
| 特殊 reader | [OpenBabel fallback](formats/openbabel-fallback.md) | 通过 OpenBabel 兼容格式 fallback 读取未知扩展名文件。 |

| 格式 ID | 常用扩展名 | 读取 | 写入 | 支持详情 |
| ------- | ---------- | ---- | ---- | -------- |
| `xyz` | `.xyz` | 是 | 是 | [XYZ](formats/xyz.md) |
| `sdf` | `.sdf`, `.sd`, `.mol` | 是 | 是 | [SDF/MOL](formats/sdf.md) |
| `smi` | `.smi`, `.txt` | 是 | 是 | [SMILES](formats/smi.md) |
| `gjf` | `.gjf`, `.gif`, `.com`, `.gau`, `.gjc` | 是 | 是 | [Gaussian 输入](formats/gjf.md) |
| `g16log` | `.log`, `.out`, `.g16`, `.gal`, `.irc`, `.gau`, `.g98`, `.fakeg` | 是 | 否 | [Gaussian 输出](formats/g16log.md) |
| `g16fchk` | `.fchk`, `.fch`, `.fck` | 是 | 否 | [Gaussian 格式化检查点](formats/g16fchk.md) |
| `qchemout` | `.out`, `.log`, `.qcout`, `.qout`, `.qchemout` | 是 | 否 | [Q-Chem 输出](formats/qchemout.md) |
| `qchemfchk` | `.fchk`, `.fch`, `.fck` | 是 | 否 | [Q-Chem 格式化检查点](formats/qchemfchk.md) |
| `psi4out` | `.out`, `.log`, `.dat`, `.psi4out` | 是 | 否 | [Psi4 输出](formats/psi4out.md) |
| `psi4fchk` | `.fchk`, `.fch`, `.fck` | 是 | 否 | [Psi4 格式化检查点](formats/psi4fchk.md) |
| `pyscfout` | `.out`, `.log`, `.pyscfout`, `.stdout` | 是 | 否 | [PySCF 输出](formats/pyscfout.md) |
| `orcainp` | `.inp` | 是 | 是 | [ORCA 输入](formats/orcainp.md) |
| `qcheminp` | `.in`, `.inp`, `.qcin`, `.qin`, `.qchem`, `.qcheminp` | 是 | 是 | [Q-Chem 输入](formats/qcheminp.md) |
| `psi4inp` | `.dat`, `.in`, `.inp`, `.psi4`, `.psithon`, `.psi4inp` | 是 | 是 | [Psi4 输入](formats/psi4inp.md) |
| `orcaout` | `.out`, `.log`, `.orcaout` | 是 | 否 | [ORCA 输出](formats/orcaout.md) |
| `orcahess` | `.hess` | 是 | 否 | [ORCA Hessian 与振动](formats/orcahess.md) |
| `orcajson` | `.json` | 是 | 否 | [ORCA 波函数 JSON](formats/orcajson.md) |
| `engrad` | `.engrad` | 是 | 否 | [能量与梯度](formats/engrad.md) |
| `xtbout` | `.out`, `.log`, `.xtbout` | 是 | 否 | [xTB 输出](formats/xtbout.md) |
| `gxtbout` | `.out`, `.log`, `.gxtbout`, `.gxtb` | 是 | 否 | [独立版 g-xTB](formats/gxtbout.md) |
| `xtbaux` | `hessian`, `gradient`, `vibspectrum`, `.json` | 是 | 否 | [xTB 和 g-xTB 附加文件](formats/xtbaux.md) |
| `molden` | `.molden`, `.moldeninput`, `.moldenin`, `.mld`, `.molf`, `.molden.input`, `.molden.inp` | 是 | 是 | [Molden 波函数与振动](formats/molden.md) |
| `wfn` | `.wfn` | 是 | 是 | [WFN 波函数](formats/wfn.md) |
| `cube` | `.cube`, `.cub` | 是 | 是 | [Cube 实空间网格](formats/cube.md) |
| `cml` | `.cml` | 否 | 是 | [CML writer](formats/cml.md) |
| `fakeg` | `.fakeg` | 否 | 是 | [Gaussian-like renderer](formats/fakeg.md) |
| OpenBabel fallback | 未知扩展名或 OpenBabel 支持的扩展名 | 是 | 否 | [OpenBabel fallback](formats/openbabel-fallback.md) |

!!! note
    扩展名并不总是唯一对应格式。例如 `.out` 和 `.log` 可能是 ORCA、xTB 或
    Gaussian 输出；`.gau` 也可能是 Gaussian 输入或输出。Reader 选择会先给出扩展名候选，
    再执行内容检查；不匹配的 reader 必须抛出 `FormatMismatchError`，以便继续尝试下一个候选。
