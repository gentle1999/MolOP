# 格式支持

<!-- format-support-overview -->

下表列出内置格式。读取列表示 MolOP 能解析该格式，写出列表示该格式可以作为转换目标。
具体能写出哪些格式，取决于帧中的数据和写出参数。

在[格式转换能力矩阵](conversion_matrix.md)中查看必需字段、可选字段和可补充信息的参数。
对实际要写出的帧调用 `frame.check_export(target)` 预检。预检通过后，成键推断、轨道采样等
计算仍需等到 `format_transform` 执行时才能确认结果。

[下载当前版本的格式样例包](../../assets/examples/format-examples.zip)，解压时保留子目录。
例如，根目录下的 `water_mp2.out` 是 ORCA 日志，`qchem/water_mp2.out` 属于另一次计算。
`vasp/` 中的输入和输出也来自不同体系，请分别使用。

=== "按工作流选择"

    - 用 [`xyz`](formats/xyz.md) 读写坐标。需要保留键级和立体化学时，可用
      [`sdf`](formats/sdf.md)、[`smi`](formats/smi.md) 或 [`cml`](formats/cml.md)。
    - 用 [`cp2kinp`](formats/cp2kinp.md) 读写 CP2K 输入，用 [`cp2kout`](formats/cp2kout.md) 读取 Quickstep 结果。
    - [创建 VASP 输入目录](formats/vaspinp.md)时写出 POSCAR 和 INCAR，并用 KPOINTS 或 `KSPACING` 指定采样。
      可从本地文件组装 POTCAR，也可单独写出 [INCAR](formats/incar.md) 或 [KPOINTS](formats/kpoints.md)。
    - 用 [`poscar`](formats/poscar.md), [`xdatcar`](formats/xdatcar.md) 读写 VASP 结构与轨迹，用 [`vaspout`](formats/vaspout.md), [`vasprun`](formats/vasprun.md) 读取离子步结果。
    - 计算输入使用 [`gjf`](formats/gjf.md)、[`orcainp`](formats/orcainp.md)、[`qcheminp`](formats/qcheminp.md)、[`psi4inp`](formats/psi4inp.md)。
    - 计算结果使用 [`g16log`](formats/g16log.md)、[`g16fchk`](formats/g16fchk.md)、
      [`orcaout`](formats/orcaout.md)、[`psi4out`](formats/psi4out.md)、[`psi4fchk`](formats/psi4fchk.md)、[`pyscfout`](formats/pyscfout.md)、[`qchemout`](formats/qchemout.md)、
      [`qchemfchk`](formats/qchemfchk.md) 或 [`xtbout`](formats/xtbout.md)。
    - ORCA 附加文件使用 [`orcahess`](formats/orcahess.md) 或 [`orcajson`](formats/orcajson.md)。
      用 [`engrad`](formats/engrad.md) 读取 ORCA 和 xTB 的能量与梯度。
    - [`gxtbout`](formats/gxtbout.md) 读取独立版 g-xTB，[`xtbaux`](formats/xtbaux.md) 读取 xTB 和 g-xTB 附加文件。
    - 读写波函数文件使用 [`molden`](formats/molden.md) 或 [`wfn`](formats/wfn.md)。
    - 用 [`cube`](formats/cube.md) 读写轨道、密度和静电势网格，也可[从采用高斯基组的波函数计算轨道和密度](formats/cube.md#sampling)。
    - 需要从帧数据生成类 Gaussian 文本时使用 [`fakeg`](formats/fakeg.md)。

=== "按扩展名选择"

    文件名和扩展名决定候选读取器，文件内容帮助区分共用后缀的格式。例如 `.out` 和 `.log`
    可来自多种计算程序。`vasprun.xml` 等保留文件名在自动识别时优先于通用后缀。

| 分组 | 格式 | 概要 |
| ---- | ---- | ---- |
| 结构格式 | [`xyz`](formats/xyz.md), [`sdf`](formats/sdf.md), [`smi`](formats/smi.md), [`cml`](formats/cml.md), [`poscar`](formats/poscar.md), [`xdatcar`](formats/xdatcar.md) | 读写分子结构、周期结构和轨迹。 |
| QM 输入格式 | [`gjf`](formats/gjf.md), [`orcainp`](formats/orcainp.md), [`qcheminp`](formats/qcheminp.md), [`psi4inp`](formats/psi4inp.md), [`cp2kinp`](formats/cp2kinp.md), [`incar`](formats/incar.md), [`kpoints`](formats/kpoints.md), [`vaspinp`](formats/vaspinp.md) | 读写 Gaussian、ORCA、Q-Chem、Psi4 和 CP2K 输入，写出 VASP 控制文件和计算目录。 |
| QM 输出格式 | [`g16log`](formats/g16log.md), [`g16fchk`](formats/g16fchk.md), [`psi4out`](formats/psi4out.md), [`psi4fchk`](formats/psi4fchk.md), [`pyscfout`](formats/pyscfout.md), [`qchemout`](formats/qchemout.md), [`qchemfchk`](formats/qchemfchk.md), [`orcaout`](formats/orcaout.md), [`orcahess`](formats/orcahess.md), [`orcajson`](formats/orcajson.md), [`engrad`](formats/engrad.md), [`xtbout`](formats/xtbout.md), [`fakeg`](formats/fakeg.md), [`gxtbout`](formats/gxtbout.md), [`xtbaux`](formats/xtbaux.md), [`molden`](formats/molden.md), [`wfn`](formats/wfn.md), [`cube`](formats/cube.md), [`cp2kout`](formats/cp2kout.md), [`vaspout`](formats/vaspout.md), [`vasprun`](formats/vasprun.md) | 读取量化结果和附加文件，读写波函数和实空间网格，从具备几何与电子态信息的帧生成类 Gaussian 文本。 |
| 特殊读取器 | [Open Babel 备用读取器](formats/openbabel-fallback.md) | 读取没有匹配到专用读取器的文件，也可按文件头识别 MOL2 和 PDB 文本或字节。 |

| 格式 ID | 文件名和扩展名 | 读取 | 写入 | 支持详情 |
| ------- | ---------- | ---- | ---- | -------- |
| `xyz` | `.xyz` | 是 | 是 | [XYZ](formats/xyz.md) |
| `sdf` | `.sdf`, `.sd`, `.mol` | 是 | 是 | [SDF/MOL](formats/sdf.md) |
| `smi` | `.smi`, `.txt` | 是 | 是 | [SMILES](formats/smi.md) |
| `poscar` | `POSCAR`, `CONTCAR`, `POSCAR.*`, `CONTCAR.*`, `POSCAR-*`, `CONTCAR-*`, `.poscar`, `.contcar`, `.vasp` | 是 | 是 | [VASP POSCAR 与 CONTCAR](formats/poscar.md) |
| `incar` | `INCAR`, `.incar` | 否 | 是 | [VASP INCAR](formats/incar.md) |
| `kpoints` | `KPOINTS`, `.kpoints` | 否 | 是 | [VASP KPOINTS](formats/kpoints.md) |
| `vaspinp` | `.vaspinp` 目录 | 否 | 是 | [VASP 输入目录](formats/vaspinp.md) |
| `xdatcar` | `XDATCAR`, `XDATCAR.*`, `XDATCAR-*`, `.xdatcar` | 是 | 是 | [VASP XDATCAR](formats/xdatcar.md) |
| `cp2kinp` | `.inp`, `.in`, `.cp2k`, `.cp2kinp`, `.restart` | 是 | 是 | [CP2K 输入](formats/cp2kinp.md) |
| `cp2kout` | `.out`, `.log`, `.cp2kout`, `.stdout` | 是 | 否 | [CP2K 输出](formats/cp2kout.md) |
| `vaspout` | `OUTCAR`, `OUTCAR.*`, `OUTCAR-*`, `.outcar`, `.vaspout`, `.out`, `.log` | 是 | 否 | [VASP OUTCAR](formats/vaspout.md) |
| `vasprun` | `vasprun.xml`, `vasprun.xml-*`, `.xml`, `.vasprun` | 是 | 否 | [VASP vasprun.xml](formats/vasprun.md) |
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
| `engrad` | `engrad`, `.engrad` | 是 | 否 | [能量与梯度](formats/engrad.md) |
| `xtbout` | `.out`, `.log`, `.xtbout`, `.gxtbout` | 是 | 否 | [xTB 输出](formats/xtbout.md) |
| `gxtbout` | `.out`, `.log`, `.gxtbout`, `.gxtb` | 是 | 否 | [独立版 g-xTB](formats/gxtbout.md) |
| `xtbaux` | `.hessian`, `.hess`, `.gradient`, `.energy`, `.coord`, `.vibspectrum`, `.vibspec`, `.charges`, `.gfnff_charges`, `.wbo`, `.xtblmoinfo`, `.xtbopt.xyz`, `.xtbhess.xyz`, `.xtbopt.log`, `.json` | 是 | 否 | [xTB 和 g-xTB 附加文件](formats/xtbaux.md) |
| `molden` | `molden`, `molden.inp`, `molden.input`, `.molden`, `.moldeninput`, `.moldenin`, `.mld`, `.molf`, `.molden.input`, `.molden.inp` | 是 | 是 | [Molden 波函数与振动](formats/molden.md) |
| `wfn` | `.wfn` | 是 | 是 | [WFN 波函数](formats/wfn.md) |
| `cube` | `.cube`, `.cub` | 是 | 是 | [Cube 实空间网格](formats/cube.md) |
| `cml` | `.cml`, `.xml` | 是 | 是 | [CML 结构](formats/cml.md) |
| `fakeg` | `.fakeg` | 否 | 是 | [类 Gaussian 文本](formats/fakeg.md) |
| Open Babel 备用读取器 | 由插件识别的文件、MOL2 和 PDB 文本或字节 | 是 | 否 | [Open Babel 备用读取器](formats/openbabel-fallback.md) |

!!! note
    `xtbaux` 还可以按原始文件名读取 `hessian`、`charges`、`xtbopt.xyz` 等文件。
    `.gxtbout` 可能来自 `xtb --gxtb` 或独立程序 `gxtb`，两者分别使用 `xtbout` 和 `gxtbout`。
    用 `fakeg` 写出的 `.fakeg` 文件由 `g16log` 读回。详见各格式的文件名和数据要求。
