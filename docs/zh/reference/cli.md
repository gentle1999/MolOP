# CLI 命令参考

用 `molop parse` 读取文件。全局选项放在 `parse` 前面。

```text
molop [全局选项] parse PATTERN [解析选项] 操作 [操作参数] ...
```

先看任务配方：[CLI 初体验](../getting_started/cli.md)和
[CLI 常用任务](../guides/cli-recipes.md)。本页用于查参数和链式规则。

解压[上手示例包](../../assets/examples/quickstart.zip)，在包含 `jobs/` 的目录运行下列命令。
示例沿用同一批 8 份计算输出，包括没有扩展名的 VASP 文件 `jobs/OUTCAR`。

## 全局选项

| 选项 | 作用 |
| --- | --- |
| `-v, --verbose` | 显示更详细日志 |
| `-q, --quiet` | 抑制进度和非结果输出，适合脚本 |
| `--max-jobs N` | 为解析和操作设置进程级 worker 上限 |
| `--version` | 显示版本 |
| `-h, --help` | 显示帮助 |

## `parse` 选项

| 选项 | 默认值 | 作用 |
| --- | --- | --- |
| `PATTERN` | 必填 | 单路径或 glob |
| `--input PATH_OR_GLOB` | 无 | 追加路径或 glob；可重复传入 |
| `--parser-detection` | `auto` | 自动检测或格式 ID，如 `g16log`, `orcaout`, `xtbout` |
| `-j, --n-jobs` | `-1` | 解析进程数 |
| `--output-format` | `text` | 最终终端输出使用 `text` 或 `json` |
| `--total-charge` | 原文值 | 覆盖所有输入的分子电荷 |
| `--total-multiplicity` | 原文值 | 覆盖所有输入的自旋多重度 |
| `--only-extract-structure` | 关闭 | 跳过能量、频率等非结构结果 |
| `--only-last-frame` | 关闭 | 每个文件只保留最后一帧 |
| `--capture-source-evidence` | 关闭 | 捕获格式支持的原文位置、摘要与 parser provenance |
| `--sidecars` | 关闭 | 在 CP2K、Gaussian、ORCA、Psi4、PySCF、Q-Chem、xTB 和 g-xTB 日志旁查找匹配的[附加文件](../guides/parsing.md) |
| `--sidecar PATH` | 无 | 指定一个附加文件，可重复使用。相对路径以日志目录为准。与自动查找互斥 |
| `--source-encoding` | `utf-8` | 文本解码和原文偏移所用编码 |
| `--source-decode-errors` | `strict` | `strict` 遇到非法字节时报错；`surrogateescape` 保留非法字节并继续解析 |
| `--release-file-content / --keep-file-content` | 释放 | 解析后释放或保留原文文本 |
| `--force-unit-transform / --no-force-unit-transform` | 配置值 | 覆盖本次解析的单位转换策略 |
| `--graph-reconstruction-backend` | 配置值 | 本次解析使用 `cpp` 或 `python` 图重建后端 |
| `--reconstruction-failure-policy` | 配置值 | 选择 `raise`，或用 `return_suspicious` 保留可疑回退分子图 |
| `--make-dative-bonds / --no-make-dative-bonds` | 配置值 | 覆盖本次解析的配位键重建策略 |
| `--make-stereochemistry / --no-make-stereochemistry` | 配置值 | 覆盖本次拓扑重建的立体化学指派策略 |
| `--report` | 关闭 | 输出展开、去重后每条路径的解析结果 |

`parse` 和支持 `--n-jobs` 的各项操作都默认使用 `-1`，按进程可用的 CPU 数自动分配，
并受 `molopconfig.max_jobs` 限制。每条命令独立取值。用 `molop --max-jobs N parse …`
限制整条命令链，也可在单个步骤指定 `--n-jobs 1` 排查问题。`sample` 不使用进程池。

文件解析仍使用完整的进程级上限；可能进入 MolGR 的操作（包括用户自定义的分子图回调）会
自动使用可用 CPU 三分之二的独立上限。

电荷和多重度覆盖会作用于每个匹配输入；混合电荷或多重度的数据应拆成不同命令。
`--only-extract-structure` 是快速路径，会按约定省略非结构科学结果。单位和拓扑参数只覆盖本次
命令；未指定时继承 `molopconfig`，不会修改进程级全局配置。

下面用 3 个输入范围读入 5 份 `.out`、2 份 `.log` 和 `OUTCAR`，每份文件只保留末帧。

```bash
molop -q --max-jobs 1 parse "jobs/*.out" \
  --input "jobs/*.log" --input jobs/OUTCAR \
  --only-last-frame \
  to-summary-df --full --out cli-summary.csv
```

??? example "生成文件"

    ```text
    cli-summary.csv
    ```

## 逐文件解析报告

以下示例假设当前目录缺少 `required.out`。使用 `--report` 审计成功、缺失、不支持、空结果和解析失败的输入。该选项是终止解析模式，不能
再连接操作命令。

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  --input required.out \
  --report --output-format json > parse-report.json
```

??? example "生成文件"

    ```text
    parse-report.json
    ```

`summary` 记录 `total=9`、`succeeded=8` 和 `failed=1`。即使缺少 `required.out`，
`parse --report` 仍正常生成报告并返回退出码 0。脚本应检查 JSON 中的 `summary.failed`。

报告先展开 glob，再按绝对路径去重、排序。未匹配的 glob 产生零条记录，显式指定的缺失文件产生一条 `missing`。
`summary` 统计这些路径，`input_index` 对应它们在 `outcomes` 中的顺序。每条结果包含输入序号、绝对
路径、状态、检测格式、parser warning，以及可序列化的失败信息。默认文本输出是制表符分隔的
诊断表。

进度信息写入标准错误，标准输出中的 JSON 可直接交给下游程序。命令链只处理解析成功的文件。
若所有输入均未解析成功，或转换、复制、移动发生失败，命令链返回非零退出码。
可单独运行 `--report` 查看哪些输入解析失败。写出前会检查目标是否与原始输入冲突，
包括已被筛选排除的文件。

组合使用 `parse --sidecars --report` 时，JSON 还包含 `calculations`，列出每次计算的
`sources` 和 `stages`。报告仍按文件统计解析成败。

## 可继续链接的操作

| 操作 | 参数 | 结果状态 |
| --- | --- | --- |
| `filter-state` | `--state STATE [--mode file] [--negate]` | 新 batch |
| `filter-value` | `--target charge|multiplicity|format --value VALUE [--compare OP]` | 新 batch |
| `filter-by-codec` | `--codec-id FORMAT_ID [--negate] [--on-missing drop|keep|error]` | 新 batch |
| `sample` | `[--n N] [--seed SEED]` | 新 batch |

这些操作之后可以继续筛选，也可以接一个最终操作。方括号中的参数可省略。
`filter-state` 默认按文件筛选。`--state` 可选 `ts`、`error`、`opt`、`normal`、`thermal` 或 `no-img`。
每个状态的[文件和帧筛选条件](../guides/filtering.md)有所不同。
`sample` 默认抽取 10 个文件。`--negate` 反选，`--on-missing` 默认为 `drop`。
`--compare` 默认使用 `==`，也支持 `!=`、`>`、`<`、`>=` 和 `<=`。在 shell 中请给比较符加引号。
`filter-value` 按 `charge` 或 `multiplicity` 筛选时，`--value` 必须是有限数值。按 `format` 筛选时比较文本。

## 最终操作

| 操作 | 主要参数 | 输出 |
| --- | --- | --- |
| `filter-state` | `--state STATE --mode frame [--negate]` | 逐帧输出文件路径和帧号 |
| `to-summary-df` | `--frame`, `--full`, `--out`, `--format` | CSV/JSON 或终端表 |
| `format-transform` | `--format`, `--output-dir`, `--frame`, `--embed/--no-embed`, `--write/--no-write`, `--check`, `--report` | 渲染文本、写出文件或生成报告 |
| `draw-grid-image` | `--out` | PNG/SVG 图像 |
| `groupby` | `--key detected_format_id|file_format|state` | 分组路径 |
| `copy-to` | `--output-dir DIR` | 复制源文件 |
| `move-to` | `--output-dir DIR` | 移动源文件 |

最终操作必须位于操作链末尾。`filter-state --mode frame` 每行输出一对以制表符分隔的路径和帧号。
使用 `parse --output-format json` 时，结果是包含 `file_path` 和 `frame_id` 的对象数组，没有命中时输出 `[]`。

`draw-grid-image` 根据文件扩展名选择输出格式，`.svg` 对应矢量图，`.png` 对应栅格图。
显式指定的 `--use-svg` 或 `--no-use-svg` 必须与扩展名一致。
网格尺寸和分子数量必须为正数。筛选结果为空时，命令会报错并保留已有输出文件。

## Summary 参数

```bash
molop parse "jobs/*" to-summary-df --help
```

??? example "帮助摘要"

    ```text
    Usage: molop parse PATTERN to-summary-df [OPTIONS]
    --mode [file|frame]       Summary mode.  [default: frame]
    --frame TEXT              Frame selection: all, int, or csv ints.
    --brief / --full          Use compact or full summary fields.
    --out FILE                Output file.
    --format [csv|json]       Output file format.  [default: csv]
    ```

常用选项：

- `--mode frame|file`：frame 或 file 级摘要。
- `--frame -1|all|0,2`：最后、全部或指定 frame。
- `--brief/--full`：基础列或扩展科学结果。
- `--flatten-columns/--multi-index-columns`：扁平列或三层列。
- `--on-missing-frame skip|error`：缺失 frame 的处理。
- `--out PATH --format csv|json`：写盘位置与格式。

执行：

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  to-summary-df --full --format json --out summary.json
```

`summary.json` 含 8 条记录，每条对应一份文件的末帧。下面摘录 VASP 和 xTB 两条记录中的三个字段，能量保留小数点后 10 位。

??? example "JSON 输出"

    ```json
    [
      {
        "Calc Parameter.Software": "VASP",
        "Status.IsNormal": true,
        "Energy.total_energy.hartree": -0.7077919451
      },
      {
        "Calc Parameter.Software": "xTB",
        "Status.IsNormal": true,
        "Energy.total_energy.hartree": -25.3244566123
      }
    ]
    ```

    生成文件：`summary.json`。

## Transform 参数

```bash
molop parse "jobs/*" format-transform --help
```

??? example "帮助摘要"

    ```text
    Usage: molop parse PATTERN format-transform [OPTIONS] [EXTRA_ARGS]...
    --format TEXT           Target writer format id.  [required]
    --output-dir DIRECTORY  Directory for generated files.
    --frame TEXT            Frame selection: all, int, or csv ints.
    --write / --no-write    Write generated files.
    ```

- `--format FORMAT_ID` 必填。
- `--frame -1|all|0,2` 选择 frame。
- `--embed/--no-embed` 控制多 frame 合并。
- `--output-dir DIR` 指定目录并默认写盘。
- `--write` 无输出目录时写到源目录。
- `--no-write` 关闭写盘，默认输出渲染结果。
- `--check` 只预检所选帧、参数和计划输出路径。即使指定了 `--write`，也不会重建分子图、采样波函数、
  渲染或创建文件。`ready` 表示通过预检。执行时才可能发现的问题可用 `--report` 查看。
- `format-transform --report` 执行转换，按原有选项决定是否写盘，终端只打印转换报告。

执行 `molop -q --max-jobs 1 parse "jobs/*.log" --output-format json format-transform --format xyz --check`
会得到 `ready`。把 `--check` 换成 `--report --output-dir geometry` 即可写出
`geometry/cu_ts.xyz` 和 `geometry/mn_complex_sp.xyz`。两个标志同时出现时，优先执行 `--check`。

这两种转换报告都包含解析失败的路径和已知的信息损失。只要有一项失败，命令就返回退出码 1。
`--output-format json` 放在 `format-transform` 前，转换报告的 `--report` 放在它后面。

`--help` 列出通用选项。各格式需要的帧信息和允许追加的参数见[格式转换能力矩阵](conversion_matrix.md)。
把参数名中的下划线改为连字符，例如 `basis_set` 对应 `--basis-set`。两种写法 `--key value` 和
`--key=value` 都可用。

```bash
molop -q --max-jobs 1 parse "jobs/*.log" \
  format-transform --format orcainp --output-dir next \
  --keywords "B3LYP def2-SVP Opt" --nprocs 8 --maxcore 2000
```

??? example "生成文件"

    ```text
    next/cu_ts.inp
    next/mn_complex_sp.inp
    ```

生成 [Q-Chem](formats/qcheminp.md) 和 [Psi4](formats/psi4inp.md) 输入时，`--rem`、`--sections` 和 `--options` 接受 JSON 对象。

```bash
molop -q --max-jobs 1 parse jobs/xtb_opt.out format-transform --format qcheminp --output-dir next \
  --method UHF --basis-set cc-pVDZ --task opt+freq --rem '{"mem_total":2000}'
molop -q --max-jobs 1 parse jobs/xtb_opt.out format-transform --format psi4inp --output-dir next \
  --method UHF --basis-set cc-pVDZ --task opt+freq --options '{"scf_type":"df"}'
```

??? example "生成文件"

    ```text
    next/xtb_opt.in
    next/xtb_opt.dat
    ```

写出[周期结构](periodic.md)时，`--cell` 接受由三个行矢量组成的 JSON 数组，单位为 Å。
写出 [CP2K 输入](formats/cp2kinp.md)时，`--pbc` 接受三个布尔值组成的 JSON 数组。
这里给 xTB 优化后的分子指定边长为 20 Å 的非周期盒。`--basis-set` 和 `--potential`
可传名称或按元素指定的 JSON 对象。若只需要几何模板，可将电子结构设置替换为 `--structure-only`。
第二条命令沿用 `OUTCAR` 的晶胞，把两帧写成一条轨迹。

```bash
molop -q --max-jobs 1 parse jobs/xtb_opt.out format-transform --format cp2kinp --output-dir cp2k \
  --cell '[[20,0,0],[0,20,0],[0,0,20]]' --pbc '[false,false,false]' \
  --method PBE --basis-set DZVP-MOLOPT-SR-GTH \
  --potential '{"H":"GTH-PBE-q1","C":"GTH-PBE-q4","N":"GTH-PBE-q5","O":"GTH-PBE-q6"}'
molop -q --max-jobs 1 parse jobs/OUTCAR format-transform --format xdatcar --frame all --output-dir next
```

??? example "生成文件"

    ```text
    cp2k/xtb_opt.inp
    next/OUTCAR.xdatcar
    ```

单独写出 VASP 控制文件时，`--incar` 接受 JSON 对象，`--kpoints` 接受网格数组或采样对象。
两者也接受完整的文件文本。前两条命令分别写出控制文件。
第三条用 [`vaspinp`](formats/vaspinp.md) 创建输入目录。加上 `--check` 可先核对路径和缺失项。
这里未传赝势，运行前需补齐 POTCAR。

```bash
molop -q --max-jobs 1 parse jobs/OUTCAR format-transform --format incar --incar '{"NSW":0,"LWAVE":false}' --output-dir next
molop -q --max-jobs 1 parse jobs/OUTCAR format-transform --format kpoints --kpoints '[2,2,1]' --output-dir next
molop -q --max-jobs 1 parse jobs/OUTCAR format-transform --format vaspinp --incar '{"NSW":0}' --kpoints '[2,2,1]' --output-dir next
```

??? example "生成文件"

    ```text
    next/OUTCAR.incar
    next/OUTCAR.kpoints
    next/OUTCAR.vaspinp/POSCAR
    next/OUTCAR.vaspinp/INCAR
    next/OUTCAR.vaspinp/KPOINTS
    ```

## 查看精确 help

```bash
molop --help
molop parse --help
molop parse PATTERN filter-state --help
molop parse PATTERN to-summary-df --help
molop parse PATTERN format-transform --help
```

??? example "`molop parse --help` 的第一行"

    ```text
    Usage: molop parse [OPTIONS] PATTERN COMMAND1 [ARGS]... [COMMAND2 [ARGS]...]...
    ```

内部 plan 校验、终止操作约束和动态补全协议见
[CLI 进阶契约](../developer/contracts/cli.md)。
