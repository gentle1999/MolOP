# CLI 链式契约

`molop parse` 支持连续筛选一批文件，最后执行一次汇总、转换等操作。
入门示例见 [CLI 初体验](../../getting_started/cli.md)，参数详见 [CLI 命令参考](../../reference/cli.md)。

## 命令结构

```text
molop parse PATTERN [解析选项] 操作 [操作选项] ...
                                      -> 终止操作
```

`PATTERN` 可以是文件路径或 glob 模式。重复传入 `--input PATH_OR_GLOB` 即可追加输入。
CLI 会在读取文件前检查操作顺序。

以下示例使用随文档提供的 [water_mp2.out](../../../assets/examples/water_mp2.out)。

## 常见操作组合

=== "按 codec 筛选"

    ```bash
    molop -q parse "water_mp2.out" \
      --parser-detection orcaout \
      --n-jobs 1 \
      --output-format json \
      filter-by-codec --codec-id orcaout
    ```

    ??? example "输出示例"

        ```json
        [
          "<water_mp2.out 的绝对路径>"
        ]
        ```

=== "汇总"

    ```bash
    molop -q parse "water_mp2.out" --n-jobs 1 \
      filter-state --state normal \
      to-summary-df --full --out summary.csv
    ```

    ??? example "终端输出"

        ```text
        Summary written to summary.csv
        ```

=== "转换"

    ```bash
    molop -q parse "water_mp2.out" --n-jobs 1 \
      format-transform --format xyz --output-dir converted
    ```

    ??? example "生成文件"

        ```text
        converted/water_mp2.xyz
        ```

## 操作分类

| 类别 | 操作 | 返回状态 |
| --- | --- | --- |
| 可继续执行 | `filter-state`（默认 `--mode file`）、`filter-value`、`filter-by-codec`、`sample` | 新 batch |
| 终止 | `filter-state --mode frame` | 匹配帧的文件路径和帧号 |
| 终止 | `to-summary-df` | CSV、JSON 或表格结果 |
| 终止 | `format-transform` | 渲染文本、生成文件或转换报告 |
| 终止 | `draw-grid-image` | SVG/PNG 图像 |
| 终止 | `groupby`、`copy-to`、`move-to` | 路径分组或文件操作结果 |

下面的命令会在解析前报错，因为 `to-summary-df` 返回汇总表，而 `filter-state` 需要接收文件批次。

```bash
molop parse "water_mp2.out" \
  to-summary-df --out summary.csv \
  filter-state --state normal
```

??? example "报错示例"

    ```text
    Error: to-summary-df returns non-FileBatchModelDisk and must be the last operation.
    ```

把筛选操作移到 `to-summary-df` 之前即可。

## 预检与报告

| 命令 | 执行内容 |
| --- | --- |
| `parse PATTERN --report` | 报告每个输入的解析结果并结束，后面不能再接其他操作。 |
| `format-transform --format xyz --check` | 预检所选帧、参数和相关路径，跳过渲染、创建目录和写入文件。 |
| `format-transform --format xyz --report` | 执行转换，输出转换结果、警告和路径，省略文件正文。 |

两种转换报告都会列出解析失败的输入。只要有一项失败，退出码就是 1。同时指定两个选项时以
`--check` 为准。CLI 输出预检报告后会丢弃计划。如需在同一进程中复用计划，请使用 [Python API](api.md)。

`format-transform` 默认打印渲染结果。指定 `--output-dir` 会启用文件写入，CLI 可以自动创建目录。
显式传入 `--no-write` 可关闭写入。未指定输出目录时，`--write` 会将结果写到各源文件所在目录。

## Writer 动态参数

在 `format-transform` 的通用选项之后追加目标 writer 声明的参数。

```bash
molop parse "water_mp2.out" --n-jobs 1 \
  format-transform --format gjf --output-dir gaussian_inputs \
  --route-section "#p B3LYP/6-31G(d) opt" \
  --link0-commands "%nprocshared=8"
```

??? example "生成文件"

    ```text
    gaussian_inputs/water_mp2.gjf
    ```

`--help` 列出通用选项。Click 将 writer 的动态参数收集到 `EXTRA_ARGS` 中。

```bash
molop parse PATTERN format-transform --help
```

??? example "帮助输出节选"

    ```text
    Usage: molop parse PATTERN format-transform [OPTIONS] [EXTRA_ARGS]...
    --format TEXT           Target writer format id.  [required]
    --output-dir DIRECTORY  Directory for generated files.
    --frame TEXT            Frame selection: all, int, or csv ints.  [default:
                            -1]
    ```

可以查询当前环境的注册表，查看指定目标支持的动态参数。选定输出格式后，shell 补全也会使用这些参数。

```python
from molop.io.codec_registry import get_writer_option_specs

options = {spec.option for spec in get_writer_option_specs("gjf")}
print("--route-section" in options, "--link0-commands" in options)
```

??? example "运行结果"

    ```text
    True True
    ```

## Shell 补全

以下命令只显示补全脚本，保留当前 shell 配置。

```bash
molop completion show --shell bash
```

运行 `molop completion install --shell bash` 后重新加载 shell 即可启用补全。安装命令会修改当前
用户的 shell 配置文件。自动化环境中可以用 `completion show` 取得脚本，自行管理配置。

## 相关页面

- [CLI 初体验](../../getting_started/cli.md)
- [CLI 命令参考](../../reference/cli.md)
- [API 契约](api.md)
