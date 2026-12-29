# CLI 初体验

用命令行检查 8 份文件的解析状态，导出与 [Python API 初体验](python-api.md)相同的优化结果表，
再把过渡态候选的轨迹写成 XYZ。

解压[上手示例包](../../assets/examples/quickstart.zip)，或沿用[5 分钟上手](quickstart.md)的目录。
在包含 `jobs/` 的目录中打开终端。以下命令使用 Bash 续行符 `\`，也可以把各行连成一行执行。
要一次执行本页命令，可运行 `bash cli.sh`。

## 检查文件是否都读到了

从 `molop parse PATTERN` 开始。给 `"jobs/*"` 加引号，让 MolOP 展开通配符，
这样也能匹配没有扩展名的 `OUTCAR`。`-q` 关闭进度条，`--max-jobs 1` 限制整条命令使用一个进程。

```bash
molop -q --max-jobs 1 parse "jobs/*" --report
```

??? example "报告首行"

    ```text
    total=8	succeeded=8	failed=0
    ```

接下来的每一行包含状态、格式和源文件路径。5 个 `.out` 分别识别为 `cp2kout`、
`psi4out`、`pyscfout`、`orcaout` 和 `xtbout`。`--report` 输出报告后结束命令。
查看选项可运行 `molop --help` 和 `molop parse --help`。

## 导出各文件的末帧

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  to-summary-df --full --out cli-final.csv
```

??? example "生成文件"

    ```text
    cli-final.csv
    ```

`cli-final.csv` 有 8 行数据。`--full` 加入能量、振动等扩展列。
需要全部 32 帧时，在 `to-summary-df` 后面加 `--frame all`。

## 串联筛选条件

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  filter-state --state normal \
  filter-state --state opt \
  to-summary-df --frame all --full --out cli-optimized.csv
```

??? example "生成文件"

    ```text
    cli-optimized.csv
    ```

操作从左到右执行。第一次筛选保留 7 个正常结束的文件，第二次保留 3 个优化收敛的文件。
`--frame all` 将 `OUTCAR` 的 2 帧、`psi4_water.out` 的 6 帧和 `xtb_opt.out` 的 1 帧
写入同一张表。可以与 Python 生成的 `python-optimized.csv` 逐行核对。

## 预检并导出过渡态候选轨迹

按 `ts` 选出含过渡态候选帧的文件。先用 `--check` 检查能否导出所有帧，以及目标格式会丢失哪些信息。

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  filter-state --state ts \
  format-transform --format xyz --frame all --check
```

??? example "报告首行"

    ```text
    total=1	succeeded=1	failed=0
    ```

这里统计的是文件数。报告中的 `ready` 表示满足预检条件，XYZ 会省略能量和振动等结果。
去掉 `--check`，用 `--output-dir` 指定写出目录。

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  filter-state --state ts \
  format-transform --format xyz --frame all --output-dir cli-trajectories
```

??? example "生成文件"

    ```text
    cli-trajectories/cu_ts.xyz
    ```

CLI 自动创建输出目录。`cu_ts.xyz` 包含日志中的 13 帧。若只想查看渲染内容，
可将 `--output-dir cli-trajectories` 换成 `--no-write`。

## 下一步

- [CLI 常用任务](../guides/cli-recipes.md)
- [过滤与选择](../guides/filtering.md)
- [CLI 命令参考](../reference/cli.md)
