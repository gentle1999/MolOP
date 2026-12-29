# CLI 常用任务

解压[上手示例包](../../assets/examples/quickstart.zip)，在包含 `jobs/` 的目录运行命令。
每条命令独立读取这 8 份文件。保留通配符外的引号，让 MolOP 展开路径。

## 汇总每份文件的末帧

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  to-summary-df --full --out final.csv
```

??? example "生成文件"

    ```text
    final.csv
    ```

`final.csv` 有 8 行数据。`Status.IsNormal` 记录结束状态，`Energy.total_energy.hartree` 记录总能量。
写入提示 `Summary written to final.csv` 发往标准错误流。

## 汇总全部帧

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  to-summary-df --frame all --full --out trajectory.csv
```

??? example "生成文件"

    ```text
    trajectory.csv
    ```

`trajectory.csv` 有 32 行数据。用 `DiskStorage.FilePath` 和 `General.FrameID` 一起定位一帧，
同一帧号可以出现在多份文件中。

## 只保留正常结束且优化收敛的结果

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  filter-state --state normal \
  filter-state --state opt \
  to-summary-df --full --out optimized.csv
```

??? example "生成文件"

    ```text
    optimized.csv
    ```

这次只取末帧，得到 `OUTCAR`、`psi4_water.out` 和 `xtb_opt.out` 各一行。
对比 [CLI 初体验](../getting_started/cli.md)的 `--frame all`，同样 3 份文件会得到 9 行。

## 按识别格式导出分子图

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  filter-by-codec --codec-id g16log \
  format-transform --format sdf --output-dir complexes
```

??? example "生成文件"

    ```text
    complexes/cu_ts.sdf
    complexes/mn_complex_sp.sdf
    ```

`filter-by-codec` 按实际识别的格式选择两份 Gaussian 日志。
若要从锰配合物继续构建衍生物，见[取代基替换](substituent-replacement.md)。

## 预检写出条件 {#check}

用 `--check` 预检 3 份优化结果。此步骤跳过分子图重建、网格采样和渲染，也不会创建文件。

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  filter-state --state opt \
  format-transform --format xyz --check
```

??? example "报告首行"

    ```text
    total=3	succeeded=3	failed=0
    ```

`ready` 表示通过预检。报告中 `OUTCAR` 对应的行提示 XYZ 会丢失晶胞、周期性边界和应力等信息。
想查看执行结果时，用 `format-transform --report`。单独运行 `molop parse "jobs/*" --report` 则查看解析结果。

## 导出最终 XYZ

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  filter-state --state opt \
  format-transform --format xyz --output-dir optimized-xyz
```

??? example "生成文件"

    ```text
    optimized-xyz/OUTCAR.xyz
    optimized-xyz/psi4_water.xyz
    optimized-xyz/xtb_opt.xyz
    ```

CLI 会自动创建输出目录。若要保留晶胞，先按[转换与导出](conversion.md)中的方法检查 POSCAR 所需的数据。

## 预览双重态结构

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  filter-value --target multiplicity --value 2 \
  format-transform --format xyz --no-write
```

只有 `xtb_opt.out` 的末帧是双重态。终端首行显示源路径和原子数 13。
下面摘录注释和前两个原子的坐标。`--no-write` 不会生成文件。

??? example "XYZ 片段"

    ```text
    comment charge 0 multiplicity 2
    N              -2.4128654577     -1.0663076068      0.0155194453
    H              -2.4686407966     -1.5488358054      0.9224706326
    ```

## 把候选文件路径交给下一个程序

```bash
molop -q --max-jobs 1 parse "jobs/*" --output-format json \
  filter-state --state ts > candidates.json
```

??? example "生成文件"

    ```text
    candidates.json
    ```

`candidates.json` 是绝对路径数组，只有 `jobs/cu_ts.log` 一项。下游程序可直接读取这个数组。
若只需要候选帧的位置，加上 [`--mode frame`](filtering.md#ts-frames) 即可得到每个候选的文件路径和帧号。
若要获得每一帧的计算结果，改用 `to-summary-df --frame all --format json --out frames.json`。

## 规则

- 操作按书写顺序执行。
- `filter-state`（默认的文件模式）、`filter-value`、`filter-by-codec` 和 `sample` 可继续链接。
- `filter-state --mode frame`、`to-summary-df`、`format-transform`、`copy-to`、`move-to`、`groupby` 和
  `draw-grid-image` 是最终操作，之后不能再接业务操作。
- 使用 `molop parse --help` 查看操作列表，使用具体操作的 `--help` 查看参数。

完整约束见 [CLI 命令参考](../reference/cli.md)。
