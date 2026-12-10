# 筛选优化结果与过渡态

从每个文件的全部帧中，分别导出有频率证据的极小值候选和过渡态候选。将以下两个样例下载到当前目录：

- [water_opt_freq.log](../../assets/examples/water_opt_freq.log)
- [ts_endpoint_additional_sampling.log](../../assets/examples/ts_endpoint_additional_sampling.log)

## 生成逐帧汇总

```python
from molop import AutoParser

batch = AutoParser(["water_opt_freq.log", "ts_endpoint_additional_sampling.log"], n_jobs=1)
frames = batch.to_summary_df(frame="all", brief=False, flatten_columns=True)
```

也可以从命令行生成同一张表，再在 Python 中读取：

```bash
molop -q parse water_opt_freq.log --input ts_endpoint_additional_sampling.log \
  to-summary-df --frame all --full --flatten-columns --out frames.csv
```

??? example "输出"

    ```text
    frames.csv
    ```

```python
import pandas as pd

frames = pd.read_csv("frames.csv")
```

## 按帧筛选并导出

极小值候选要求同一帧状态正常、优化收敛、频率结果显示零个虚频。缺少频率的优化帧不满足此条件。
过渡态候选取该帧的 `Status.IsTS`。即使同一文件的其他帧状态未知，仍可检查这个候选。

```python
flags = frames.reindex(columns=[
    "Status.IsNormal", "Status.IsOptimized", "Status.IsTS", "Vibration.num_imaginary",
])
minima = frames.loc[
    flags["Status.IsNormal"].eq(True)
    & flags["Status.IsOptimized"].eq(True)
    & flags["Vibration.num_imaginary"].eq(0)
]
ts_rows = frames.loc[flags["Status.IsTS"].eq(True)]
minima.to_csv("optimized.csv", index=False)
ts_rows.to_csv("transition_states.csv", index=False)
print(minima["General.FrameID"].tolist(), ts_rows["General.FrameID"].tolist())
```

??? example "输出"

    ```text
    [4] [12]
    ```

水分子的第 4 帧写入 `optimized.csv`，过渡态样例的第 12 帧写入 `transition_states.csv`。
批量处理时用 `DiskStorage.FilePath` 和 `General.FrameID` 一起定位原始帧。确认过渡态前还应检查虚频位移与反应路径。
