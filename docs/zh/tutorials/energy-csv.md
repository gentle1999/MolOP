# 导出能量和热化学 CSV

将频率计算 [ts_endpoint_additional_sampling.log](../../assets/examples/ts_endpoint_additional_sampling.log) 和单点计算 [water_mp2.out](../../assets/examples/water_mp2.out) 下载到同一目录。

```python
from molop import AutoParser

batch = AutoParser(["ts_endpoint_additional_sampling.log", "water_mp2.out"], n_jobs=1)
summary = batch.to_summary_df(frame=-1, brief=False, flatten_columns=True)
columns = [
    "DiskStorage.FilePath", "Calc Parameter.Method", "Energy.total_energy.hartree",
    "Thermal.ZPVE.kilocalorie / mole", "Thermal.H_T.kilocalorie / mole",
    "Thermal.G_T.kilocalorie / mole",
]
table = summary.reindex(columns=columns)
table.to_csv("energies.csv", index=False)
print(table.iloc[:, 1:].to_csv(index=False, na_rep="NA").strip())
```

??? example "输出"

    ```text
    Calc Parameter.Method,Energy.total_energy.hartree,Thermal.ZPVE.kilocalorie / mole,Thermal.H_T.kilocalorie / mole,Thermal.G_T.kilocalorie / mole
    DFT,-1614.78325047,238.3858291207662,-1013036.3018435497,-1013090.1459214812
    MP2,-74.999374598107,NA,NA,NA
    ```

每行对应一个文件的末帧。`energies.csv` 还包含源文件路径，单点任务缺少的热化学值写为空单元格。
预览用 `NA` 标记这些位置。比较焓或自由能时，应同时核对温度、压力、标准态和计算方法。
