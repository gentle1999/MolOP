# Export energy and thermochemistry CSV

Download the frequency calculation [ts_endpoint_additional_sampling.log](../../assets/examples/ts_endpoint_additional_sampling.log) and the single-point calculation [water_mp2.out](../../assets/examples/water_mp2.out) into the working directory.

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

??? example "Output"

    ```text
    Calc Parameter.Method,Energy.total_energy.hartree,Thermal.ZPVE.kilocalorie / mole,Thermal.H_T.kilocalorie / mole,Thermal.G_T.kilocalorie / mole
    DFT,-1614.78325047,238.3858291207662,-1013036.3018435497,-1013090.1459214812
    MP2,-74.999374598107,NA,NA,NA
    ```

Each row represents the final frame of one file. The CSV also includes the source path. Missing thermochemistry
for the single-point calculation produces empty CSV cells, displayed as `NA` in the preview. Check temperature,
pressure, standard state, and method before comparing enthalpies or Gibbs energies.
