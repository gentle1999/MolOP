# Select optimized results and transition states

Export frequency-verified minimum candidates and transition-state candidates from all frames. Download both inputs into the working directory:

- [water_opt_freq.log](../../assets/examples/water_opt_freq.log)
- [ts_endpoint_additional_sampling.log](../../assets/examples/ts_endpoint_additional_sampling.log)

## Build a frame table

```python
from molop import AutoParser

batch = AutoParser(["water_opt_freq.log", "ts_endpoint_additional_sampling.log"], n_jobs=1)
frames = batch.to_summary_df(frame="all", brief=False, flatten_columns=True)
```

Alternatively, export the same table from the CLI and read it in Python:

```bash
molop -q parse water_opt_freq.log --input ts_endpoint_additional_sampling.log \
  to-summary-df --frame all --full --flatten-columns --out frames.csv
```

??? example "Output"

    ```text
    frames.csv
    ```

```python
import pandas as pd

frames = pd.read_csv("frames.csv")
```

## Select and export rows

For a minimum candidate, require a normal, converged frame with frequency data showing zero imaginary modes.
An optimization frame without frequencies does not qualify. For TS candidates use each frame’s `Status.IsTS`,
including when another frame in the file has unknown status.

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

??? example "Output"

    ```text
    [4] [12]
    ```

Frame 4 of the water calculation is written to `optimized.csv`, and frame 12 of the TS sample to
`transition_states.csv`. Use `DiskStorage.FilePath` and `General.FrameID` together to locate each frame.
Inspect the imaginary-mode displacement and reaction path before confirming a transition state.
