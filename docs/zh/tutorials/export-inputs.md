# 导出结构和下一步计算输入

将 [water_mp2.out](../../assets/examples/water_mp2.out) 下载到工作目录。
筛选正常结束的文件，取各文件最后一帧，生成 XYZ、Gaussian 和 ORCA 输入。

## Python

```python
from pathlib import Path
from molop import AutoParser

batch = AutoParser("water_mp2.out", n_jobs=1)
selected = batch.filter_state("normal")

for directory in ("xyz", "gjf", "orca"):
    Path(directory).mkdir(exist_ok=True)

selected.format_transform(
    "xyz", output_dir="xyz", write_to_disk=True
)
selected.format_transform(
    "gjf",
    output_dir="gjf",
    write_to_disk=True,
    route_section="#p B3LYP/6-31G(d) opt",
)
selected.format_transform(
    "orcainp",
    output_dir="orca",
    write_to_disk=True,
    keywords="B3LYP def2-SVP Opt",
)
```

## 输出

??? example "生成文件"

    ```text
    xyz/
      water_mp2.xyz
    gjf/
      water_mp2.gjf
    orca/
      water_mp2.inp
    ```

每个源文件按主名生成一个最终 frame 文件。处理一批文件时，将 `water_mp2.out` 替换为路径或
glob。提交计算前检查 route/keywords、资源、charge、multiplicity 和溶剂设置；转换不会替你
决定科研参数。

## CLI 导出 XYZ

```bash
molop -q parse "results/*" \
  filter-state --state normal \
  format-transform --format xyz --output-dir xyz
```

??? example "生成文件"

    ```text
    xyz/<source stem>.xyz
    ```

方法和基组的通用设置见[格式转换与导出](../guides/conversion.md)。
指定计算盒子见 [CP2K 输入](../reference/formats/cp2kinp.md)，
生成多文件计算目录见 [VASP 输入](../reference/formats/vaspinp.md)。
