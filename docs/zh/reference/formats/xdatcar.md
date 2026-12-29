# VASP XDATCAR 轨迹

<!-- format-support:xdatcar -->

`AutoFileParser("XDATCAR")` 按文件顺序读取轨迹，每个离子构型对应一帧。
读写时使用格式 ID `xdatcar`。可识别 `XDATCAR`、`XDATCAR.1`、`XDATCAR-run2` 等文件名
和 `.xdatcar` 扩展名。

`configuration_index` 保留 VASP 写出的构型号。设置 `capture_source_evidence=True` 后，
`file_frame_index` 表示从零开始的原文件帧序号，即使只读取最后一帧
（`only_last_frame=True`），这个序号也保持不变。

```python
from molop import AutoTextParser

source = """Al
1
4 0 0
0 4 0
0 0 4
Al
1
Direct configuration=  5
0.75 0 0
Direct configuration= 10
1.25 0 0
"""
last = AutoTextParser(source, only_last_frame=True, capture_source_evidence=True)[0]
print(last.file_frame_index, last.configuration_index)
print(last.coords.m_as("angstrom")[0].tolist())
```

??? example "输出示例"

    ```text
    1 10
    [5.0, 0.0, 0.0]
    ```

示例中，最后一帧的原子位置在原胞外，MolOP 保留该坐标。
对于变胞轨迹，请使用各帧自己的 `cell` 解读坐标。
末帧不完整时，即使只读取最后一帧也会报错。该格式不提供能量和力。

## 写出轨迹

<!-- feature-area:Periodic structure export -->

用 `job.format_transform("xdatcar", frame="all")` 得到整段轨迹的文本。默认只写最后一帧。
也可以用 `frame=[2, 0]` 指定选择和排列顺序。写入磁盘时传入 `file_path="XDATCAR"` 和 `write_to_disk=True`。
每帧都需要元素、笛卡尔坐标和晶胞。合并轨迹时，各帧的元素顺序必须完全一致。
设置 `cell=` 会统一替换所有选中帧的晶胞，并保持笛卡尔坐标不变。原子数不同的帧请用
`embed_in_one_file=False` 分开输出。

帧中有非负整数 `configuration_index` 时，写出会保留该构型号、已有的 `coordinate_mode`
和约束标记。没有构型号时，默认采用 `frame_id + 1`，缺少 `frame_id` 时按源帧位置从 1 编号。
这时默认使用分数坐标，省略约束标记。要保留已有标记，请设 `include_selective_dynamics=True`。
晶胞、标题或约束标记的有无发生变化时，会重新写入文件头。

部分外部程序只接受标准的三列分数坐标，可显式设置 `coordinate_mode="direct"` 和
`include_selective_dynamics=False`。部分周期方向和跨胞键请另存为[周期结构 JSON](../periodic.md)。

## 解析依据

<!-- parsing-basis:start -->

VASP 文档介绍了 [XDATCAR](https://vasp.at/wiki/XDATCAR)
和[变胞轨迹中重复出现的晶格信息](https://vasp.at/wiki/INTERACTIVE)。
构型号的含义见 [VASP 论坛](https://vasp.at/forum/viewtopic.php?p=21629)，
晶格和元素约定见 [POSCAR](poscar.md)，单位见[公共数据模型](../data_model.md)。

| 数据 | 文件中的记录 | 读取规则 |
| --- | --- | --- |
| <!-- feature-area:Trajectory --><!-- parsing-basis:Trajectory -->轨迹 | 晶格与元素信息、`Direct configuration=` 标记、每个原子的位置 | 每个构型采用前面最近一次出现的晶格与元素信息。将分数坐标换算为以 Å 为单位的笛卡尔坐标 `coords`。每帧保留原子顺序、`cell`、`pbc` 和 `configuration_index`。 |
| <!-- parsing-basis:Periodic structure export -->写出周期结构 | 构型号、坐标类型和重复头部 | 每帧按当前晶胞换算坐标，保持原子顺序和晶胞外的位置。 |

<!-- parsing-basis:end -->
