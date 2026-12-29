# 过渡态分析

本流程适用于包含频率结果的过渡态候选输出。MolOP 可以筛选候选 frame、检查虚频，并按几何生成
前后体候选；它不会优化这些结构，也不会证明反应路径成立。

## 筛选候选帧

下载 [ts_endpoint_additional_sampling.log](../../assets/examples/ts_endpoint_additional_sampling.log)，在同一目录运行。
用 `mode="frame"` 取出[所有候选帧](../guides/filtering.md#ts-frames)。下面分析列表中的第一个候选，
用它的 `file_path` 找回完整轨迹。

```python
from molop import AutoParser

batch = AutoParser("ts_endpoint_additional_sampling.log", n_jobs=1)
ts_frames = batch.filter_state("ts", mode="frame", n_jobs=1)
if not ts_frames:
    raise ValueError("输入中没有可用的过渡态候选帧")

ts_frame = ts_frames[0]
trajectory = batch[ts_frame.file_path]
print(trajectory.filename, ts_frame.frame_id)
```

??? example "候选帧"

    ```text
    ts_endpoint_additional_sampling.log 12
    ```

样例的第 12 号帧是候选。第 11 号帧的状态未知，但文件正常结束、各帧均未报告失败，
因此仍通过 `filter_state("normal")` 筛选。若需要每一帧都有明确的正常状态，
可另加条件 `all(f.is_normal is True for f in trajectory)`。

计算帧的 `is_TS` 要求恰有一个虚频且该帧未明确报告失败。没有频率表时返回 `False`。
若要排除状态未知的帧，再检查 `frame.is_normal`。

## 检查虚频

```python
vibrations = ts_frame.vibrations

if vibrations is None:
    raise ValueError("过渡态候选没有结构化频率结果")

print("虚频数：", vibrations.num_imaginary)
frequencies = vibrations.frequencies.m_as("cm^-1")
print("虚频（cm^-1）：", frequencies[vibrations.imaginary_idxs])
```

??? example "虚频检查输出"

    ```text
    虚频数： 1
    虚频（cm^-1）： [-246.2736]
    ```

`imaginary_idxs` 收录频率为负或被源文件标记为虚频的模式，即使打印时频率舍入为零，
虚频标记依然有效。确认过渡态前还要检查振动位移方向和反应路径。

## 沿虚频生成结构

`ts_vibration` 沿唯一虚频模式位移坐标，并返回候选 `Molecule`。它要求 `frame.is_TS` 为真，且可能
因基本拥挤检查而跳过部分几何：

```python
candidates = ts_frame.ts_vibration(ratio=1.75, steps=7)
print("候选几何数：", len(candidates))
```

`ts_frame.get_QRC(ratio=1.0)` 沿唯一虚频依次返回负向和正向位移后的两个结构。
有多个虚频时，用 `vibration_id` 指定从 0 开始的模式索引。
若两个结构重合，或任意一侧没有通过拥挤检查，调用会抛出 `ValueError`。

??? example "虚频位移候选（图像输出）"

    ![沿虚频模式生成并重建的候选结构](../../assets/examples/ts_imaginary_mode.svg)

    ```text
    候选几何数： 7
    ```

    每个面板对应一个成功恢复出分子图的 `ts_vibration(...)` 候选结构，
    各栏用同一视角投影三维坐标，保留所有氢原子。

## 绘制动图

对含有可绘制帧的文件调用 `draw_animation(...)`，可将优化、内禀反应坐标（IRC）或扫描轨迹
输出为 GIF 或动画 SVG。MolOP 会跳过没有可用 RDKit 分子图的帧，要求至少有一帧可绘制。
默认标签保留原始帧编号，过渡态帧会标记 `TS`，有总能量时还会加入能量。

```python
trajectory.draw_animation(file_path="trajectory.gif", duration=120, size=(640, 480))
trajectory.draw_animation(
    image_format="svg",
    file_path="trajectory.svg",
    duration=120,
    size=(640, 480),
)
```

指定振动模式时使用 `draw_vibration_animation(...)`；`draw_ts_vibration_animation(...)` 会自动选择唯一虚频。
两者的默认 legend 都包含模式序号、频率和候选位置。传入 `legends=[...]` 可自行指定标签。

```python
ts_frame.draw_vibration_animation(vibration_id=0, file_path="mode-0.gif", steps=9)
ts_frame.draw_ts_vibration_animation(file_path="ts-imaginary-mode.gif", steps=9)
```

## 推断前后体候选与键变化

```python
from rdkit import Chem

mapped_rxn = ts_frame.to_mapped_rxn_smiles()
difference = ts_frame.to_diff_rdmol()
if difference is not None:
    changed_pairs = [
        tuple(sorted((bond.GetBeginAtomIdx() + 1, bond.GetEndAtomIdx() + 1)))
        for bond in difference.GetBonds()
        if bond.GetBondType() == Chem.BondType.ZERO
    ]
    print(sorted(changed_pairs))
```

`to_reaction` 内部从 `possible_pre_post_ts` 获取前后体候选，按源原子顺序为
每个原子写入从 1 开始的 map number，并返回 RDKit `ChemicalReaction`。
`to_mapped_rxn_smiles()` 直接使用本 frame 构建的 Reaction，并导出非 canonical
的 `reactants>>products` RXN SMILES。若希望请求额外采样，可调用
`ts_frame.to_mapped_rxn_smiles(additional=True)`。

??? example "前后体与虚键差异图（图像输出）"

    发生变化的原子对与 `mapped_rxn` 使用同一套从 1 开始的编号。

    ```text
    [(20, 43), (30, 31), (30, 37), (31, 43)]
    ```

    ![前体候选、虚键差异图和后体候选](../../assets/examples/ts_endpoints_difference.svg)

    数字标出涉及的 5 个原子。按从左到右的候选端点比较红色的键，中央面板汇总了 4 处变化。

    | 原子对 | 左侧前体候选 | 右侧后体候选 |
    | --- | --- | --- |
    | Cu20–C43 | 无键 | 配位键，方向为 C43 → Cu20 |
    | C30–C31 | 单键 | 双键 |
    | C30–O37 | 双键 | 单键 |
    | C31–C43 | 单键 | 无键 |

    中央面板中的红色虚线是 `to_diff_rdmol()` 返回的 `ZERO` 零阶键，标记发生变化的原子对。
    判断这些原子对的键级时，请分别查看左右两个端点。

`possible_pre_post_ts` 从位移后的几何结构推断前后体候选。`to_diff_rdmol` 按源原子编号
逐对比较，用零阶键标出成键、断键和键型变化。即使只增减一根键，也会标出该原子对。
推断失败或没有上述变化时返回 `None`。自动反应流程使用这些结果前，
仍需检查原子映射、连接关系和原始计算结果。

默认情况下，前后体推断会在虚频振动的正、负两侧分别采样 8 个振幅，范围为
`min_ratio=0.6` 到 `max_ratio=1.4`，并按照简谐振子势能等距分布。两侧各自按重建拓扑的出现频次投票，
并为胜出的拓扑保留其最大采样振幅下的三维构象。随后，碎片数更多的候选被判为前体；
碎片数相同时保持负空间、正空间的顺序。`steps` 用于设置每侧的振幅采样数量。

默认的 `sampling_method` 是 `"harmonic_potential"`。如果需要原有的按振幅等距采样，
可显式将 `sampling_method` 设为 `"amplitude"`：

```python
reactant, product = ts_frame.possible_pre_post_ts(
    show_3D=True,
    sampling_method="amplitude",
)
```

简谐势能等距采样使用
`a_i = sqrt(a_min**2 + i * (a_max**2 - a_min**2) / (steps - 1))`，即对
`a**2` 等距采样。对于虚频模式，这对应于沿反应坐标的势能降低量的绝对值等距采样。
`additional_pre_post_ts`、`save_pre_post_ts` 和 `to_diff_rdmol` 也接受 `sampling_method` 参数。

标准前后体仍然是主要结果，不会被额外采样表示替代。保留标准前后体的三维构象后，可以固定
成键或断键相关原子的 endpoint 坐标，只对其余原子重新扫描虚频振动模式，从而得到额外的
一对表示：

```python
standard_pre, standard_post = ts_frame.possible_pre_post_ts(show_3D=True)
additional_pre, additional_post = ts_frame.additional_pre_post_ts(standard_pre, standard_post)
```

如果标准前后体之间没有键发生变化，额外采样会直接返回这对端点。

在这份日志中，标准采样和额外采样得到的前体具有相同的成键关系和键级，两次得到的后体也一样。
每个端点都含两个片段。换用其他体系时，应逐对核对原子间的键，仅比较片段数无法确认拓扑是否一致。

??? example "标准采样和额外采样的端点对比"

    ![标准与额外采样前后体表示对比](../../assets/examples/ts_endpoints_additional_sampling.svg)

    上排是标准前体和后体，下排是额外采样得到的前体和后体。每个面板下方标有片段数。

使用 `save_pre_post_ts(...)` 可直接将一对候选写成 XYZ（默认）或 SDF 文件；SDF 会保留重建的分子图和
推断得到的三维构象：

```python
pre_path, post_path = ts_frame.save_pre_post_ts("ts-endpoints", prefix="candidate")
sdf_pre_path, sdf_post_path = ts_frame.save_pre_post_ts(
    "ts-endpoints", prefix="candidate", format="sdf"
)
print(pre_path, post_path)
```

??? example "端点文件路径"

    ```text
    ts-endpoints/candidate_pre.xyz ts-endpoints/candidate_post.xyz
    ```

文件保留推断出的三维候选几何，不是已经优化的真实反应物和产物。

省略 `prefix` 时，带磁盘来源信息的 frame 会将源文件 stem 和 frame ID 加入生成的文件名；仅存在于内存中的
frame 则回退为 `ts_frame_<id>`。

在解析后的计算文件上调用同名方法，会导出其中全部 TS frame；在批处理对象上调用时，每个支持该操作的
计算文件会写入以完整文件 stem 命名的独立目录，不支持 TS 前后体导出的文件会记录警告并跳过。若不同
目录中的源文件具有相同 stem，MolOP 会追加稳定的源路径摘要，保证输出目录彼此独立：

```python
file_endpoints = trajectory.save_pre_post_ts("ts-endpoints", format="sdf")
batch_endpoints = batch.save_pre_post_ts("ts-endpoints-batch", format="sdf", n_jobs=4)
```

两种返回值均以原始 frame ID 为键；批处理返回值额外以源文件路径作为最外层键。

## 相关操作

- 优化轨迹使用 `filter_state("opt")` 和 `parsed_file.closest_optimized_frame`。
- 需要指定振动模式时使用 `frame.vibrate(...)`，不要固定使用第一模式。
- 选中结构后可通过[格式转换与导出](../guides/conversion.md)写出。
