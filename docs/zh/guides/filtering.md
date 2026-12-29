# 过滤与选择

解压[上手示例包](../../assets/examples/quickstart.zip)，在解压目录下从 `jobs/` 的 8 个文件中筛选结果。
`filter_state` 默认按文件筛选，返回一个新批次。传入 `mode="frame"` 可以直接拿到符合条件的帧列表。

## 状态筛选

```python
from molop import AutoParser

batch = AutoParser("jobs/*", n_jobs=1)
normal = batch.filter_state("normal", n_jobs=1)
optimized = normal.filter_state("opt", n_jobs=1)

print(len(batch), len(normal), len(optimized))
print(optimized.file_names)
```

??? example "各批次大小和优化收敛的文件"

    ```text
    8 7 3
    ['OUTCAR', 'psi4_water.out', 'xtb_opt.out']
    ```

默认的 `mode="file"` 保留文件中的所有帧。例如 `optimized` 里的 `psi4_water.out` 仍有 6 帧。
要直接提取收敛的结构，可以对原批次按帧筛选。

```python
optimized_frames = batch.filter_state("opt", mode="frame", n_jobs=1)
for frame in optimized_frames:
    print(frame.filename, frame.frame_id)
```

??? example "收敛结构的文件名和原始帧号"

    ```text
    OUTCAR 1
    psi4_water.out 4
    pyscf_water.out 5
    xtb_opt.out 0
    ```

`pyscf_water.out` 的第 5 号帧已收敛，但文件的终止状态未知，所以它只出现在按帧筛选的结果中。
如果还要求整个任务正常结束，可以在 `normal` 上调用 `filter_state("opt", mode="frame")`。

| 状态 | 按文件筛选（默认） | 按帧筛选 |
| --- | --- | --- |
| `normal` | 文件正常结束，且文件和所选帧均未报告失败 | 该帧的 `is_normal` 为真 |
| `error` | 文件或任一所选帧报告 SCF 失败或异常终止 | 该帧的 `is_error` 为真 |
| `opt` | 文件符合 `normal`，且 `closest_optimized_frame` 满足 `is_optimized` | 该帧的 `is_optimized` 为真 |
| `ts` | 至少一帧满足 `is_TS` | 该帧恰有一个虚频，且未明确报告失败 |
| `thermal` | 至少一帧有热化学结果 | 该帧有 `thermal_informations` |
| `no-img` | 至少一帧有频率数据，且所有有频率数据的帧均无虚频 | 该帧有频率数据且无虚频 |

`negate=True` 在所选层级取反。状态未知的帧既不符合 `normal`，也不符合 `error`，
但会通过反选的 `normal`。仅缺少能量不会触发错误。

## 区分状态未知和失败

```python
not_normal = batch.filter_state("normal", negate=True, n_jobs=1)
failed = batch.filter_state("error", n_jobs=1)
print(not_normal.file_names)
print(failed.file_names)
print(batch["jobs/pyscf_water.out"].is_error)
```

??? example "输出"

    ```text
    ['pyscf_water.out']
    []
    None
    ```

PySCF 文件的终止状态未知。它没有通过 `normal` 筛选，也没有被标记为 `error`。
诊断计算失败时应检查 `error` 的结果，避免把状态未知的任务计入失败。

## 电荷、多重度与格式

```python
charged = batch.filter_value("charge", 0, compare="!=", n_jobs=1)
doublets = batch.filter_value("multiplicity", 2, n_jobs=1)
outputs = batch.filter_value("format", ".out", n_jobs=1)
xtb = outputs.filter_by_codec_id("xtbout", n_jobs=1)
print(charged.file_names, doublets.file_names)
print(len(outputs), xtb.file_names)
```

??? example "输出"

    ```text
    ['mn_complex_sp.log'] ['xtb_opt.out']
    5 ['xtb_opt.out']
    ```

`filter_value("format", ".out")` 检查文件扩展名，`filter_by_codec_id` 使用实际识别的格式。
电荷和多重度按末帧比较。

## 自定义条件

筛选末帧带有晶胞和坐标的文件，为导出 POSCAR 做准备。

```python
def has_cell_and_positions(job):
    return getattr(job[-1], "periodic_structure", None) is not None

periodic = batch.filter_custom(has_cell_and_positions, n_jobs=1)
print(periodic.file_names)
```

??? example "输出"

    ```text
    ['OUTCAR', 'cp2k_water.out']
    ```

## 定位过渡态候选帧 {#ts-frames}

在原批次上调用一次 `filter_state` 就能取出所有过渡态候选帧。同一文件中可以有多个候选。

```python
ts_frames = batch.filter_state("ts", mode="frame", n_jobs=1)
for frame in ts_frames:
    print(frame.filename, frame.frame_id, frame.vibrations.num_imaginary)
```

??? example "文件名、帧号和虚频数"

    ```text
    cu_ts.log 12 1
    ```

结果按批次中的文件顺序和文件内的帧顺序排列。没有候选时返回空列表 `[]`。
列表中的帧就是原对象，修改它们会影响原批次。

筛选只检查解析时保留的帧。如果使用了 `only_last_frame=True`，就会漏掉多阶段计算的中间帧。
确认过渡态还需要检查虚频位移和反应两端的结构。

已有逐帧汇总表时，可以直接[按 `Status.IsTS` 筛选行](../tutorials/select-results.md)。

## CLI 等价操作

把 `filter-state --mode frame` 放在命令链末尾，输出每个候选帧的源文件路径和帧号。
文本输出用制表符分隔这两列，JSON 输出保留 `file_path` 和 `frame_id` 两个字段。

```bash
molop -q --max-jobs 1 parse "jobs/*" --output-format json \
  filter-state --state ts --mode frame > candidate_frames.json
```

??? example "生成文件"

    ```text
    candidate_frames.json
    ```

要保留候选文件的完整轨迹，使用默认的文件模式，再接汇总操作。

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  filter-state --state ts \
  to-summary-df --frame all --full --flatten-columns --out candidate_files_frames.csv
```

??? example "生成文件"

    ```text
    candidate_files_frames.csv
    ```

该 CSV 包含候选文件的所有帧。按 [逐帧导出教程](../tutorials/select-results.md) 中的 `Status.IsTS` 条件保留 TS 行。

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  filter-by-codec --codec-id g16log \
  filter-value --target charge --value 0 \
  to-summary-df --out neutral_gaussian.csv
```

??? example "生成文件"

    ```text
    neutral_gaussian.csv
    ```

## 注意

状态值可能为 `None`，表示源文件没有足够证据。严格科研筛选时应把“未知”与明确 `False`
分开，并抽查原始输出。

## 下一步

- [筛选优化结果与过渡态](../tutorials/select-results.md)
- [过渡态分析](../tutorials/transition-states.md)
- [格式转换与导出](conversion.md)
- [CLI 常用任务](cli-recipes.md)
