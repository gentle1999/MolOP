# 汇总 Gaussian、ORCA 与 xTB

将以下三份计算输出保存到同一目录，再从该目录运行 Python。

- Gaussian — [mn_complex_sp.log](../../assets/examples/mn_complex_sp.log)
- ORCA — [water_mp2.out](../../assets/examples/water_mp2.out)
- xTB — [gfn1_sp.out](../../assets/examples/gfn1_sp.out)

```python
from molop import AutoParser

batch = AutoParser(["mn_complex_sp.log", "water_mp2.out", "gfn1_sp.out"], n_jobs=1)
summary = batch.to_summary_df(frame=-1, brief=False, flatten_columns=True)
columns = [
    "Calc Parameter.Software", "Calc Parameter.Method",
    "Status.IsNormal", "Energy.total_energy.hartree",
]
result = summary[columns]
result.to_csv("qm_summary.csv", index=False)
print(result.to_string(index=False))
```

??? example "输出"

    ```text
    Calc Parameter.Software Calc Parameter.Method Status.IsNormal Energy.total_energy.hartree
                        xTB              GFN1-xTB            True                  -26.768158
                   Gaussian                   DFT            True                -2182.472195
                       ORCA                   MP2            True                  -74.999375
    ```

每个成功解析的文件占一行。MolOP 根据内容区分两种 `.out` 输入。xTB 样例含有垂直电离计算，
表中列出参考态能量。日志末尾打印的离子态能量可单独通过
`frame.vertical_states["ip"].energies.total_energy` 读取。

能量列均以 hartree 表示。不同结构和哈密顿量的绝对能量不能直接用于比较稳定性。

字段范围见 [Gaussian](../reference/formats/g16log.md), [ORCA](../reference/formats/orcaout.md), [xTB](../reference/formats/xtbout.md).
