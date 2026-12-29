# Summarize Gaussian, ORCA, and xTB

Save these three calculation outputs in one directory and run Python there.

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

??? example "Output"

    ```text
    Calc Parameter.Software Calc Parameter.Method Status.IsNormal Energy.total_energy.hartree
                        xTB              GFN1-xTB            True                  -26.768158
                   Gaussian                   DFT            True                -2182.472195
                       ORCA                   MP2            True                  -74.999375
    ```

Each successfully parsed file contributes one row. MolOP distinguishes the two `.out` files by their contents.
The xTB sample includes a vertical ionization calculation. Its row shows the reference-state
energy. The ion energy printed at the end of the log is available separately through
`frame.vertical_states["ip"].energies.total_energy`.

All energies are in hartree. Absolute energies for different structures and Hamiltonians cannot establish relative stability.

For field coverage, see [Gaussian](../reference/formats/g16log.md), [ORCA](../reference/formats/orcaout.md), [xTB](../reference/formats/xtbout.md).
