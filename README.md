# MolOP (Molecule OPerator)

[中文](https://github.com/gentle1999/MolOP/blob/main/README.zh.md) |
[English](https://github.com/gentle1999/MolOP/blob/main/README.md)

[![PyPI](https://img.shields.io/pypi/v/molop.svg)](https://pypi.org/project/molop/)
[![Python](https://img.shields.io/pypi/pyversions/molop.svg)](https://pypi.org/project/molop/)
[![Typing: Typed](https://img.shields.io/badge/typing-typed-blue.svg)](https://typing.python.org/en/latest/spec/distributing.html#packaging-type-information)
[![Status](https://img.shields.io/pypi/status/molop.svg)](https://pypi.org/project/molop/)
[![Wheel](https://img.shields.io/pypi/wheel/molop.svg)](https://pypi.org/project/molop/)
[![Downloads](https://img.shields.io/pypi/dm/molop.svg)](https://pypi.org/project/molop/)
[![CI](https://github.com/gentle1999/MolOP/actions/workflows/ci.yaml/badge.svg?branch=main)](https://github.com/gentle1999/MolOP/actions/workflows/ci.yaml)
[![Docs](https://github.com/gentle1999/MolOP/actions/workflows/docs-deploy.yml/badge.svg?branch=main)](https://gentle1999.github.io/MolOP/)
[![License](https://img.shields.io/github/license/gentle1999/MolOP.svg)](https://github.com/gentle1999/MolOP/blob/main/LICENSE)
[![Last commit](https://img.shields.io/github/last-commit/gentle1999/MolOP.svg)](https://github.com/gentle1999/MolOP/commits/main/)
[![Issues](https://img.shields.io/github/issues/gentle1999/MolOP.svg)](https://github.com/gentle1999/MolOP/issues)
[![Stars](https://img.shields.io/github/stars/gentle1999/MolOP.svg)](https://github.com/gentle1999/MolOP/stargazers)
[![Forks](https://img.shields.io/github/forks/gentle1999/MolOP.svg)](https://github.com/gentle1999/MolOP/network/members)

MolOP is a Python 3.10+ library and command-line tool for computational chemistry files.
It selects a reader from the filename and file contents, then organizes the data into
batches, files and frames. Use the same API to filter results, summarize calculations and
convert structures across programs.

## Installation

```bash
pip install molop
```

`pip install molop` installs the published package. See the
[stable documentation](https://gentle1999.github.io/MolOP/latest/en/) for that release.
This README follows `main`. Its guides may describe features that are still in development.

Verify the installation:

```bash
python -c "import molop; print(molop.__version__)"
molop --help
```

`molop --help` should list the `parse` command.

<details>
<summary>Verification output shape</summary>

```text
<version>
Usage: molop [OPTIONS] COMMAND [ARGS]...
...
  parse       Parse files into a FileBatchModelDisk state, then run...
```

</details>

## Read different quantum-chemistry files through one model

Download the [quickstart archive](https://gentle1999.github.io/MolOP/main/assets/examples/quickstart.zip)
and extract it into an empty directory. Run the Python examples in order in one session. Run the
shell command from the same directory, alongside `jobs/`.

The eight files in `jobs/` come from seven programs. Read them with one glob, then count files and
frames by detected format.

```python
from molop import AutoParser

batch = AutoParser("jobs/*", n_jobs=1)
groups = batch.groupby(lambda job: job.detected_format_id, n_jobs=1)
for fmt, jobs in sorted(groups.items()):
    print(fmt, len(jobs), sum(len(job) for job in jobs))
```

<details>
<summary>Format, file count and frame count (progress bars omitted)</summary>

```text
cp2kout 1 1
g16log 2 14
orcaout 1 1
psi4out 1 6
pyscfout 1 7
vaspout 1 2
xtbout 1 1
```

</details>

Five files share the `.out` extension, each from a different program. MolOP uses both the filename
and the contents to identify the format. Each `job` represents one file, and `job[-1]` is its final
frame.

## Common tasks

### Export a batch CSV

```python
summary = batch.to_summary_df(frame="all", brief=False, flatten_columns=True, n_jobs=1)
summary.to_csv("summary.csv", index=False)
print(summary.shape)
```

<details>
<summary>Rows and columns</summary>

```text
(32, 70)
```

</details>

Each row in `summary.csv` represents one frame. Column names include units, as in
`Energy.total_energy.hartree`. Use `frame=-1` for just the final frame of each file, giving eight
rows in this example. [Notebook 02](https://gentle1999.github.io/MolOP/main/en/examples/02-batch-summary-filter-select/)
shows the full table.

### Export a trajectory containing a transition-state candidate

The CLI filters whole files by default. This command selects the file containing a transition-state
candidate and writes all 13 frames to one XYZ trajectory.

```bash
molop -q --max-jobs 1 parse "jobs/*" \
  filter-state --state ts \
  format-transform --format xyz --frame all --output-dir structures
```

<details>
<summary>Created file</summary>

```text
structures/cu_ts.xyz
```

</details>

### Inspect the imaginary frequency and generate candidate endpoints

In Python, `mode="frame"` returns the matching frames directly. This batch has one candidate.
Use its file path to retrieve the full trajectory for animation, then displace the candidate in both
directions along the imaginary mode.

```python
ts_frames = batch.filter_state("ts", mode="frame", n_jobs=1)
ts_frame = ts_frames[0]
trajectory = batch[ts_frame.file_path]
modes = ts_frame.vibrations
frequency = modes.frequencies.m_as("cm^-1")[modes.imaginary_idxs[0]]
print(trajectory.filename, ts_frame.frame_id, f"{frequency:.4f} cm^-1")

trajectory.draw_animation(file_path="trajectory.gif", duration=120, size=(640, 480))
pre_path, post_path = ts_frame.save_pre_post_ts("ts-endpoints", format="sdf")
```

<details>
<summary>Filename, frame ID and imaginary frequency</summary>

```text
cu_ts.log 12 -246.2736 cm^-1
```

</details>

Inspect `trajectory.gif` and the two SDF files in `ts-endpoints/`. The candidate structures are
unoptimized. Check the imaginary mode and reaction path before further calculations. See the
[transition-state tutorial](https://gentle1999.github.io/MolOP/main/en/tutorials/transition-states/).

## Supported scope

| Task | What MolOP can do |
| --- | --- |
| Organize results | Match logs with companion files, filter files or frames, and summarize energies, thermochemistry, vibrations, orbitals and calculation status. |
| Convert structures and trajectories | Read and write molecules, periodic cells and trajectories. Retain bonding, stereochemistry and lattice data where the target format supports them. |
| Prepare calculations | Combine structures and calculation settings to generate inputs for Gaussian, ORCA, Q-Chem, Psi4, CP2K and VASP. |
| Analyze and edit structures | Reconstruct molecular graphs and bonds across periodic boundaries, inspect bond orders and coordination environments, and replace substituents. |
| Work with wavefunctions and grids | Read and write basis sets, molecular orbitals and spatial grids, or sample electron density from a wavefunction. |
| Analyze reaction paths | Select transition-state candidates, animate trajectories and vibrations, and generate candidate endpoint structures. |

The [format overview](https://gentle1999.github.io/MolOP/main/en/reference/format_support/)
lists read and write support for each format. Export depends on the data in the source frame and the
parameters supplied at conversion time. The [conversion matrix](https://gentle1999.github.io/MolOP/main/en/reference/conversion_matrix/)
lists required fields, optional fields and parameters you can supply.

MolOP prepares inputs and analyzes results. Run the calculations with the corresponding quantum
chemistry programs.

## Documentation

- [5-minute start](https://gentle1999.github.io/MolOP/main/en/getting_started/quickstart/)
- [Read calculation results](https://gentle1999.github.io/MolOP/main/en/guides/results/)
- [Batch summaries](https://gentle1999.github.io/MolOP/main/en/guides/batch/)
- [Filter and select](https://gentle1999.github.io/MolOP/main/en/guides/filtering/)
- [Convert and export](https://gentle1999.github.io/MolOP/main/en/guides/conversion/)
- [Optional structure recovery and graph visualization](https://gentle1999.github.io/MolOP/main/en/guides/structure-recovery/)
- [Transition-state analysis and animations](https://gentle1999.github.io/MolOP/main/en/tutorials/transition-states/)
- [Contributing](https://gentle1999.github.io/MolOP/main/en/developer/contributing/)

## Development

```bash
git clone https://github.com/gentle1999/MolOP.git
cd MolOP
uv sync
make check
```

See the documentation site's Developer section for implementation contracts
and quality gates.

## Citation and license

If MolOP helps your research, please cite:

> MolOP (Molecule OPerator), <https://github.com/gentle1999/MolOP>

This project is licensed under the
[MIT License](https://github.com/gentle1999/MolOP/blob/main/LICENSE).
