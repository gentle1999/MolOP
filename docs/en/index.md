# MolOP

MolOP is a Python library and command-line tool for computational chemistry files. It reads molecular and periodic structures, calculation inputs and outputs, wavefunctions
and grids, detects their formats, and maps them into a common `batch -> file -> frame` object model.

MolOP does not run quantum-chemistry calculations. It reads calculation results, supports batch
filtering and summaries, converts structures, and provides an automation-friendly API.

## Data-flow overview

```mermaid
flowchart TB
    subgraph inputs["Different sources and file formats"]
        direction TB
        qm["Quantum-chemistry outputs<br/>Gaussian / ORCA / CP2K / VASP / xTB / ..."]
        qminput["Quantum-chemistry inputs<br/>Gaussian / ORCA / Q-Chem / Psi4 / CP2K"]
        structure["Structure files<br/>XYZ / SDF / SMILES / CML / POSCAR / XDATCAR"]
        fields["Wavefunctions and grids<br/>Molden / WFN / Cube"]
        future["Future formats<br/>register another reader"]
    end

    parser["MolOP AutoParser<br/>select a reader by filename and content"]
    batch["FileBatchModelDisk<br/>batch -> file -> frame<br/>common scientific-result containers"]

    subgraph tasks["Common downstream processing"]
        direction TB
        results["Read energies, vibrations, orbitals, and more"]
        summary["Build complete tables and filter batches"]
        export["Convert and export structures or input files"]
        modify["Recover graphs and replace substituents"]
        workflow["Build custom analysis and automation workflows"]
    end

    qm --> parser
    qminput --> parser
    structure --> parser
    fields --> parser
    future --> parser
    parser --> batch
    batch --> results
    batch --> summary
    batch --> export
    batch --> modify
    batch --> workflow
```

<div class="grid cards" markdown>

-   :material-download: **Start here**

    Install MolOP and run a working example.

    [Install and verify](getting_started/installation.md){ .md-button }

-   :material-language-python: **Use Python**

    Read results, build summaries, and export structures.

    [5-minute start](getting_started/quickstart.md){ .md-button }

-   :material-console: **Use the CLI**

    Chain parsing, filtering, and export from the shell.

    [CLI first steps](getting_started/cli.md){ .md-button }

-   :material-book-open-variant: **Look up details**

    Find formats, fields, configuration, and API members.

    [Reference](reference/index.md){ .md-button }

</div>

## Smallest runnable workflow

Extract the [quickstart archive](../assets/examples/quickstart.zip) and start Python in the directory containing `jobs/`.
Select converged optimizations from the outputs of seven programs.

```python
from molop import AutoParser

batch = AutoParser("jobs/*", n_jobs=1)
optimized = batch.filter_state("opt", n_jobs=1)
print(len(batch), sum(len(job) for job in batch))
print(optimized.file_names)
```

??? example "File count, total frames and selected files"

    ```text
    8 32
    ['OUTCAR', 'psi4_water.out', 'xtb_opt.out']
    ```

The three files come from VASP, Psi4 and xTB. Use the [Python API](getting_started/python-api.md)
or [CLI](getting_started/cli.md) to summarize all nine of their frames in one table.

## Choose by task

| Goal | Recommended entry |
| --- | --- |
| Read one file or a batch | [Parse files](guides/parsing.md) |
| Read energies, thermochemistry, vibrations, orbitals, or NMR | [Read calculation results](guides/results.md) |
| Build CSV/JSON summary tables | [Batch summaries](guides/batch.md) |
| Select normal, optimized, or transition-state results | [Filter and select](guides/filtering.md) |
| Export XYZ, SDF or a new calculation input | [Convert and export](guides/conversion.md) |
| Check required fields and supply missing parameters | [Conversion matrix](reference/conversion_matrix.md) |
| Recover a molecular graph from coordinates | [Structure recovery](guides/structure-recovery.md) |
| Choose an attachment bond and build derivatives | [Substituent replacement](guides/substituent-replacement.md) |
| Inspect a unit cell or reconstruct bonds across cell boundaries | [Periodic structures](reference/periodic.md) |
| Generate POSCAR, INCAR and KPOINTS together | [VASP input directory](reference/formats/vaspinp.md) |
| Diagnose paths, formats, or native-library issues | [Troubleshooting](guides/troubleshooting.md) |
| Tune logging, parallelism, or structure recovery | [Configuration](reference/config.md) |

## Supported scope

MolOP reads calculation results from Gaussian, ORCA, Psi4, PySCF, Q-Chem, xTB,
g-xTB, CP2K and VASP. It can prepare inputs for Gaussian, ORCA, Psi4, Q-Chem,
CP2K and VASP. Structure and electronic-data formats include XYZ, SDF/MOL,
SMILES, CML, POSCAR, XDATCAR, Molden, WFN and Cube.
See the [format overview](reference/format_support.md) for the fields each format supports.

## Core data model

```text
input path or glob -> AutoParser -> batch -> file -> frame
                                      |       |
                                batch operations  one structure and result snapshot
```

Read [Core concepts](getting_started/concepts.md) for object levels, frame selection, and lazy structure recovery.

## Next step

After [installing MolOP](getting_started/installation.md), use the [5-minute start](getting_started/quickstart.md)
to process eight outputs from seven programs.
