# Q-Chem input

<!-- format-support:qcheminp -->

Use `AutoFileParser` for `.in`, `.inp`, `.qcin`, `.qin`, `.qchem` and `.qcheminp` files. MolOP identifies Q-Chem input by its `$molecule` and `$rem` sections. The default output extension is `.in`.

## Keep an optimization and a frequency job together

<!-- feature-area:Molecules and batch jobs -->

Save [water.in](../../../assets/examples/qchem/water.in) in the working directory. The first job optimizes water. The second uses `READ` to get the optimized coordinates. Select `frame="all"` to write both jobs and set the SCF convergence threshold for each one.

```python
from molop import AutoFileParser

job = AutoFileParser("water.in")
print(job.source_format, len(job))
print([frame.task_requests[0].task_type for frame in job])
deck = job.format_transform("qcheminp", frame="all", rem={"scf_convergence": 9})
print(deck.count("@@@"), "READ" in deck)
```

??? example "Example output"

    ```text
    qcheminp 2
    ['opt', 'freq']
    1 True
    ```

Each job separated by `@@@` becomes one frame. The default selection writes only the last frame, which in this example still needs the preceding job's scratch data. Here `job[1].input_geometry.read` is an empty string and `job[1].atoms` is empty. Read the [Q-Chem output](qchemout.md) for optimized coordinates. For `READ filename`, MolOP keeps the path without opening that file.

## Inspect calculation settings

<!-- feature-area:Calculation settings -->

`frame.rem` holds lowercase keys and string values. `frame.sections` contains the other section bodies, such as `frame.sections["comment"]`. To compare requests across programs, inspect `frame.model_chemistry`, `frame.task_requests`, `frame.excited_state_requests` and `frame.resource_request`.

`frame.coords` contains Cartesian coordinates of real atoms. `frame.input_geometry` also keeps fragments, dummy and ghost centers, variables and units. Find element and atom assignments for [mixed basis sets](https://manual.q-chem.com/latest/Ch8.S5.SS1.html) and effective core potentials in `frame.model_chemistry.basis_sets`. Atom indices start at zero. Find scan coordinates in `task.scan_coordinates`. Freezing string method (FSM) inputs separate endpoints with `****` and expose the product as `frame.product_coords`.

## Prepare a new calculation from one geometry

<!-- feature-area:Writing Q-Chem input -->

For a new request from Cartesian coordinates, supply a frame with elements and positions.
Pass `charge` and `multiplicity` if the frame lacks them. Specifying both `method` and
`basis_set` starts a fresh request with `task="sp"` (single point) by default. This example uses the initial geometry from the first frame for a gradient. Supply any desired memory, solvent or constraint settings again.

```python
from molop import AutoFileParser

frame = AutoFileParser("water.in")[0]
text = frame.format_transform(
    "qcheminp",
    method="HF",
    basis_set="cc-pVDZ",
    task="gradient",
    rem={"mem_total": 2000},
    sections={"comment": "Water gradient"},
)
print(text.split("$rem")[1].split("$end")[0].strip())
```

??? example "Example output"

    ```text
    JOBTYPE   FORCE
       METHOD   HF
       BASIS   cc-pVDZ
       MEM_TOTAL   2000
    ```

Use `rem` for additional keywords and `sections` for section bodies. A complete native request can also be passed through `rem` alone. Avoid repeating the method, basis or task in `rem` when supplying common settings. `task="opt+freq"` produces two jobs with `READ` in the second. Canonical output may change indentation, capitalization and inline comments.

## Parsing basis

<!-- parsing-basis:start -->

The [shared data model](../data_model.md) records calculation requests separately from computed results.

| Content | Manual | Interpretation |
| --- | --- | --- |
| <!-- parsing-basis:Molecules and batch jobs --> Molecules and references | [Q-Chem $molecule](https://manual.q-chem.com/latest/sect_molinput_coords.html), [READ](https://manual.q-chem.com/latest/Ch3.S3.SS3.html) | Convert Cartesian or Z-matrix records to coordinates and keep references unresolved. |
| <!-- parsing-basis:Calculation settings --> Job settings | [Q-Chem $rem](https://manual.q-chem.com/latest/Ch3.S4.SS1.html), [FSM](https://manual.q-chem.com/latest/sect_fstring.html) | Extract model chemistry, excited states, solvent and path settings while retaining additional sections. |
| <!-- parsing-basis:Writing Q-Chem input --> Batch jobs | [Q-Chem @@@](https://manual.q-chem.com/latest/Ch3.S5.SS1.html) | Write jobs in order and preserve separators and dependencies. |

<!-- parsing-basis:end -->
