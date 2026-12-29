# Psi4 input

<!-- format-support:psi4inp -->

Read static Psithon inputs with `AutoFileParser` from `.dat`, `.in`, `.inp`, `.psi4`, `.psithon` or `.psi4inp` files. MolOP distinguishes input from [Psi4 output](psi4out.md) by content and needs no Psi4 installation. The default output extension is `.dat`.

## Read an optimization followed by frequencies

<!-- feature-area:Molecules and job selection -->

Save [water.dat](../../../assets/examples/psi4/water.dat) in the working directory. Consecutive `optimize` and `frequency` calls with the same settings share one frame. This example changes the SCF algorithm to `pk`.

```python
from molop import AutoFileParser

job = AutoFileParser("water.dat")
print(job.source_format, len(job))
print([task.task_type for task in job[0].task_requests])
text = job.format_transform("psi4inp", frame="all", options={"scf_type": "pk"})
print(text.splitlines()[-2:])
```

??? example "Example output"

    ```text
    psi4inp 1
    ['opt', 'freq']
    ["optimize('b3lyp')", "frequency('b3lyp')"]
    ```

Switching molecules or methods usually starts a new frame. `frame.molecule_name` identifies the selected molecule. `frame.input_geometry` retains fragments, variables, dummy and ghost centers, units and symmetry directives. `frame.coords` comes from the input declaration. Read the output for the actual coordinates after an optimization.

By default only the last frame is written. Use `frame="all"` to keep the full sequence. Later calculations reactivate the same molecule and can use the optimized geometry. Writing one frame separately redeclares the initial coordinates.

## Inspect options and driver calls

<!-- feature-area:Options and driver calls -->

`frame.psi4_options` records settings in force at the call. For example, `scf__e_convergence` applies only to the SCF module. `frame.drivers` retains methods, arguments, result names and subsequent calls such as `oeprop`, `molden` or `fchk`. `frame.psi4_blocks` holds basis and PCM data. To compare across programs, use `frame.model_chemistry`, `frame.task_requests` and `frame.excited_state_requests`.

The reader accepts statically known declarations and calls, including `psi4.geometry` and `psi4.set_options` with literal arguments. It never executes Python, imports modules from a script or loads external data. Loops, conditional branches and runtime expressions raise an error. For those scripts, read the log after the calculation.

## Prepare a new calculation from one geometry

<!-- feature-area:Writing Psi4 input -->

For a new request from Cartesian coordinates, supply a frame with elements and positions.
Pass `charge` and `multiplicity` if the frame lacks them. Specifying both `method` and
`basis_set` starts a fresh request with `task="sp"` (single point) by default. Use `options` for global and module settings, `memory` for total memory and `nprocs` for threads.

```python
from molop import AutoFileParser

frame = AutoFileParser("water.dat")[0]
text = frame.format_transform(
    "psi4inp",
    method="HF",
    basis_set="cc-pVDZ",
    task="gradient",
    options={"scf__e_convergence": 9},
    memory="1 GB",
    nprocs=2,
)
print(text.splitlines()[-3:])
```

??? example "Example output"

    ```text
    ['set scf e_convergence 9', 'set basis cc-pVDZ', "gradient('hf')"]
    ```

`task="opt+freq"` emits `optimize` followed by `frequency`. The writer preserves supported static requests and may omit comments and printed headings. If an existing input sets the basis inline or in a basis block, start a new request with `method` and `basis_set` to change it.

## Parsing basis

<!-- parsing-basis:start -->

The [shared data model](../data_model.md) records the input request. Read the calculation output for trajectories and computed properties.

| Content | Manual | Interpretation |
| --- | --- | --- |
| <!-- parsing-basis:Molecules and job selection --> Molecules and geometry | [Psi4 Molecule](https://psicode.org/psi4manual/master/psithonmol.html) | Resolve the initial structure from declarations, activation order and explicit molecule arguments. |
| <!-- parsing-basis:Options and driver calls --> Settings and calls | [Psithon](https://psicode.org/psi4manual/master/psithoninput.html), [PsiAPI](https://psicode.org/psi4manual/master/psiapi.html), [Basis Sets](https://psicode.org/psi4manual/master/basissets.html) | Capture global and module options, method and basis at each call. |
| <!-- parsing-basis:Writing Psi4 input --> Sequential calculations | [Psi4 optimize()](https://psicode.org/psi4manual/master/opt.html) | Reuse the same molecule object when writing the full sequence. |

<!-- parsing-basis:end -->
