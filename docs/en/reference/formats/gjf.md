# Gaussian Input

<!-- format-support:gjf -->

| Item | Value |
| ---- | ----- |
| Format ID | `gjf` |
| Extensions | `.gjf`, `.gif`, `.com`, `.gau`, `.gjc` |
| Read | Yes |
| Write | Yes |
| Registry role | Reader, file writer, frame writer |
| Data level | Coordinates and QM input semantics |

MolOP reads and writes Link0 commands, the route, title, molecular specification,
Link1 jobs and additional sections. For a new calculation, start with a frame
that has elements, coordinates, charge and multiplicity. You can supply a missing
charge or multiplicity with `charge=` or `multiplicity=` when exporting.

Download the [ORCA water example](../../../assets/examples/water_mp2.out) and run
this code in the same directory. It prints the first four lines of the Gaussian input.

```python
from molop import AutoParser

frame = AutoParser("water_mp2.out", n_jobs=1)[0][-1]
rendered = frame.format_transform(
    "gjf",
    link0_commands={"nprocshared": "16", "mem": "32GB"},
    route_section="#p wb97xd/def2tzvp opt freq",
    title_card="optimization and frequency",
    coords_type="cartesian",
    chk=True,
)
print("\n".join(rendered.splitlines()[:4]))
```

??? example "Rendered prefix"

    ```text
    %nprocshared=16
    %mem=32GB
    %chk=optimization and frequency.chk
    #p wb97xd/def2tzvp opt freq
    ```

## Choose the route and geometry

- Supply a native `route_section` or start a new job with `method` and `basis_set`.
  For a new job, `task` defaults to `"sp"`. Supply the Link0 controls you want to use.
  A new request clears inherited checkpoint directives and additional sections.
- Without new settings, the writer can reuse a stored Gaussian route. A missing
  or bare route such as `#p` produces a `template`. Check `frame.check_export("gjf").writer_modes`
  and complete the route before submitting the job. The writer does not verify compatibility
  with a particular Gaussian version.
- `molecule_specifications=` can supply a Gaussian molecule, including the state line.
  An explicit `Geom=Check` or `Geom=Checkpoint` route reads positions from the checkpoint
  and still needs charge and multiplicity. `Geom=AllCheck` also takes the title and
  state from the checkpoint. These routes cannot be combined with explicit coordinates
  in `molecule_specifications` or `add_gjf_connectivity=True`.

If you replace a molecule with explicit coordinates, the writer removes the
inherited checkpoint geometry selector. It does the same when building a new
molecule from Cartesian positions and a route inferred from `keywords`.
It recognizes the latter when `qm_software` is Gaussian or when the software
is unspecified and the keywords start with `#`. Other instructions such as `Guess=Read` may still
require a checkpoint.

| Feature | Support | Scope | Limits |
| ------- | ------- | ----- | ------ |
| <!-- feature-area:Fixture parse/render inventory -->Input structure and writing | Partial | Reads and normalizes Link0, route, title, molecule specification and additional sections. | Unrecognized options can retain raw text; full Gaussian grammar and version compatibility are not guaranteed. |
| <!-- feature-area:Route semantics -->Route settings | Partial | Model chemistry, job types, dispersion, solvation, population requests, and HF handling are parsed into shared semantic containers. | `functional` is populated only for DFT/hybrid/double-hybrid semantics; unrecognized Gaussian method keywords may remain raw or unstructured. |
| <!-- feature-area:Molecule specification -->Molecule specification | Partial | Cartesian, integer Cartesian, Z-matrix variables, free delimiters, fragments, and invalid-domain diagnostics. | Only the molecule-specification forms listed below are supported; not every ONIOM/MM extension is covered. |
| <!-- feature-area:Additional sections -->Additional input sections | Partial | Connectivity, ModRedundant, GIC, NBO, structured rendering, and mixed-section diagnostics. | Mixed GIC/ModRedundant sections intentionally fall back to unknown with diagnostics. |
| <!-- feature-area:Link1, includes, and writer options -->Link1, includes and writer options | Partial | Link1 uses exact source spans with blank-line validation; Geom=AllCheck and checkpoint propagation during transform are supported. | `@include` crosses source artifacts and cannot be represented by the current single-artifact `SourceSpan`, so parsing rejects it with `MOL.PARSE.GJF_INCLUDE_PROVENANCE_UNSUPPORTED`; not every Gaussian writer option is covered. |

For a new job, pass `method`, `basis_set` and `task` as shown in the
[conversion guide](../../guides/conversion.md). For example,
`method="PBE0", basis_set="def2-TZVP", task="gradient"` produces
`#p PBE1PBE/Def2TZVP Force`. The reader reports `Force` as a `gradient` task
and retains the keyword in `source_keywords`. Explicit `charge` and
`multiplicity` apply only to this output.

## Connectivity

The table requested by `Geom=Connectivity` is available as `frame.gaussian_connectivity`.
Its `atoms` field records the element order. Its `bonds` field is a sequence of
zero-based `(i, j, order)` tuples. Gaussian uses one-based indices and lists
each pair once at either endpoint.

When charge, spin and valences establish a complete graph, the frame reports
`topology_reconstruction_status == "provided"`. Fractional orders, unresolved
atomic charges or incomplete valences leave the original connection table
available separately. In particular, `1.5` alone does not establish aromaticity.

The default `add_gjf_connectivity=False` keeps an existing native section.
With `True`, the writer uses an explicit section or a stored table with known
orders first. It emits one route option and one table. It requests a graph
only when no usable table is available. A replacement molecule needs its own
table or a structure from which one can be generated. A connection table alone
cannot express dative direction, hydrogen counts or stereo assignments.

## Gaussian Input Capability Matrix

In the matrix, source fidelity means whether parsing and rendering retain original order,
whitespace, line wrapping, and token representation. It is separate from preserving the
same calculation meaning in structured fields.

| Gaussian input capability | Parse | Structured semantics | Canonical render | Source fidelity | Current boundary |
| ------------------------- | ----- | -------------------- | ---------------- | --------------- | ---------------- |
| Link0 `%key=value` | Supported | Partial | Supported | Unsupported | Stored as ordered `GJFLink0Command` items; CPU and memory project to resource requests, while other keys receive no dedicated validation. |
| `%chk` / `%oldchk` render overrides | Not applicable | Supported | Supported | Not applicable | `chk` and `old_chk` append to a temporary Link0 copy; existing directives are neither replaced nor deduplicated. |
| Single-line and multiline route sections | Supported | Partial | Supported | Unsupported | Routes are normalized to text beginning with `#`; original wrapping, whitespace, and token case are not guaranteed. |
| Method / functional / basis | Partial | Partial | Supported | Not applicable | HF, DFT/hybrid/double-hybrid, selected post-HF methods, and common basis sets are recognized; unknown text remains in the route without guaranteed semantic fields. |
| OPT / FREQ / SP / IRC / scan tasks | Partial | Partial | Supported | Not applicable | Common job types and covered parameters enter `task_requests`; all Gaussian task combinations are not enumerated. |
| `Opt(...)` options | Partial | Partial | Supported | Not applicable | Covered fields include TS, CalcFC, ReadFC, ModRedundant, MaxCycles, and coordinate-system options. |
| `Freq(...)` options | Partial | Partial | Supported | Not applicable | Covered fields include anharmonic, projected, hindered rotor, VCD/ROA/Raman, temperature/pressure, and atom selectors; task compatibility is not checked. |
| TD, SCRF, Pop, and Geom options | Partial | Partial | Supported | Not applicable | Recognized options enter dedicated semantic containers; unknown parameters remain in the raw route. |
| Title card | Supported | Supported | Supported | Unsupported | Up to five lines; model validation removes specified invalid characters, and an empty title renders as the filename or `title`. |
| Charge and multiplicity | Supported | Supported | Supported | Unsupported | Single- and multi-fragment charge/multiplicity have structured models; output uses canonical whitespace. |
| Cartesian coordinates | Supported | Supported | Supported | Unsupported | Supports integers, decimals, scientific notation, and freeze codes `-1` and `0`. The writer uses six decimal places when exact and up to 15 significant digits otherwise. |
| [Coordinate units](https://theochem.mercer.edu/chm295/g09ur/k_units.htm) | Supported | Supported | Supported | Unsupported | The model stores molecular geometry in Å and degrees. The writer follows the output route, using bohr and radians for `Units=(AU,Rad)`. Changing the route leaves numbers in additional input sections unchanged. |
| Atom label, atom type, atomic charge, and parameters | Partial | Partial | Partial | Unsupported | Gaussian atom labels, type, charge, `(...)` parameters, and frozen tags are stored; all ONIOM/MM extensions are not covered. |
| Dummy and ghost atoms | Partial | Partial | Partial | Unsupported | The input retains centers such as `X`, `X1`, `Bq` and `He-Bq`. Real atom and coordinate arrays exclude them. Their presence prevents automatic conversion between Cartesian and internal coordinates. |
| Numeric Z-matrix | Supported | Supported | Supported | Unsupported | Ordinary dihedrals and trailing `0/1` alternate-angle markers are handled, with bond, angle, and reference-domain validation. |
| Z-matrix variables | Partial | Partial | Partial | Unsupported | Labeled and unlabeled sections accept assignments such as `R 1.2` and `R=1.2`. The reader resolves variables to numbers. The writer does not restore their names. |
| Free-format coordinate delimiters | Partial | Partial | Supported | Unsupported | Covered comma, tab, and `/` forms parse; output is space-delimited. |
| Cartesian/internal coordinate conversion | Not applicable | Supported | Partial | Not applicable | Conversion with dummy or ghost atoms raises `ValueError`. Keep Cartesian coordinates when atoms are frozen or the generated Z-matrix would use collinear references. |
| Fragment molecule specification | Partial | Supported | Supported | Unsupported | Each atom declares `Fragment=n` with consecutive fragment IDs starting at 1. Interleaved fragments retain their atom order and Z-matrix references can span fragments. |
| [Checkpoint geometry](https://gaussian.com/geom/) | Supported | Partial | Partial | Unsupported | `Geom=AllCheck` omits the title, charge, multiplicity and coordinates. `Geom=Check` and `Geom=Checkpoint` retain the title, charge and multiplicity but omit coordinates. MolOP does not read external binary checkpoints. |
| `Geom=Connectivity` | Supported | Partial | Supported | Unsupported | Preserves pairs and orders. Output normalizes indices, order of entries and numeric formatting. |
| ModRedundant | Partial | Partial | Supported | Unsupported | Covered line forms are structured; complex or unknown commands may fall back to an unknown/raw additional section. |
| GIC | Partial | Partial | Supported | Unsupported | Labels, options, functions, arguments, and standalone actions are parsed; complete Gaussian GIC grammar is not claimed. |
| `$NBO ... $END` | Partial | Partial | Supported | Unsupported | Header, commands, and footer are stored; individual NBO commands are not semantically validated. |
| Gen/GenECP, custom basis, and other extra input | Partial | Unsupported | Raw | Partial | The route recognizes `Gen` / `GenECP`; detailed basis/ECP text is usually an unknown additional section. |
| Mixed or unknown additional sections | Supported | Unsupported | Raw | Partial | Mixed GIC/ModRedundant content degrades to unknown with a diagnostic; raw content can render without interpretation. |
| `--Link1--` multi-job input | Supported | Supported | Supported | Partial | Exact source spans split frames and require a blank line before the separator; the file writer uses a canonical separator. |
| Link1 checkpoint propagation | Not applicable | Partial | Supported | Not applicable | Batch/multiframe writing can generate `%chk` / `%oldchk` chains; filenames and output directories follow common transform parameters. |
| `@include` | Unsupported | Unsupported | Unsupported | Unsupported | Disk and memory parsers reject includes because multi-artifact provenance is not modeled; includes are not read recursively. |
| Build GJF from a general coordinate frame | Not applicable | Partial | Supported | Not applicable | `atoms`, `coords`, charge, and multiplicity build one Cartesian fragment; callers should supply the calculation route. |
| Gaussian version and keyword compatibility | Unsupported | Unsupported | Unsupported | Not applicable | `qm_software_version` is `Any`; acceptance by a specific Gaussian version is not checked. |

The GJF writer is a **canonical writer** for constructing and normalizing Gaussian input,
not a **source-preserving editor**. Do not use `parse -> render` as a lossless editing
workflow when all untouched source text must remain byte-for-byte identical.

## Property sources and reading conventions

<!-- parsing-basis:start -->

The table maps file contents to MolOP data. See [data containers and cross-QM
semantics](../data_model.md) for shared units, indices and missing values.

References: [Gaussian input reference](https://gaussian.com/input/).

| Property | File marker or data source | Reading or writing convention |
| -------- | -------------------------- | ----------------------------- |
| <!-- parsing-basis:Fixture parse/render inventory -->Input structure and writing | `%Link0`; `# route`; `title`; `charge/multiplicity`; `molecule and trailing sections` | Read Link0, route, title, charge, multiplicity, molecule specification and additional sections. Writing normalizes whitespace and coordinates without checking Gaussian-version compatibility. |
| <!-- parsing-basis:Route semantics -->Route settings | `HF/DFT/post-HF method/basis tokens`; `Opt/Freq/TD/SCRF/Pop` | `model_chemistry`, task/resource/excited-state/population/solvation requests derive from bounded token mappings. A requested property is not an observed result; unknown options remain raw. |
| <!-- parsing-basis:Molecule specification -->Molecule specification | `Cartesian or Z-matrix records`; `variables`; `fragment charge/spin pairs` | Retain molecule specification, fragments, labels, dummy/ghost and frozen markers; derive Cartesian coordinates only for supported internal-coordinate cases. Lengths use Å; angles use degrees. |
| <!-- parsing-basis:Additional sections -->Additional input sections | `Geom=Connectivity`, `ModRedundant/GIC records`, `$NBO ... $END`, `trailing blocks` | Classify supported additional sections into typed input objects. Mixed or unrecognized grammar is retained as unknown with diagnostics, not invented output properties. |
| <!-- parsing-basis:Link1, includes, and writer options -->Link1, includes and writer options | `--Link1--`; `blank-line boundaries`; `%chk/%oldchk`; `@include`; `Geom=AllCheck` | Preserve source spans for steps; checkpoint chains and output paths follow writer policy. external files are not expanded; @include reports an unsupported-input error. |

<!-- parsing-basis:end -->
