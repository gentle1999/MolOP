# ORCA Input

<!-- format-support:orcainp -->

| Item | Value |
| ---- | ----- |
| Format ID | `orcainp` |
| Extensions | `.inp` |
| Read | Yes |
| Write | Yes |
| Registry role | Reader, file writer, frame writer |
| Data level | Coordinates and QM input semantics |

Each top-level `$new_job` starts a new frame. Inspect `frame.keyword_lines` for `!` keywords,
`frame.blocks` for `%` blocks and `frame.geometry` for the geometry declaration. Inline geometries
populate `frame.atoms` and `frame.coords`. For an external geometry, the parser records
`frame.geometry.external_path` without opening the referenced file.

To build an ORCA input from Cartesian coordinates, supply elements, positions,
charge, multiplicity and calculation settings. Use `charge=` and `multiplicity=` to
supply or override the state. If the frame has no reusable ORCA settings, provide
`keywords=` or a `method` and `basis_set` pair. For a new pair, `task` defaults to `"sp"`.

Download the [ORCA water example](../../../assets/examples/water_mp2.out) and run
this code in the same directory.

```python
from molop import AutoParser

frame = AutoParser("water_mp2.out", n_jobs=1)[0][-1]
rendered = frame.format_transform(
    "orcainp",
    keywords="wB97M-V def2-TZVPP RIJCOSX def2/J TightSCF DefGrid3 NoAutoStart SP",
    nprocs=16,
    maxcore=4000,
    blocks={"scf": {"MaxIter": 300, "STABPerform": True}},
)
print(rendered)
```

??? example "Output"
    ```text
    ! wB97M-V def2-TZVPP RIJCOSX def2/J TightSCF DefGrid3 NoAutoStart SP

    %pal
      nprocs 16
    end

    %maxcore 4000

    %scf
      MaxIter 300
      STABPerform true
    end

    * xyz 0 1
    O      1.7849140000     1.2624220000     0.5119850000
    H      2.6482370000     1.0729290000     0.1316310000
    H      1.1831680000     1.2568160000    -0.2388350000
    *
    ```

For cross-format conversion use `method`, `basis_set` and `task` from the
[conversion guide](../../guides/conversion.md) or supply native `keywords` and `blocks`.
When starting a common request, specify any resources again with `nprocs` or
`maxcore`. Use native keywords for atom-specific basis overrides.

MolOP stores inline coordinates and internal distances in Å. The `Units` setting in
`%coords` takes precedence over `! Bohrs` or `! Angs`. When the output keywords
include `Bohrs`, the `* xyz` writer converts both atom and point-charge positions
to bohr. Input generated from an ORCA log retains the echoed `%pal` and `%maxcore`
unless you start a new job with `method` and `basis_set`.
Passing `nprocs` replaces any previous `PALn` and `%pal` directives.
Both `nprocs` and `maxcore` take positive integers. Either `blocks={"maxcore": 4096}`
or `maxcore=4096` writes `%maxcore 4096` on a single line.
`blocks` also accepts raw ORCA block text.

When coordinates depend on a scan parameter, `frame.coords` gives the first point.
The writer keeps the expression and its original length unit. To change a bound
coordinate, edit its parameter definition. An incompatible unit override or a
direct edit to a bound coordinate raises `ValueError`.

| Feature | Support | Scope | Limits |
| ------- | ------- | ----- | ------ |
| <!-- feature-area:Geometry and job splitting -->Geometry and multiple jobs | Partial | Direct coordinates, point charges, external xyzfile/pdbfile references, and $new_job splitting. | External geometry references are parsed as references; parser does not require dereferencing external files. |
| <!-- feature-area:Model chemistry and options -->Model chemistry and options | Partial | Method, functional, basis, auxiliary basis, dispersion-as-functional-suffix, mixed basis, print settings, PARAS variables, and scan coordinates. | Unsupported ORCA block options may remain raw/resource fields instead of dedicated semantic containers. |
| <!-- feature-area:ORCA 6 manual fixture families -->ORCA 6 input syntax | Partial | Single point, SCF stability, optimization, frequency, excited-state, MRCI, and Solvator input examples. | Complete coordinates require an inline geometry declaration; external geometries remain references. |
| <!-- feature-area:Excited-state and multireference requests -->Excited-state and multireference requests | Partial | Structured excited-state and multireference task semantics, including MRCI multi-job input. | ORCA excited-state and multireference keyword families outside the covered examples may still be raw. |
| <!-- feature-area:Optimization, coordinates, frequency, and Solvator structures -->Optimization, frequency and Solvator settings | Partial | Optimization constraints, internal coordinates, fragments, NEB, frequency restart, and Solvator examples. | Only the syntax and options listed below are interpreted; unrecognized content retains its raw text. |
| <!-- feature-area:Writer availability -->Input file writing | Partial | Writes Cartesian and internal coordinates, resource directives, raw blocks and external file references. | Reuse existing controls or supply a method and basis or ORCA keywords. Statement order and whitespace can change. |

## ORCA 6.1 Capability Matrix

The matrix distinguishes four levels so that raw-text retention is not mistaken for
structured support:

- **Supported**: the listed syntax has an explicit model and tests for reading or canonical rendering.
- **Partial**: only the listed forms are covered; all ORCA 6.1 variants are not guaranteed.
- **Raw**: original `%block` text can be passed through, but MolOP does not interpret or validate it.
- **Unsupported**: the input is rejected, information is lost, or the model cannot regenerate it.

| ORCA input capability | Parse | Structured semantics | Canonical render | Source fidelity | Current boundary |
| --------------------- | ----- | -------------------- | ---------------- | --------------- | ---------------- |
| `!` simple keyword lines | Supported | Partial | Supported | Unsupported | Keyword text is retained; method, functional, and basis recognition uses built-in vocabularies, and output is reformatted. |
| Top-level `#` comments | Partial | Not applicable | Supported | Unsupported | Standalone comment lines are stored. A second `#` or line ending closes a comment; code after a closed comment is parsed and quoted filenames retain literal `#`. Global comment position is not preserved. |
| `%maxcore` and `%pal` | Supported | Supported | Supported | Partial | `resource_request.memory_per_process` stores the `%maxcore` budget. The job total in `resource_request.memory` uses the count from `%pal nprocs` or `PALn`, defaulting to one process. Writer overrides use `maxcore` in MB per process and `nprocs`. |
| Ordinary non-nested `%block ... end` | Supported | Partial | Raw | Partial | Unmodeled blocks can remain in `ORCABlock.raw_text`, but their original position relative to other statement types is not guaranteed. |
| Single-line `%` directives such as `%moinp` and `%base` | Partial | Unsupported | Raw | Partial | Generic block scanning captures them; most have no dedicated model or parameter validation beyond resource fields. |
| Nested blocks such as `%scf/SOSCF` and `%basis/NewGTO` | Partial | Partial | Partial | Unsupported | Nested recognition uses a limited allowlist; an unknown inner `end` can truncate the outer block. |
| Repeated blocks and input priority | Partial | Unsupported | Partial | Unsupported | Parsing keeps block-list order; name-based override removes old instances and appends the replacement at the end. |
| Unclassified top-level statements | Partial | Unsupported | Partial | Unsupported | They are stored in `trailing_lines` and rendered after geometry. |
| `* xyz`, `* cart`, and `* cartesian` | Supported | Supported | Supported | Unsupported | Coordinates are canonicalized as `* xyz`; whitespace, significant digits, and the original coordinate type are not retained. |
| Cartesian geometry in `%coords` | Supported | Supported | Supported | Unsupported | Parsed geometry is rendered as `* xyz`, not regenerated as `%coords`. |
| Point charges `Q q x y z` | Supported | Supported | Supported | Unsupported | Numeric charge values and parameter expressions are retained. The coordinate precision setting applies to numeric positions. |
| Ghost, dummy, fragment, frozen, and atom-level basis markers | Partial | Partial | Partial | Unsupported | The listed forms are supported; original tokens, quoting, and ordering are not guaranteed. |
| Isotope `M=` and nuclear charge `Z=` | Supported | Supported | Supported | Unsupported | Cartesian input and output retain both atom attributes. The writer removes spaces around the equals sign. |
| `* int`, `* internal`, and `* gzmt` | Partial | Partial | Partial | Unsupported | Reads and writes numeric and parameterized rows. `gzmt` alternates references and values. `int` and `internal` put all three references before the values. |
| `* xyzfile`, `* gzmtfile`, and `* pdbfile` | Supported | Supported | Supported | Partial | The path reference is stored and rendered without reading or validating the external file. |
| `%paras` and `%coords pardef` | Partial | Partial | Partial | Unsupported | Supports scalar values, ranges, multiline lists, arithmetic and degree-based `sin`, `cos` and `tan`. Nested definitions are written as `%paras`. |
| `$new_job` multi-job input | Supported | Supported | Supported | Unsupported | Each job maps to one frame; output uses a canonical `$new_job` separator. |
| `%Compound` workflows | Partial | Unsupported | Raw | Partial | A compound block with top-level geometry can be written without a separate `!` line. Inputs without top-level geometry remain unsupported. |
| Model chemistry and common tasks | Partial | Partial | Partial | Not applicable | Common SP, OPT, TS/NEB, FREQ, IRC, gradient, DFT, selected wavefunction methods, and dispersion keywords are covered. |
| Excited-state, multireference, and Solvator input | Partial | Partial | Raw | Partial | Parsing provides structured requests; rendering relies on retained raw blocks or explicit blocks and does not fully synthesize blocks from request models. |
| Full `%basis`, ECP, AuxJ/AuxJK/AuxC/CABS | Partial | Unsupported | Raw | Partial | Simple keywords and atom-level overrides are recognized; complete block contents are not modeled or validated field by field. |
| ORCA 6.1 QMMM, MD, GOAT, DOCKER, RESP, Raman, and similar features | Partial | Unsupported | Raw | Partial | Non-nested raw blocks can be supplied; nested syntax, task compatibility, and field-level construction are not guaranteed. |
| ORCA version and compatibility validation | Unsupported | Unsupported | Unsupported | Not applicable | The version is currently recorded as `Any`; keyword, method, basis, and ORCA-version compatibility are not checked. |

The writer reformats the input and can reorder statements. When editing complex
inputs, compare the result with the original before submitting the job.

For syntax and examples, see the [ORCA 6.1 input structure](https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/input.html),
[coordinates](https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/coordinates.html),
[basis sets](https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/basisset.html), and
[Compound](https://www.faccts.de/docs/orca/6.1/manual/contents/workflowsautomatization/compound.html).

## Property sources and reading conventions

<!-- parsing-basis:start -->

The table maps file contents to MolOP data. See [data containers and cross-QM
semantics](../data_model.md) for shared units, indices and missing values.

The references below use ORCA 6.0/6.1 manuals and tutorials to explain syntax,
quantities and printed units. MolOP support is defined on this page; older
output headers and column orders can differ.

| Property and references | File marker or data source | Reading or writing convention |
| -------- | -------------------------- | ----------------------------- |
| <!-- parsing-basis:Geometry and job splitting --><!-- source:ORCA-COORD --><!-- source:ORCA-INPUT --><!-- source:ORCA-UNITS -->Geometry and multiple jobs ([Coordinates][coordinates], [Input structure][input], [Units][units]) | `* xyz/internal/xyzfile`; `%coords`; `$new_job`; `charge/multiplicity`; `unit declarations` | Inline geometry maps to atoms/Å coordinates only where resolvable; internal coordinates/parameters retain typed input semantics. External paths remain references. Job delimiters define source spans. |
| <!-- parsing-basis:Model chemistry and options --><!-- source:ORCA-METHOD --><!-- source:ORCA-RESOURCE --><!-- source:ORCA-OUTPUT --><!-- source:ORCA-SOLVENT -->Model chemistry and options ([Wavefunction types][hftype], [Parallelism and memory][parallel], [Output controls][output], [Solvation][solvation]) | `! keyword lines`; `%scf/%basis/%pal`; `%maxcore`; `%output`; `PARAS variables` | Map method/spin/basis/auxiliary basis/dispersion/solvent/resource/print requests from bounded semantics. maxcore is per-process memory; unknown block options remain raw rather than invented result fields. |
| <!-- parsing-basis:ORCA 6 manual fixture families -->ORCA 6 input syntax ([Input structure][input]) | `!` keywords, `%...end` blocks and coordinate declarations | Read supported keywords, blocks and geometry declarations. Input files describe calculation requests; read energies, spectra and convergence from output files. |
| <!-- parsing-basis:Excited-state and multireference requests --><!-- source:ORCA-EXCITED -->Excited-state and multireference requests ([Excited states][excited], [Multireference input][mrci]) | `%tddft/%cis/%rocis/%casscf/%mrci and covered method keywords` | `excited_state_requests` / `multireference_requests` retain root counts, states, reference and active-space settings where mapped; roots are source request labels, not observed eigenstates. |
| <!-- parsing-basis:Optimization, coordinates, frequency, and Solvator structures --><!-- source:ORCA-OPT --><!-- source:ORCA-VIB -->Optimization, frequency and Solvator settings ([Geometry optimization][optimization], [Numerical gradients][gradient], [IR and Raman][vibrations]) | `%geom Constraints/Scan/Fragments`; `NEB`; `%freq restart`; `%solvator` | Retain supported task/constraint/scan/environment inputs, including nested block boundaries. Source coordinates and requested displacements are distinct; unrecognized options retain their raw text. |
| <!-- parsing-basis:Writer availability -->Input file writing ([Input structure][input], [Coordinates][coordinates], [Parallelism and memory][parallel]) | Geometry, `keywords`, `blocks`, `method` and `basis_set` | Reuse the frame’s native settings or specify new ones. The writer can generate Cartesian or internal coordinates. |

<!-- parsing-basis:end -->

[input]: https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/input.html
[coordinates]: https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/coordinates.html
[parallel]: https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/parallel.html
[output]: https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/output.html
[hftype]: https://www.faccts.de/docs/orca/6.1/manual/contents/modelchemistries/hftype.html
[mrci]: https://www.faccts.de/docs/orca/6.0/manual/contents/typical/mrci.html
[vibrations]: https://www.faccts.de/docs/orca/6.1/manual/contents/spectroscopyproperties/vibrations.html
[optimization]: https://www.faccts.de/docs/orca/6.1/manual/contents/structurereactivity/optimizations.html
[gradient]: https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/numericalgradients.html
[solvation]: https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/solvationmodels.html
[excited]: https://www.faccts.de/docs/orca/6.1/manual/contents/spectroscopyproperties/excitedstates.html
[units]: https://www.faccts.de/docs/orca/6.1/manual/contents/orcaarchitecture/conversionfactors.html
