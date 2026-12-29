# QM Common Data Model Design

Use the same structured fields for a calculation request or result across programs. Gaussian,
ORCA, CP2K, VASP and Psi4 models share these containers wherever the source supplies the data.

## Layers

1. **Input requests** describe what the calculation asks for. Populate `model_chemistry`,
   `task_requests`, `resource_request`, `excited_state_requests` and `multireference_requests`
   from the source.
2. **Results** store observed values in `energies`, `molecular_orbitals`, `vibrations`,
   `single_point_properties`, `electronic_states`, `multireference_result` and other
   result containers. A result alone cannot establish which options the user requested.
3. **Compatibility fields** let existing callers access `method`, `functional`, `basis_set`,
   `keywords`, `request_num_cpu`, `request_memory` and `resources_raw`.

## Keep compatibility fields in sync

`project_common_qm_fields()` reads structured values and updates the compatibility fields.
An empty structured value clears a stale compatibility field. For example, a concrete DFT
method and the legacy `method` label can differ.

```python
from molop.io.base_models.ChemFileFrame import BaseQMInputFrame
from molop.io.base_models.DataClasses import QMModelChemistry

frame = BaseQMInputFrame(
    basis_set="old",
    model_chemistry=QMModelChemistry(method_family="DFT", method="B3LYP"),
)
frame.project_common_qm_fields()
assert frame.model_chemistry.method == "B3LYP"
assert frame.method == "DFT"
assert frame.basis_set == ""
```

The projection also maps `model_chemistry.raw_keywords` to `keywords`,
`resource_request.num_cpu` to `request_num_cpu`, `memory` to `request_memory` and `raw` to
`resources_raw`. Models that expose `auxiliary_basis_set` and `dispersion_correction` receive
those fields too.

`refresh_common_qm_containers()` supports legacy callers. It first fills missing structured
fields using `backfill_common_qm_containers_from_legacy()`, then projects them back.
To clear or change a value intentionally, edit the structured container and call
`project_common_qm_fields()` directly.

## Input Requests

`QMModelChemistry` stores the method, basis and environmental settings.

- `method` is the stable concrete electronic-structure method used for matching
  and protocol identity. Gaussian `R`, `U`, and `RO` prefixes are removed from
  this value and retained separately in `spin_treatment`. The original route
  token remains available in Gaussian's semantic route evidence.
- Functionals and dispersion belong to the same model-chemistry expression. Gaussian and ORCA both append the dispersion suffix to `functional`, such as `B3LYP-GD3BJ`.
- `dispersion_correction` also stores the normalized dispersion label, such as `GD3BJ` or `D4`.
- `basis_sets` stores mixed basis sets, auxiliary basis sets, ECPs, and atom-scoped overrides. `basis_set` stores only the primary global orbital basis.
- `solvation_model` and `solvent` describe the input request and are separate from output-side `BaseCalcFrame.solvent`.

`QMTaskRequest` describes only generic task types and generic task options, such as `sp`, `opt`, `freq`, `excited_state`, and `multi_reference`.
`scan_coordinates` keeps ordered scan axes with zero-based atom indices. Domain-specific excited-state and multi-reference parameters belong in their dedicated containers.

`ExcitedStateRequest` describes requested roots, number of states, spin channels, root following, and requested properties.

`MultireferenceRequest` describes requested multi-reference method, reference method, active space, state blocks, thresholds, and corrections.

## Results

`ElectronicStates` stores state/root-resolved output data for excited-state, MRCI, CASSCF, and related calculations. It does not replace `energies`, which remains the overall or ground-state energy container.

`MultireferenceResult` stores multi-reference output data, including method, active space, state-resolved results, corrections, and diagnostics. It does not replace input-side `MultireferenceRequest`.

## Result semantics across formats

These contracts apply to Gaussian logs, formatted checkpoints, ORCA logs and xTB
stdout. Tests live in `tests/test_qm_result_semantics.py` and the format-specific
numerical suites.

- **State identity:** `state_index` is an internal, unique non-negative index;
  `root` is the program's root number. Set `is_ground_state` explicitly: `True`
  identifies the ground state, `False` identifies an excited state, and `None`
  leaves identity unknown. List position and root zero do not identify a ground
  state. An excited-only collection exports every known transition. Its initial
  internal state is `None` unless a ground-state record exists; printed initial
  labels/root numbers remain in transition properties.
- **Missing observations:** unknown orbital energies, bond orders and coupling
  matrix entries remain numeric `np.nan` internally. Unknown occupations and
  symmetry labels use `None`. Only these explicitly nullable fields mask NaN
  for public JSON exports (`null`); binary ndarray exports preserve NaN. Infinities
  still fail JSON validation. A printed zero remains zero. Each `BondOrderMatrix` in `BondOrders` retains
  its print threshold and missing-entry reason alongside the matrix; RDKit
  embedding skips unobserved pairs.
- **Spin channels:** the common orbital validator aligns unequal or absent spin
  channels with unknown entries, without assuming restriction. Parsers identify
  shared restricted references explicitly. `orbital_basis`, `occupancy_origin`
  and `total_occupancies` distinguish printed spin occupations from derived
  shared-spatial occupations. Closed-shell totals split equally; evidenced
  integer high-spin totals can split into alpha/beta; other open-shell totals
  retain unknown spin occupations. xTB's omitted orbital ranges never imply zero
  occupation. Printed HOMO/LUMO labels populate `reported_homo_index` and
  `reported_lumo_index`; fractional occupations alone do not define frontiers
  or SOMOs.
- **Modes:** `mode_indices` are stable internal indices starting at zero when
  parsed. `source_mode_indices` separately retain printed numbers, or `None`
  where the source supplies only an array. Filtering retains both identities.
  Single `Vibration` records and IR/Raman bands carry source program, orientation,
  normalization and mass-weighting metadata. Source-normalized Cartesian vectors
  are not rescaled to make different programs appear equivalent.
- **Thermochemistry:** corrections and totals retain their existing definitions
  (`U_T = Eel + TCE`, `H_T = Eel + TCH`, `G_T = Eel + TCG`). The container also
  retains temperature, pressure, `entropy_model`, frequency scaling, excluded-mode
  cutoff, HO/rotor interpolation reference and imaginary-frequency cutoff when
  available. These are distinct conditions; a rotor interpolation reference is
  not a frequency-exclusion threshold. Property-bundle exports retain the conditions.
  Gaussian FCHK totals alone do not establish an entropy model.

Gaussian Raman data retain plane-polarized and unpolarized depolarization
ratios separately in `raman_depolarization_ratios_polarized` and
`raman_depolarization_ratios_unpolarized`. The unsuffixed ratio field is
reserved for source tables with unspecified polarization. xTB PTB calculations
retain distinct `frequency_method` and `raman_activity_method` labels.
FCHK thermal corrections carry their equations in `derivations`.
See [data containers and cross-QM semantics](../../reference/data_model.md) for
the public container overview and user-facing comparison rules.

When constructing electronic states, set `is_ground_state` explicitly. Use
`source_mode_indices` or `Vibration.source_mode_index` for the original vibration numbers.
Keep missing matrix entries distinct from observed zeros when comparing programs.

## Molecular graphs, periodic edges and QM bond orders

A source graph, a periodic edge and a computed bond-order matrix answer different questions.

- When the source encodes a molecular graph, pass it through
  [`provided_topology`](../contracts/parser.md#frame_parser) so parsing preserves the supplied connectivity.
- On frames with `PeriodicGeometryFields`, `periodic_cell` can exist without positions.
  `periodic_structure` requires a cell, atoms and positions. It returns an independent
  `PeriodicStructure` snapshot in source order. Assigning a replacement requires the same
  atoms in the same order. Keep the translation to each neighboring image on its `PeriodicBond`.
  Reading these properties does not run MolGR. See [periodic structures](../../reference/periodic.md).
- A QM `BondOrderMatrix` describes observed atom pairs for a particular scheme. It cannot
  identify a neighboring image or replace a source graph.

## Extensible bond-order records

Like atomic populations, `BondOrders.bond_orders` maps stable identifiers to typed
`BondOrderMatrix` records. Each record stores its extensible `scheme` string,
`values`, optional spin channel, source label, print threshold, missing-entry reason
and program-specific metadata. No parallel dictionaries link provenance by name.

```python
import numpy as np
from molop.io.base_models.DataClasses import BondOrderMatrix, BondOrders

orders = BondOrders(bond_orders={
    "mayer_bond_order": BondOrderMatrix(
        scheme="mayer",
        values=np.array([[np.nan, 0.9], [0.9, np.nan]]),
        source_label="Mayer bond orders larger than 0.1",
        print_threshold=0.1,
        missing_reason="unprinted atom pairs",
    ),
})
matrix = orders["mayer_bond_order"].values
```

New schemes need only another dictionary entry. Serialization, property bundles
and RDKit embedding do not enumerate supported scheme names. Matrices must be
non-empty square arrays of the same shape; a frame with geometry also checks them
against its source atom count. Access records through `bond_order_items()`,
`bond_order_names`, `get_bond_order()` or indexing. RDKit skips missing observations
and preserves observed zero values on existing bonds.

Migrate `BondOrders(mayer_bond_order=matrix)` to the dictionary constructor above,
and replace `frame.bond_orders.mayer_bond_order` with
`frame.bond_orders["mayer_bond_order"].values`. Old flat fields raise a validation error.
Serialized matrices live under `bond_orders[name]["values"]`.
NaN entries still export as JSON `null`.

## Parser and model responsibilities

1. Follow the [file parser contract](../contracts/parser.md#file_parser) to identify the format,
   locate source ranges and extract file or job metadata. Pass each located frame to its frame parser.
2. Decode program syntax into the structured fields. Use `options` for details that lack a common
   field. Keep raw keywords and resource directives for source fidelity.
3. Use the [model](../contracts/model.md) to project the structured fields. `CommonQMFields`
   does this after validation for models that inherit it. ORCA uses `ORCACommonQMFieldsMixin`
   and `ORCAOutputQMFieldsMixin` for its shared normalization. Reuse the applicable hook to
   avoid performing the projection twice.
4. Test the structured fields and their projections together, including missing values and stale
   compatibility fields. See `tests/test_common_qm_data_containers.py`.
