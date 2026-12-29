# Structure recovery

Recover bonds, bond orders, formal charges, and radical states from elements, three-dimensional
coordinates, charge, and multiplicity.

A [CML](../reference/formats/cml.md) file with an explicit bond table, an SDF/MOL record
or a SMILES string can supply its own graph. Look for `frame.topology_reconstruction_status == "provided"`
before requesting reconstruction. For CML, the reader retains the supplied bonds, orders,
formal charges, hydrogen counts and supported stereochemistry. A coordinate-only CML record
can still need graph reconstruction.

When a graph is already available, `Molecule.from_rdmol(mol)` preserves it. For an RDKit
molecule without a conformer, `coords.shape` is `(0, 3)` and SMILES remains available.
XYZ export requires a position for every atom. Drawing coordinates in the serialized
topology never supply missing geometry.

For a known set of disconnected atoms, pass `bonds=[]` together with one formal charge
and radical count per atom. This ion pair needs no coordinates to produce SMILES.

```python
from molop.io.base_models.Molecule import Molecule

ions = Molecule(atoms=[11, 17], bonds=[], formal_charges=[1, -1], formal_num_radicals=[0, 0])
assert ions.rdmol.GetNumBonds() == 0
```

To let MolGR infer connectivity from coordinates, omit `bonds` in `Molecule.from_coords()`.

## Metal-complex example

Extract the [quickstart archive](../../assets/examples/quickstart.zip). The Gaussian single-point
calculation of a manganese complex and the xTB optimization both provide coordinates.
Check the graph reconstruction status of both files, then inspect the manganese dative bonds.

```python
from rdkit import Chem

from molop import AutoParser

batch = AutoParser("jobs/*", n_jobs=1)
for name in ("jobs/xtb_opt.out", "jobs/mn_complex_sp.log"):
    frame = batch[name][-1]
    graph = frame.rdmol
    print(name, frame.topology_reconstruction_status, graph.GetNumAtoms() if graph else None)

frame = batch["jobs/mn_complex_sp.log"][-1]
mol = frame.rdmol

if mol is None:
    raise RuntimeError("structure recovery failed")

mn = next(atom for atom in mol.GetAtoms() if atom.GetSymbol() == "Mn")
dative_count = sum(bond.GetBondType() == Chem.BondType.DATIVE for bond in mol.GetBonds())

print(frame.formula)
print(f"{mol.GetNumAtoms()} atoms, {mol.GetNumBonds()} bonds")
print(f"Mn charge {mn.GetFormalCharge():+d}, degree {mn.GetDegree()}")
print(f"{dative_count} dative bonds")
print(frame.topology_reconstruction_backend, frame.topology_reconstruction_status)
```

??? example "Real output and molecular graph"

    ```text
    jobs/xtb_opt.out succeeded 13
    jobs/mn_complex_sp.log succeeded 32
    C12H15MnO3P+
    32 atoms, 36 bonds
    Mn charge +1, degree 8
    8 dative bonds
    cpp succeeded
    ```

    ![Raw coordinates, RDKit distance connectivity, and the MolGR reconstruction for a metal complex](../../assets/examples/mn_complex_graph_reconstruction.svg)

    | Treatment | Bonds | Mn coordination | Result |
    | --- | ---: | --- | --- |
    | Raw XYZ | 0 | None | Elements and coordinates only |
    | RDKit `DetermineConnectivity` | 36 | 8 `SINGLE` bonds | Distance connectivity without bond-order semantics |
    | RDKit `DetermineBonds(charge=1)` | - | - | Raises `ValueError` because Mn has no predefined valence |
    | MolGR | 36 | 8 `DATIVE` bonds | Also recovers ligand bond orders, formal charges, and coordination bonds |

    All three panels use the same coordinates and viewing angle. The XYZ panel shows one
    element label per atom, including every hydrogen. The other two panels show how RDKit
    and MolGR connect those atoms.

Both methods find 36 connections in this example. MolGR assigns coordination bonds
to the eight Mn-C contacts, plus bond orders and formal charges within the ligands.
RDKit's distance-based step only determines connectivity.

## Reconstruct bonds across unit cells {#periodic}

For a polymer, a single cell can contain only a repeat unit. `frame.rdmol` represents a
finite molecule. To inspect bonds to neighboring images, use `frame.periodic_topology`
instead. `frame.infer_periodic_bonds()` replaces the periodic bond table with
distance-based contacts. For bond orders, use `frame.reconstruct_periodic_bonds()`.
The periodic graph stays separate from `frame.bonds`.

Use `extras/polyacetylene.xyz` from the same archive.
The reconstruction expands the structure, caps exposed bonds and maps MolGR's
assignments back to the original cell. `inplace=False` leaves the input frame unchanged.

```python
from molop import AutoFileParser

chain = AutoFileParser("extras/polyacetylene.xyz")[0]
result = chain.reconstruct_periodic_bonds(inplace=False)
periodic = result.require_success()
print(periodic.topology.dimensionality)
print([bond.bond_order for bond in periodic.periodic_bonds])
print(len(chain.periodic_bonds))
```

??? example "One-dimensional chain"

    ```text
    1
    [1.0, 2.0, 1.0, 1.0]
    0
    ```

For unfamiliar structures, check `result.ok` before using the assignment. Inspect
`result.issues` and `result.attempts` to see what happened at each expansion.
With the default `inplace=True`, a successful result updates the frame's periodic bonds. See [Periodic structures](../reference/periodic.md#polyacetylene) for
image shifts, convergence checks and examples of layers and networks.

## Configure recovery globally

Settings on `molopconfig` apply to subsequent work in the same process. To change a default, set the corresponding attribute before parsing and requesting graphs.

| Attribute | Default | Purpose |
| --- | --- | --- |
| `graph_reconstruction_backend` | `"cpp"` | Select `"python"` to use the Python backend |
| `reconstruction_failure_policy` | `"raise"` | Set `"return_suspicious"` to inspect suspicious candidates |
| `make_dative_bonds` | `True` | Recover dative bonds |
| `make_stereochemistry` | `True` | Infer stereochemistry |
| `prewarm_topologies` | `False` | Precompute graphs in the main process |

To investigate one file, override its failure policy on that parse. Check the recovery status and effective policy for the xTB structure.

```python
probe = AutoFileParser(
    "jobs/xtb_opt.out", reconstruction_failure_policy="return_suspicious"
)[-1]
graph = probe.rdmol
print(probe.topology_reconstruction_status, probe.topology_reconstruction_failure_policy)
```

??? example "Output"

    ```text
    succeeded return_suspicious
    ```

MolOP records the effective settings on each frame and groups frames by policy during batch recovery.

With the default `"raise"` policy, MolGR reports a solver error. When you access `frame.rdmol`,
MolOP catches the error, returns `None`, and records `failed`. The original coordinates remain
available under both policies. Use `"return_suspicious"` to inspect a raw candidate when MolGR
can supply one. An impossible combination of charge, electron count, and multiplicity still fails.

Inspect the raw candidate through `frame.rdmol`. MolOP excludes suspicious graphs
from SMILES, SDF, CML and Gaussian connectivity output.

## Optional native parallel prewarming

Graph-dependent operations use lazy reconstruction by default. MolOP's process-parallel entry points
use spawn-like `loky` workers, so the worker that consumes a graph can build it without a separate
parent-process warmup step. Set `molopconfig.prewarm_topologies = True` when a workflow benefits from
an eagerly populated parent-side cache. Existing graphs and already-attempted frames are skipped, and
frames with different backend, dative-bond, or stereochemistry settings are submitted as separate
homogeneous batches so provenance remains correct.

With prewarming enabled, MolOP can build graphs in the parent process for these operations.

- File and batch `format_transform()` for `sdf`, `smi`, `cml` and Gaussian inputs with
  `add_gjf_connectivity=True`. This happens during execution. `check_export()` only
  prepares the plan.
- Frame summaries with `to_summary_df()` on files and batches.
- Trajectory, vibration and TS-vibration animations.
- `filter_custom()` and `groupby()`. A callback can inspect any frame, so MolOP
  prewarms all eligible frames before dispatching work to loky.

TS endpoint inference generates temporary candidates while running. A fresh loky worker
can reconstruct these candidates on demand, including during endpoint summary and export.
MolGR rejects native reconstruction in a forked child. Capturing source spans, hashes,
parser provenance and diagnostics never accesses `frame.rdmol`.

This boundary also applies to explicit `threading` backends and nested parallel calls: if a callback
tries to trigger an unprewarmed reconstruction while MolOP parallel work is active, MolOP fails fast
with a concurrency error instead of waiting on a self-deadlocking pool. The molecule remains
retryable after this scheduling error.

Consume parallel results before calling MolGR. If you stop iterating early, call `close()` on the
result generator. Pending jobs in joblib's reusable loky pool block prewarming. MolOP drains only
idle pools it created. An idle pool created by the caller can continue to accept work.
Use `n_jobs=1` to read each frame's `rdmol` immediately while iterating over `iter_parse_outcomes`.
This keeps lazy reconstruction from overlapping a parallel batch that is still running.

The guard also rejects live unmanaged children started with `fork` or an unknown start method.
Independent `spawn`, `forkserver`, and loky child processes are exempt from that check. The caller
remains responsible for coordinating resource use and task lifetimes in separate external pools.

Do not call `os.fork()` after MolGR native prewarming, or switch a graph-dependent task to a
fork-based `multiprocessing` backend. Forking can copy native runtime state that Python cannot
fully guard. MolOP-managed process-parallel entry points explicitly select joblib's `loky` backend;
loky uses an independent-interpreter, spawn-like boundary and does not inherit the parent's MolGR
native runtime through POSIX `fork`. MolOP deliberately does not mutate Python's global
`multiprocessing` start method or wrap joblib's legacy `multiprocessing` backend with standard
`spawn`, which would disrupt notebooks, interactive entry points, and caller-owned process
configuration. MolOP entry points normalize only joblib's legacy `multiprocessing` configuration to
loky; outer threading and third-party backends are preserved, and an explicit `backend` argument on
the MolOP parallel API remains the compatibility override. Keep graph-dependent work on loky and
workers read prewarmed source-frame caches where available and may lazily reconstruct dynamic
single-molecule candidates. The native batch adapter itself remains a parent-process operation and
rejects invocation from a worker, preventing nested MolGR native pools.

MolOP checks that each native request has a result. Duplicate or unknown results cause a batch
error. If the iterator ends unexpectedly, MolOP marks frames with missing results as `failed`.
When `raise_on_error=True` stops a batch on a solver error, pending frames remain eligible for retry.

Closing or exhausting an outer joblib iterator releases its process-pool guard. MolGR currently
offers no Python timeout or hard cancellation hook. Use process isolation to handle a hung
native call.

MolOP keeps suspicious candidates in a private graph cache. If a serializer omits that cache,
`frame.rdmol` returns `None` after loading. The frame retains its `suspicious_fallback` status
and diagnostics.

When enabled, the operation's existing `n_jobs` value controls the native prewarm limit for enumerable
batch summaries and format conversion. Coordinate-only `xyz`, ORCA input, and Gaussian coordinate
renders keep lazy graph behavior and do not force reconstruction merely because they are converted.

## Status values

| Status | Meaning |
| --- | --- |
| `provided` | A molecular graph was supplied explicitly |
| `succeeded` | MolGR obtained a normal coordinate-derived candidate |
| `suspicious_fallback` | MolGR returned an unverified candidate for inspection |
| `failed` | No RDKit molecule could be built; `rdmol` is `None` |
| `None` | Topology access has not run yet, or no status applies |

When MolGR reports a non-fatal item failure or suspicious fallback,
`frame.topology_reconstruction_diagnostics` retains its stable `code`, `stage`, `backend`,
`counts`, `details`, and cause fields. This ordinary dictionary is preserved when a prewarmed frame
is serialized to a loky worker.

For nonperiodic NH₃⁺, H₂O⁺ and HF⁺ doublets, MolOP checks the single-center
structure if MolGR reports `NO_VALID_ORGANIC_CANDIDATE` under the default strict policy.
Each hydrogen must have one unambiguous neighbor at a plausible distance. Charge,
radical count and multiplicity must also pass validation. A recovered graph has
status `succeeded` and `recovery="hydride_radical_cation"` in its diagnostics.
The original failure is available under `molgr_failure`.

## Handle a failed frame

The neutral xTB molecule has an odd electron count and a multiplicity of 2. Export the final frame as XYZ and make a copy with multiplicity 1. Both frames have identical coordinates, but only the second has the correct electronic state.

1. Run `reconstruct_topologies_batch` to record a result on each frame.
2. Check `code` and `stage` for failed frames. You can still measure distances, angles, and
   dihedrals or export XYZ using the original coordinates.

```python
from molop import AutoTextParser
from molop.io.base_models.Molecule import reconstruct_topologies_batch

xyz = batch["jobs/xtb_opt.out"][-1].format_transform("xyz")
incorrect = xyz.replace("multiplicity 2", "multiplicity 1", 1)
frames = AutoTextParser(incorrect.rstrip() + "\n" + xyz, parser_detection="xyz")

reconstruct_topologies_batch(frames)
for index, frame in enumerate(frames):
    diagnostic = frame.topology_reconstruction_diagnostics or {}
    distance = round(frame.geometry_analysis([0, 1]), 4)
    print(index, frame.topology_reconstruction_status, diagnostic.get("code", "-"), distance)
```

??? example "Output with distances in Å and the log warning omitted"

    ```text
    0 failed INVALID_ELECTRONIC_TARGET 1.0288
    1 succeeded - 1.0288
    ```

Subsequent requests reuse the recorded failure. Changing coordinates, charge, or multiplicity
allows a new attempt on the next graph request. To stop on the first error, pass
`raise_on_error=True` on the initial batch call. MolOP records the failed frame and raises
`ReconstructionError`. Frames that have no result yet remain eligible for a later attempt.

Assign finite coordinates with length units to `frame.coords`, one row per atom.
Converting the same coordinates to another length unit or reassigning the same charge,
multiplicity or bond records preserves the supplied graph. For example,
`frame.coords = frame.coords.to("bohr")` retains the input stereochemistry.
Use `frame.coords.m` for edits. A shared view obtained via `np.asarray` can bypass assignment checks.

## Why review matters

Recovering topology from geometry is not unique. Close contacts, ion pairs, radicals, metal
complexes, and distorted geometries can admit several plausible bonding assignments. A
`suspicious_fallback` may still be useful, but should not enter a high-confidence database without
inspection.

Use `probe.compare_rmsd(reference, map=[(0, 2), (1, 1), (2, 0)])` to specify atom
correspondences. The default `ignore_H=False` retains explicit hydrogens. Each pair gives
the zero-based index in the original probe graph followed by the index in the original
reference graph. You can supply several candidate mappings. Each must be one-to-one.
If you explicitly set `ignore_H=True`, use the atom indices returned by RDKit’s `RemoveHs`.

## Provide charge and multiplicity

Some XYZ files contain only elements and positions. Clear the comment in the previous XYZ and pass the charge and multiplicity recorded in the xTB calculation to the parser.

```python
lines = xyz.splitlines()
lines[1] = ""
original = batch["jobs/xtb_opt.out"][-1]
job = AutoTextParser(
    "\n".join(lines) + "\n",
    parser_detection="xyz",
    total_charge=original.charge,
    total_multiplicity=original.multiplicity,
)
print(job[0].charge, job[0].multiplicity)
```

??? example "Restored charge and multiplicity"

    ```text
    0 2
    ```

These values determine the electronic state used for recovery. For SDF, MOL, SMILES and CML with a supplied graph,
MolOP checks the charge and multiplicity against that graph, including a valid
`MolOP_COUPLED_SPIN` record in SDF or MOL. Both `reset_atom_index()` and `standard_orient()`
preserve the original charge and multiplicity. A conflicting override raises
`ParseError` in single-file and memory parsing. To locate such errors in a batch, use
`AutoParser(..., return_report=True)` and inspect the failed outcomes.

## Check before exporting

```python
frame = job[0]
mol = frame.rdmol

if mol is not None and frame.topology_reconstruction_status != "suspicious_fallback":
    print(mol.GetNumAtoms(), frame.topology_reconstruction_status)
```

??? example "Atom count and recovery status"

    ```text
    13 succeeded
    ```

To check a conversion without triggering graph recovery, use `check = frame.check_export("sdf")`.
If MolOP must infer a finite graph from one cell, stored cross-cell bonds can block
preflight. With just coordinates and a periodic cell, the contact search happens during
execution. Inspect `frame.format_transform(check, return_report=True)` for failures.
Use a periodic format for a repeating structure, or [save periodic JSON](../reference/periodic.md)
to keep the image shifts and bond orders.

## Next steps

- [Substituent replacement](substituent-replacement.md)
- [Convert and export](conversion.md)
- [SDF/MOL format](../reference/formats/sdf.md)
- [Structure API](../reference/api/structure.md)
