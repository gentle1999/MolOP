# Transition-state analysis

Use this workflow for frequency outputs that contain a transition-state candidate. MolOP can select
candidate frames, inspect imaginary modes, and generate geometry-based endpoint candidates. It does
not optimize those structures or certify a reaction path.

## Select candidate frames

Download [ts_endpoint_additional_sampling.log](../../assets/examples/ts_endpoint_additional_sampling.log) and run the example in the same directory.
Use `mode="frame"` to retrieve [all candidate frames](../guides/filtering.md#ts-frames).
This tutorial analyzes the first match and uses its `file_path` to retrieve the full trajectory.

```python
from molop import AutoParser

batch = AutoParser("ts_endpoint_additional_sampling.log", n_jobs=1)
ts_frames = batch.filter_state("ts", mode="frame", n_jobs=1)
if not ts_frames:
    raise ValueError("No transition-state frame was found in the input")

ts_frame = ts_frames[0]
trajectory = batch[ts_frame.file_path]
print(trajectory.filename, ts_frame.frame_id)
```

??? example "Candidate frame"

    ```text
    ts_endpoint_additional_sampling.log 12
    ```

Frame 12 is the candidate. Frame 11 has unknown status. The file still passes
`filter_state("normal")` because the job terminated normally and no frame reported failure.
If every frame must have positive evidence, also require `all(f.is_normal is True for f in trajectory)`.

On a calculation frame, `is_TS` requires exactly one imaginary mode and no explicit
failure. An absent frequency table gives `False`. Check `frame.is_normal` separately
if you need to exclude frames with unknown status.

## Inspect the imaginary mode

```python
vibrations = ts_frame.vibrations

if vibrations is None:
    raise ValueError("The TS candidate has no structured frequency data")

print("imaginary modes:", vibrations.num_imaginary)
frequencies = vibrations.frequencies.m_as("cm^-1")
print("imaginary frequencies (cm^-1):", frequencies[vibrations.imaginary_idxs])
```

??? example "Imaginary mode"

    ```text
    imaginary modes: 1
    imaginary frequencies (cm^-1): [-246.2736]
    ```

`imaginary_idxs` includes negative frequencies and explicit imaginary-mode labels.
The latter can survive rounding to zero in the printed table. Inspect the displacement
direction and the reaction path before confirming a transition state.

## Generate structures along the mode

`ts_vibration` displaces coordinates along the unique imaginary mode and returns candidate
`Molecule` objects. It requires `frame.is_TS` to be true and may omit geometries that violate basic
crowding checks:

```python
candidates = ts_frame.ts_vibration(ratio=1.75, steps=7)
print("candidate geometries:", len(candidates))
```

`ts_frame.get_QRC(ratio=1.0)` returns the negative and positive displacements
along the unique imaginary mode, in that order. If several modes are imaginary,
pass a zero-based `vibration_id`. The method raises `ValueError` if both geometries
coincide or either fails the crowding check.

??? example "Imaginary-mode candidates (image output)"

    ![Structures generated and reconstructed along an imaginary mode](../../assets/examples/ts_imaginary_mode.svg)

    ```text
    candidate geometries: 7
    ```

    Each panel shows a `ts_vibration(...)` candidate for which graph reconstruction
    succeeded. All panels use the same projection of the 3D coordinates and show every hydrogen.

## Render animations

Use `draw_animation(...)` on a file with drawable frames to render an optimization,
intrinsic reaction coordinate (IRC) or scan trajectory as a GIF or animated SVG.
MolOP skips frames without usable RDKit graphs and requires at least one drawable frame. The default legend retains the original
frame ID, adds `TS` for transition-state frames, and includes total energy when available.

```python
trajectory.draw_animation(file_path="trajectory.gif", duration=120, size=(640, 480))
trajectory.draw_animation(
    image_format="svg",
    file_path="trajectory.svg",
    duration=120,
    size=(640, 480),
)
```

For a selected normal mode, use `draw_vibration_animation(...)`; the TS-specific method selects the
unique imaginary mode automatically. Their default legends include the mode index, frequency, and
candidate position. Pass `legends=[...]` to either method to supply labels explicitly.

```python
ts_frame.draw_vibration_animation(vibration_id=0, file_path="mode-0.gif", steps=9)
ts_frame.draw_ts_vibration_animation(file_path="ts-imaginary-mode.gif", steps=9)
```

## Infer endpoint candidates and bond changes

```python
from rdkit import Chem

mapped_rxn = ts_frame.to_mapped_rxn_smiles()
difference = ts_frame.to_diff_rdmol()
if difference is not None:
    changed_pairs = [
        tuple(sorted((bond.GetBeginAtomIdx() + 1, bond.GetEndAtomIdx() + 1)))
        for bond in difference.GetBonds()
        if bond.GetBondType() == Chem.BondType.ZERO
    ]
    print(sorted(changed_pairs))
```

`to_reaction` obtains its endpoints from `possible_pre_post_ts`, assigns each
atom the 1-based map number from its source atom order, and returns an RDKit
`ChemicalReaction`. `to_mapped_rxn_smiles()` uses that frame-level reaction
directly and exports non-canonical `reactants>>products` RXN SMILES. To request
additional endpoint sampling, call `ts_frame.to_mapped_rxn_smiles(additional=True)`.

??? example "Endpoint candidates and virtual-bond difference (image output)"

    The changed pairs use the same one-based atom numbers as `mapped_rxn`.

    ```text
    [(20, 43), (30, 31), (30, 37), (31, 43)]
    ```

    ![Reactant candidate, virtual-bond difference graph, and product candidate](../../assets/examples/ts_endpoints_difference.svg)

    The numbers label the five atoms involved. Read the red bonds from the left candidate
    to the right candidate. The middle panel shows all four changes together.

    | Atom pair | Left candidate | Right candidate |
    | --- | --- | --- |
    | Cu20–C43 | No bond | Dative bond from C43 to Cu20 |
    | C30–C31 | Single | Double |
    | C30–O37 | Double | Single |
    | C31–C43 | Single | No bond |

    The dotted red lines in the middle panel are `ZERO` bonds from `to_diff_rdmol()`.
    They mark changed atom pairs. Read the bond orders from the endpoint panels.

`possible_pre_post_ts` generates endpoint candidates from displaced geometries.
`to_diff_rdmol` compares bonds by source atom index. A zero-order bond marks a change
in connectivity or bond type, including a single bond forming or breaking. The method
returns `None` when inference fails or the endpoints have no such changes.
Review atom mapping, connectivity, and the original calculation before using either result in an
automated reaction workflow.

By default, endpoint inference samples eight amplitudes on each side of the imaginary mode from
`min_ratio=0.6` to `max_ratio=1.4`, evenly spaced in harmonic-oscillator potential energy. It votes for the most frequent reconstructed
topology separately in the negative and positive displacement spaces, retaining the
largest-amplitude conformer for the winning topology. The candidate with more disconnected
fragments is returned as the precursor; equal fragment counts preserve negative-side then
positive-side order. Use `steps` to change the number of amplitudes sampled on each side.

The default `sampling_method` is `"harmonic_potential"`. To retain the original
linear-amplitude sampling, set `sampling_method="amplitude"` explicitly:

```python
reactant, product = ts_frame.possible_pre_post_ts(
    show_3D=True,
    sampling_method="amplitude",
)
```

The harmonic-potential method uses `a_i = sqrt(a_min**2 + i * (a_max**2 - a_min**2) / (steps - 1))`,
which spaces `a**2` and therefore the harmonic potential evenly. For an imaginary mode,
this corresponds to evenly spacing the magnitude of the potential-energy decrease away from
the saddle. `additional_pre_post_ts`, `save_pre_post_ts` and `to_diff_rdmol`
also accept `sampling_method`.

The standard endpoint pair remains the primary result. For an additional representation, retain
the endpoint conformers and resample the atoms not incident to changed bonds while fixing the
changed atoms at their endpoint coordinates:

```python
standard_pre, standard_post = ts_frame.possible_pre_post_ts(show_3D=True)
additional_pre, additional_post = ts_frame.additional_pre_post_ts(standard_pre, standard_post)
```

When no bonds change between the standard endpoints, the additional sampling returns that same pair.

For this log, both scans give the same bonds and bond orders for the precursor. They also
agree for the product. Each endpoint has two fragments. For a different system, compare the
bonds between specific atom pairs because fragment counts alone cannot establish agreement.

??? example "Compare the endpoints from both scans"

    ![Comparison of standard and additional-sampling endpoint representations](../../assets/examples/ts_endpoints_additional_sampling.svg)

    The top row shows the standard precursor and product. The bottom row shows the pair from
    additional sampling. The caption under each panel gives its fragment count.

Write the pair as XYZ (the default) or SDF files with `save_pre_post_ts(...)`. SDF retains the
reconstructed graph and the inferred three-dimensional conformer:

```python
pre_path, post_path = ts_frame.save_pre_post_ts("ts-endpoints", prefix="candidate")
sdf_pre_path, sdf_post_path = ts_frame.save_pre_post_ts(
    "ts-endpoints", prefix="candidate", format="sdf"
)
print(pre_path, post_path)
```

??? example "Endpoint file paths"

    ```text
    ts-endpoints/candidate_pre.xyz ts-endpoints/candidate_post.xyz
    ```

The files preserve the inferred three-dimensional candidate geometries. They are not optimized
reactant and product structures.

When `prefix` is omitted, disk-backed frames include the source filename stem and frame ID in the
generated names; memory-only frames fall back to `ts_frame_<id>`.

Call the same method on a parsed calculation file to export every TS frame. On a batch, each supported
calculation file receives a separate directory named with its complete filename stem. Files without
TS endpoint-export support are skipped with a warning. If source files in different directories have
the same stem, MolOP adds a stable source-path digest to keep their output directories distinct:

```python
file_endpoints = trajectory.save_pre_post_ts("ts-endpoints", format="sdf")
batch_endpoints = batch.save_pre_post_ts("ts-endpoints-batch", format="sdf", n_jobs=4)
```

Both mappings are keyed by original frame ID; the batch mapping adds the source path as its outer key.

## Related operations

- Use `filter_state("opt")` and `parsed_file.closest_optimized_frame` for optimization trajectories.
- Use `frame.vibrate(...)` when a specific vibration, rather than the first one, is required.
- Export selected structures with [Convert and export](../guides/conversion.md).
