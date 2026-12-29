# VASP XDATCAR trajectories

<!-- format-support:xdatcar -->

`AutoFileParser("XDATCAR")` returns one frame per ionic configuration in file order.
The format ID `xdatcar` covers `XDATCAR`, names such as `XDATCAR.1` and `XDATCAR-run2`,
and the `.xdatcar` extension.

`configuration_index` is the number printed by VASP. With
`capture_source_evidence=True`, `file_frame_index` gives the zero-based position in
the complete file, even when `only_last_frame=True`.

```python
from molop import AutoTextParser

source = """Al
1
4 0 0
0 4 0
0 0 4
Al
1
Direct configuration=  5
0.75 0 0
Direct configuration= 10
1.25 0 0
"""
last = AutoTextParser(source, only_last_frame=True, capture_source_evidence=True)[0]
print(last.file_frame_index, last.configuration_index)
print(last.coords.m_as("angstrom")[0].tolist())
```

??? example "Example output"

    ```text
    1 10
    [5.0, 0.0, 0.0]
    ```

The last position lies outside the primary cell. MolOP preserves that image.
For a variable-cell trajectory, use each frame's own `cell` to interpret its positions.
An incomplete final configuration raises an error, including in last-frame mode.
Energy and force data are outside this format.

## Write a trajectory

<!-- feature-area:Periodic structure export -->

Use `job.format_transform("xdatcar", frame="all")` for the full trajectory.
The default selects only the last frame. Pass `frame=[2, 0]` to select and reorder frames.
To write to disk, set `file_path="XDATCAR"` and `write_to_disk=True`.
Each frame needs elements, Cartesian positions and a cell. All frames in one trajectory
must have the same elements in the same order. Supplying `cell=` replaces the lattice for
every selected frame while keeping its Cartesian positions. Use `embed_in_one_file=False`
for structures with different atom counts.

A nonnegative `configuration_index` preserves the configuration number. The writer then
uses the frame's `coordinate_mode` and selective dynamics flags when available.
Without an index, the writer uses `frame_id + 1` (or the source frame's position
counting from 1), fractional coordinates and no flags. Set `include_selective_dynamics=True`
to include available flags. A change of cell, title or presence of flags starts a new header.

For external readers that expect three columns
of fractional coordinates, set `coordinate_mode="direct"` and `include_selective_dynamics=False`.
Store partial periodicity and image bonds separately in [periodic structure JSON](../periodic.md).

## Parsing basis

<!-- parsing-basis:start -->

The VASP documentation describes [XDATCAR](https://vasp.at/wiki/XDATCAR)
and [repeated headers for variable lattices](https://vasp.at/wiki/INTERACTIVE).
The [VASP forum](https://vasp.at/forum/viewtopic.php?p=21629) explains the configuration
numbers. See [POSCAR](poscar.md) for the lattice and species conventions and the
[common data model](../data_model.md) for units.

| Data | Source records | Interpretation |
| --- | --- | --- |
| <!-- feature-area:Trajectory --><!-- parsing-basis:Trajectory -->Trajectory | Lattice and species header, `Direct configuration=` marker and one position per ion | Each configuration uses the most recent header. Convert fractional positions to Cartesian `coords` in Å using the scaled lattice. Preserve atom order, `cell`, `pbc` and `configuration_index` on every frame. |
| <!-- parsing-basis:Periodic structure export -->Periodic structure export | Configuration numbers, coordinate modes and repeated headers | Convert positions with the cell of each frame. Preserve ion order and positions outside the primary cell. |

<!-- parsing-basis:end -->
