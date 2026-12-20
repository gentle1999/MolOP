# Source Evidence and Serialization

Export file metadata, frame results, and source evidence to a database or audit system. For ordinary
analysis, use `AutoParser`, `to_summary_df`, or frame fields; use this page when parsed facts must be
preserved across systems.

## Export payloads

```python
from molop import AutoParser

batch = AutoParser(
    "water_mp2.out",
    capture_source_evidence=True,
    release_file_content=True,
    n_jobs=1,
)
chem_file = batch[0]
file_payload = chem_file.to_unitless_dump_with_unit_keys(exclude_none=True)
frame_payloads = [
    frame.to_unitless_dump_with_unit_keys(exclude_none=True)
    for frame in chem_file
]

print(file_payload["schema_version"], file_payload["source_format"])
print(len(frame_payloads), frame_payloads[0]["file_frame_index"])
```

??? example "Real output"

    ```text
    molop-calculation-export-v1 orcaout
    1 0
    ```

Keep file and frame payloads separate. The file payload carries provenance and file-level metadata;
the frame payload carries coordinates, topology, scientific results, and frame-level source locators.

The `topology_v3000_molblock` field uses V3000 bond type 4 for aromatic bonds and type 9 for
directed dative bonds. Tetrahedral and double-bond stereo use standard CTAB conventions.
For square-planar, trigonal-bipyramidal, and octahedral centers, the atom’s
`MolOP_COORDINATION_STEREO` DAT group contains the SP, TB, or OH permutation followed by
one-based ligand indices in reference order. For example, `SP3 1 3 4 5` records permutation
3 relative to those four ligands. Readers can retrieve the value even if they do not display
coordination stereo.

## Values and units

The frame payload keeps unit-bearing keys inside their containers, including `coords (angstrom)` for coordinates.
A flattened summary joins the container, field and unit into a column name. Read the same energy both ways:

```python
energy = frame_payloads[-1]["energies"]["total_energy (hartree)"]
summary = batch.to_summary_df(frame=-1, brief=False, flatten_columns=True)
print(energy, summary.loc[0, "Energy.total_energy.hartree"])
```

??? example "Output"

    ```text
    -74.999374598107 -74.999374598107
    ```

Arrays are lists by default. Pass `array_mode="ndarray"` for NumPy arrays.
A list or tuple of quantities uses the first non-missing value's unit. For example,
`[1 nm, 2 Å, None]` exports as `[1, 0.2, None]` under a key ending in `(nanometer)`.
Incompatible units, mixed quantities and bare numbers, or duplicate output keys raise `ValueError`.

For Gaussian rotational constants, a printed overflow marker (`***`) remains positive infinity
on the model. Unitless exports represent that entry as `null` in lists and `NaN` in NumPy arrays.
The other axes keep their values.

Use `frame.to_unitless_dump_with_unit_keys(include={"charge", "coords"})` to export selected
fields without building the graph. Selecting `bonds` requests topology recovery if needed.

Use `frame.model_dump(round_trip=True)` to pass the stored values to
`type(frame).model_validate(...)` in Python. This keeps units, numeric missing values and
overflow markers. Add `exclude_defaults=True` to omit unchanged defaults, including empty
arrays. The reader still needs the tags that identify Gaussian input sections, so those
remain in the round-trip payload.

When a trusted graph is already available in source atom order, the payload also includes
`topology_v3000_molblock` to preserve isotopes and stereochemistry. This operation leaves
unresolved graphs untouched and skips private caches and other computed fields such as SMILES.
Passing `exclude_computed_fields=True` omits the V3000 field. Bond records alone may then
be insufficient to restore the original graph.

| Payload | Purpose | Stable fields |
| --- | --- | --- |
| File payload | File identity, provenance, and file metadata | `schema_version`, `source_format`, `parser_provenance` |
| Frame payload | Structure and calculation results | `file_frame_index`, `source_span`, `parse_presence` |
| Source evidence | Source locations and content digests | `source_segments`, `source_block_sha256` |

## Indexing and boundaries

- Use `file_frame_index` for stable source-file frame order.
- `frame_id` belongs to the retained frame collection; it can change after selection or reordering and
  is not a global identity.
- `capture_source_evidence=True` requests additional source locators and parser provenance.
- Source-evidence capture does not read `frame.rdmol` or reconstruct a molecular graph; topology
  remains lazy until a graph-dependent operation requests it.
- MolOP supplies parsed facts; the receiving system owns database identity, payload validation, array
  encoding, artifact verification, and admission/QC policy.

See the [parser contract](../../developer/contracts/parser.md) for source spans and parser lifecycle rules.

## Related pages

- [API Contracts](../../developer/contracts/api.md)
- [Find fields by scientific property](../model_fields.md)
- [Format overview](../format_support.md)
