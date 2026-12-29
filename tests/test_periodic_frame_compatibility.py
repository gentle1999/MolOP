"""Periodic geometry through the public readers and existing frame APIs."""

from __future__ import annotations

import json
import pickle
from hashlib import sha256
from pathlib import Path

import numpy as np
import pytest
from pydantic import ValidationError

import molop
from molop import AutoFileParser, AutoMemoryParser, AutoParser, AutoTextParser
from molop.unit import atom_ureg


DATA = Path(__file__).parent / "test_files"
READERS = {
    "cp2kinp": DATA / "cp2kinp" / "water.inp",
    "cp2kout": DATA / "cp2kout" / "water.out",
    "poscar": DATA / "vasp_structure" / "POSCAR",
    "xdatcar": DATA / "vasp_structure" / "XDATCAR",
    "vaspout": DATA / "vasp_output" / "OUTCAR",
    "vasprun": DATA / "vasp_output" / "vasprun.xml",
}
GEO = DATA / "cp2kout" / "geo.out"
DERIVED = {"periodic_cell", "periodic_structure", "periodic_topology", "fractional_coords"}


def _xyz_information_loss(frame) -> set[str]:
    report = frame.check_export("xyz")
    assert report.ok
    return {field for w in report.warnings if w.code == "information_loss" for field in w.fields}


@pytest.mark.parametrize("reader", READERS)
def test_periodic_geometry_survives_last_frame_selection_and_structure_only(reader):
    path = READERS[reader]
    raw = path.read_bytes()
    job = AutoFileParser(path, capture_source_evidence=True)
    selected = AutoMemoryParser(
        raw, only_last_frame=True, only_extract_structure=True, capture_source_evidence=True
    )
    assert job.source_format == selected.source_format == reader
    assert len(selected) == 1
    final = job[-1]
    assert final.file_frame_index == selected[0].file_frame_index == len(job) - 1
    assert final.source_span == selected[0].source_span
    span = final.source_span
    assert final.source_block_sha256 == sha256(raw[span.start_byte : span.end_byte]).hexdigest()
    assert selected[0].source_block_sha256 == final.source_block_sha256
    assert selected[0].atoms == final.atoms
    assert selected[0].pbc == final.pbc
    np.testing.assert_allclose(selected[0].cell.m_as("angstrom"), final.cell.m_as("angstrom"))
    np.testing.assert_allclose(selected[0].coords.m_as("angstrom"), final.coords.m_as("angstrom"))

    for frame in [*job, selected[0]]:
        assert isinstance(frame.periodic_cell, molop.PeriodicCell)
        crystal = frame.periodic_structure
        assert isinstance(crystal, molop.PeriodicStructure)
        assert isinstance(crystal.cell, molop.PeriodicCell)
        assert isinstance(frame.atoms, list) and crystal.atoms == tuple(frame.atoms)
        assert crystal.pbc == crystal.cell.pbc == frame.periodic_cell.pbc == frame.pbc
        assert crystal.periodic_bonds == frame.periodic_bonds == ()
        vectors = frame.cell.m_as("angstrom")
        positions = frame.coords.m_as("angstrom")
        np.testing.assert_allclose(crystal.cell.vectors.m_as("angstrom"), vectors)
        np.testing.assert_allclose(crystal.coords.m_as("angstrom"), positions)
        np.testing.assert_allclose(frame.fractional_coords, crystal.fractional_coords)
        np.testing.assert_allclose(crystal.fractional_coords @ vectors, positions, atol=1e-12)
        assert frame.bonds == [] and frame.topology_reconstruction_status is None


def test_cp2k_input_output_and_position_sidecar_have_distinct_geometry_evidence():
    initial = AutoFileParser(READERS["cp2kinp"])[0]
    result = AutoFileParser(READERS["cp2kout"])[0]
    assert initial.kind_labels == ["O", "H", "H"]
    assert initial.periodic_structure.kind_labels == tuple(initial.kind_labels)
    assert initial.periodic_cell.pbc == (True, True, True)
    # The CP2K log prints the vectors but omits the periodicity flag.
    assert result.periodic_cell.pbc is None
    np.testing.assert_allclose(
        result.periodic_structure.fractional_coords, initial.periodic_structure.fractional_coords
    )

    bare = AutoFileParser(GEO, only_last_frame=True, capture_source_evidence=True)[0]
    assert bare.atoms == [] and bare.periodic_structure is None
    np.testing.assert_allclose(bare.periodic_cell.vectors.m, np.diag([7, 8, 9]))
    attached = AutoFileParser(
        GEO, sidecars=True, only_last_frame=True, capture_source_evidence=True
    )[0]
    assert attached.source_span == bare.source_span and attached.file_frame_index == 2
    assert attached.coordinate_source == "sidecar"
    assert attached.energies.total_energy == bare.energies.total_energy
    xyz = AutoFileParser(GEO.with_name("geo-pos-1.xyz"))[-1]
    np.testing.assert_allclose(attached.periodic_structure.coords.m, xyz.coords.m)
    assert not np.allclose(attached.periodic_structure.coords.m, initial.coords.m)


@pytest.mark.parametrize("label", ["He", "site"])
def test_cp2k_kind_labels_and_xyz_loss_with_and_without_a_box(label):
    source = (
        f"&FORCE_EVAL\n&SUBSYS\n&COORD\n{label} 0 0 1\n&END\n"
        f"&KIND {label}\nELEMENT He\n&END\n&END\n&END\n"
    )
    unboxed = AutoTextParser(source)[0]
    assert unboxed.cell is unboxed.periodic_cell is unboxed.periodic_structure is None
    boxed = AutoTextParser(
        source.replace("&COORD", "&CELL\nABC 4 5 6\nPERIODIC NONE\n&END\n&COORD")
    )[0]
    assert boxed.periodic_cell.pbc == (False, False, False)
    assert boxed.periodic_structure.atoms == (2,)
    assert boxed.periodic_structure.kind_labels == (label,)
    np.testing.assert_allclose(boxed.periodic_structure.coords.m, unboxed.coords.m)
    for frame in (unboxed, boxed):
        assert ("kind_labels" in _xyz_information_loss(frame)) == (label == "site")
        assert AutoTextParser(frame.format_transform("xyz"))[0].atoms == [2]


def test_legacy_poscar_payload_preserves_units_unwrapped_positions_and_flags():
    source = AutoFileParser(READERS["poscar"], capture_source_evidence=True)[0]
    # Recreate a flat record saved before periodic structures were added.
    payload = source.model_dump(round_trip=True, exclude_defaults=True)
    legacy = {key: value for key, value in payload.items() if not key.startswith("periodic_")}
    legacy.update(cell=source.cell.to("bohr"), coords=source.coords.to("bohr"))
    restored = type(source).model_validate(legacy)
    assert restored.cell.units == atom_ureg.angstrom
    assert restored.periodic_bonds == ()
    assert restored.source_span == source.source_span
    assert isinstance(restored.selective_dynamics, list)
    crystal = restored.periodic_structure
    assert crystal.selective_dynamics == tuple(source.selective_dynamics)
    np.testing.assert_allclose(crystal.fractional_coords[3], [1.1, 0.5, -0.1])
    np.testing.assert_allclose(crystal.coords.m_as("angstrom"), source.coords.m, atol=1e-12)
    np.testing.assert_allclose(crystal.cell.vectors.m_as("angstrom"), source.cell.m)
    with pytest.raises(ValidationError):
        type(source).model_validate({**legacy, "cell": np.eye(3) * atom_ureg.second})


def test_legacy_pickle_keeps_provided_molecular_graph_when_periodic_bonds_are_added():
    source = AutoFileParser(READERS["cp2kinp"])[0]
    payload = source.model_dump(round_trip=True)
    payload.update(
        bonds=[(0, 1, 1, 0), (0, 2, 1, 0)], formal_charges=[0] * 3, formal_num_radicals=[0] * 3
    )
    frame_type = type(source)
    frame = frame_type.model_validate(payload)
    assert frame.rdmol.GetNumBonds() == 2
    graph_fields = {"bonds", "topology_v3000_molblock"}
    graph = frame.model_dump(round_trip=True, include=graph_fields)
    # Old pickles restore via __setstate__, bypassing validation and field defaults.
    state = frame.__getstate__()
    state["__dict__"] = state["__dict__"].copy()
    for name in ("periodic_bonds", "site_properties"):
        state["__dict__"].pop(name, None)
    state["__pydantic_fields_set__"] = state["__pydantic_fields_set__"] - {
        "periodic_bonds",
        "site_properties",
    }
    state["__pydantic_private__"].pop("_bond_geometry", None)
    restored = frame_type.__new__(frame_type)
    restored.__setstate__(state)
    assert restored.periodic_structure.periodic_bonds == restored.periodic_bonds == ()
    assert restored.site_properties == {}
    assert {"periodic_bonds", "site_properties"}.isdisjoint(restored.model_fields_set)
    restored.infer_periodic_bonds(cutoff=1.1 * atom_ureg.angstrom)
    assert len(restored.periodic_bonds) == 2
    assert restored.topology_reconstruction_status == "provided"
    assert restored.model_dump(round_trip=True, include=graph_fields) == graph


@pytest.mark.parametrize("reader", READERS)
def test_periodic_frame_dumps_keep_flat_keys_and_field_selection(reader):
    frame = AutoFileParser(READERS[reader], capture_source_evidence=True)[-1]
    payload = frame.model_dump(round_trip=True)
    assert {"atoms", "coords", "cell", "pbc", "bonds"} <= payload.keys()
    assert DERIVED.isdisjoint(payload)
    assert {"site_properties", "periodic_bonds"}.isdisjoint(payload)
    restored = type(frame).model_validate(payload)
    detached = pickle.loads(pickle.dumps(frame))
    geometry = {"atoms", "coords", "cell", "pbc", "kind_labels", "selective_dynamics"}
    metadata = frame.model_dump(round_trip=True, exclude=geometry)
    snapshot = frame.periodic_structure
    record = json.loads(snapshot.model_dump_json(round_trip=True))
    embedded = type(frame).model_validate({**metadata, "periodic_structure": record})
    for copy in (restored, detached, embedded):
        assert copy.source_block_sha256 == frame.source_block_sha256
        assert copy.pbc == frame.pbc
        crystal = copy.periodic_structure
        assert crystal.atoms == tuple(frame.atoms)
        assert crystal.kind_labels == snapshot.kind_labels
        assert crystal.selective_dynamics == snapshot.selective_dynamics
        np.testing.assert_allclose(copy.periodic_cell.vectors.m, frame.cell.m)
        np.testing.assert_allclose(crystal.coords.m, frame.coords.m)

    included = {"atoms", "coords", "cell", "pbc", *DERIVED}
    units = frame.to_unitless_dump_with_unit_keys(include=included)
    assert set(units) == {"atoms", "coords (angstrom)", "cell (angstrom)", "pbc"}
    assert (
        json.loads(json.dumps(units, allow_nan=False))["cell (angstrom)"] == frame.cell.m.tolist()
    )
    arrays = frame.to_unitless_dump_with_unit_keys(
        include=included, exclude={"atoms", "coords", "pbc"}, array_mode="ndarray"
    )
    assert set(arrays) == {"cell (angstrom)"}
    assert not np.shares_memory(arrays["cell (angstrom)"], frame.cell.m)
    assert frame.topology_reconstruction_status is None


def test_periodic_bonds_stay_separate_from_molecular_topology_and_warn_on_export():
    frame = AutoFileParser(READERS["cp2kinp"])[0]
    frame.infer_periodic_bonds(cutoff=1.1 * atom_ureg.angstrom)
    assert frame.periodic_bonds and frame.periodic_structure.periodic_bonds == frame.periodic_bonds
    assert frame.bonds == [] and frame.topology_reconstruction_status is None
    dump = frame.model_dump(round_trip=True, exclude_defaults=True)
    assert "periodic_bonds" in dump and DERIVED.isdisjoint(dump)
    restored = type(frame).model_validate(dump)
    assert restored.periodic_bonds == frame.periodic_bonds
    assert restored.bonds == [] and restored.topology_reconstruction_status is None
    loss = _xyz_information_loss(restored)
    assert {"cell", "pbc", "periodic_bonds"} <= loss

    molecule = AutoTextParser(restored.format_transform("xyz"))[0]
    assert molecule.atoms == frame.atoms
    assert not {"cell", "pbc", "periodic_bonds", "site_properties", *DERIVED}.intersection(
        molecule.model_dump(round_trip=True)
    )
    assert molecule.rdmol.GetNumBonds() == 2
    assert {tuple(sorted(bond[:2])) for bond in molecule.bonds} == {(0, 1), (0, 2)}
    assert frame.bonds == [] and restored.bonds == []


def test_xdatcar_image_bonds_roundtrip_without_materializing_a_molecular_graph():
    job = AutoFileParser(READERS["xdatcar"], capture_source_evidence=True)
    frame = job[-1]
    # Opposite corners of a half-cell have eight equidistant Na-Cl contacts.
    frame.infer_periodic_bonds(cutoff=2.6 * atom_ureg.angstrom)
    assert len(frame.periodic_bonds) == 8
    assert frame.periodic_topology.bonds == frame.periodic_structure.topology.bonds
    assert frame.periodic_topology.bonds == frame.periodic_bonds
    assert not job[0].periodic_bonds
    payload = frame.to_unitless_dump_with_unit_keys(include={"cell", "pbc", "periodic_bonds"})
    assert len(json.loads(json.dumps(payload, allow_nan=False))["periodic_bonds"]) == 8
    assert frame.bonds == [] and frame.topology_reconstruction_status is None
    restored = pickle.loads(pickle.dumps(job))
    assert restored[-1].periodic_bonds == frame.periodic_bonds
    assert restored[-1].periodic_structure.periodic_bonds == frame.periodic_bonds
    assert restored[-1].source_span == frame.source_span
    assert restored[-1].prev is restored[-2] and not restored[-2].periodic_bonds
    assert not DERIVED.intersection(restored[-1].model_dump(round_trip=True))


def test_batch_filter_selects_only_complete_periodic_last_frames():
    paths = [READERS["vaspout"], READERS["xdatcar"], GEO, GEO.with_name("geo-pos-1.xyz")]
    batch = AutoParser(paths, n_jobs=1, only_last_frame=True)
    assert len(batch) == 4
    selected = batch.filter_custom(
        lambda job: getattr(job[-1], "periodic_structure", None) is not None, n_jobs=1
    )
    assert {job.source_format for job in selected} == {"xdatcar", "vaspout"}
    xdat = selected.filter_by_codec_id("xdatcar", n_jobs=1)[0]
    assert len(xdat) == 1 and xdat[0].configuration_index == 9
    np.testing.assert_allclose(xdat[0].periodic_structure.fractional_coords[:, 0], [0.2, 0.7])
