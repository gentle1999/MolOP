"""New periodic APIs and edits through the existing mutable frame fields."""

from __future__ import annotations

import pickle
from pathlib import Path

import numpy as np
import pytest

from molop import AutoFileParser, PeriodicBond, PeriodicCell, PeriodicStructure
from molop.io.logic.vasp.structure.frame_models.VASPStructureFileFrame import (
    VASPStructureFileFrameMemory,
)
from molop.unit import atom_ureg


DATA = Path(__file__).parent / "test_files"
POSCAR = DATA / "vasp_structure" / "POSCAR"
GEO = DATA / "cp2kout" / "geo.out"


def _crystal():
    return PeriodicStructure(
        atoms=["H", "O"],
        coords=[[0.25, 0, 0], [3.25, 0, 0]],
        cell=PeriodicCell(vectors=np.diag([4, 5, 6]), pbc=(True, False, False)),
        site_properties={"weight": [1.0, 0.5], "labels": [None, {"ids": [1]}]},
        selective_dynamics=[(True, False, True), (False, False, True)],
    ).with_inferred_bonds(cutoff=1.1)


def _frame(**kwargs):
    return VASPStructureFileFrameMemory.model_validate({"coordinate_mode": "direct", **kwargs})


def test_frame_accepts_typed_cell_or_whole_structure_and_owns_mutable_arrays():
    s = _crystal()
    frame = _frame(periodic_structure=s)
    assert frame.periodic_structure == s
    assert frame.periodic_bonds == (PeriodicBond(i=0, j=1, image_shift=(-1, 0, 0)),)
    assert isinstance(frame.selective_dynamics, list)
    assert frame.periodic_topology == s.topology
    for key in ("periodic_cell", "cell"):
        bare = _frame(atoms=list(s.atoms), coords=s.coords, **{key: s.cell})
        assert bare.periodic_cell == s.cell
        assert bare.periodic_structure.periodic_bonds == ()
    for detached in (s, frame.periodic_structure):
        detached.coords.m[:] = 0
        detached.cell.vectors.m[:] = 0
        detached.site_properties["labels"][1]["ids"].append(2)
    assert frame.periodic_structure == _crystal()
    frame.periodic_cell.vectors.m[:] = 0
    assert frame.periodic_cell == _crystal().cell
    loss = {key for w in frame.check_export("xyz").warnings for key in w.fields}
    assert {"cell", "pbc", "site_properties", "periodic_bonds", "selective_dynamics"} <= loss


def test_nested_fields_reject_ambiguous_data_instead_of_choosing_one_record():
    s = _crystal()
    for args in (
        {"periodic_structure": s, "coords": s.coords},
        {"periodic_structure": s, "pbc": s.pbc},
        {"periodic_structure": s, "periodic_cell": s.cell},
        {"periodic_structure": s, "site_properties": {}},
        {"periodic_cell": s.cell, "cell": s.cell.vectors},
        {"cell": s.cell, "pbc": s.pbc},
    ):
        with pytest.raises(ValueError, match="individual fields"):
            _frame(**args)


def test_apply_wrapped_structure_to_frame_keeps_source_order_and_results():
    frame = AutoFileParser(POSCAR, capture_source_evidence=True)[0]
    frame.site_properties = {"weight": [0.0, 1.0, 1.0, 0.5, 1.0]}
    assert isinstance(frame.site_properties["weight"], tuple)
    frame.infer_periodic_bonds(cutoff=1.1)
    original = frame.periodic_structure
    folded = original.wrap()
    assert folded.topology.components
    assert PeriodicStructure.model_validate(folded) == folded
    assert original.periodic_bonds and original.periodic_bonds != folded.periodic_bonds
    before = frame.model_dump(round_trip=True, exclude={"periodic_bonds", "coords"})
    frame.periodic_structure = folded
    assert frame.periodic_structure == folded
    assert frame.periodic_topology == folded.topology
    assert frame.periodic_bonds == frame.periodic_structure.infer_bonds(cutoff=1.1)
    assert (
        frame.source_span == before["source_span"]
        or frame.source_span.model_dump() == before["source_span"]
    )
    assert frame.selective_dynamics == before["selective_dynamics"]
    assert frame.site_properties == before["site_properties"]
    assert frame.topology_reconstruction_status is None
    for compact in (True, False):
        record = frame.model_dump(round_trip=True, exclude_defaults=compact, warnings="error")
        assert type(frame).model_validate(record).periodic_structure == folded
    with pytest.raises(ValueError, match="same atoms"):
        frame.periodic_structure = folded.supercell((2, 1, 1))
    with pytest.raises(ValueError, match="cannot represent kind_labels"):
        frame.periodic_structure = folded.model_copy(update={"kind_labels": ["name"] * 5})
    assert frame.periodic_structure == folded


@pytest.mark.parametrize(
    "edit",
    [
        "atoms",
        "coords",
        "alias",
        "cell",
        "cell_alias",
        "pbc",
        "typed_cell",
        "replace",
        "remove_cell",
        "remove_coords",
    ],
)
def test_geometry_edits_invalidate_image_assignments_even_before_a_dump(edit):
    frame = _frame(periodic_structure=_crystal())
    assert len(frame.periodic_bonds) == 1
    if edit == "atoms":
        frame.atoms[0] = "C"
    elif edit == "coords":
        frame.coords.m[0, 2] += 1.0
    elif edit == "alias":
        np.asarray(frame.coords.m)[0, 0] = -0.5
    elif edit == "cell":
        frame.cell = 1.2 * frame.cell
    elif edit == "cell_alias":
        np.asarray(frame.cell.m)[0, 0] = 5.5
    elif edit == "pbc":
        frame.pbc = None
    elif edit == "typed_cell":
        frame.cell = PeriodicCell(vectors=np.eye(3))
        assert frame.pbc == (True, True, True)
    elif edit == "replace":
        frame.periodic_cell = PeriodicCell(vectors=np.eye(3))
    elif edit == "remove_cell":
        frame.site_properties = {}
        frame.cell = None
    elif edit == "remove_coords":
        frame.site_properties = {}
        frame.coords = np.empty((0, 3)) * atom_ureg.angstrom
    payload = frame.model_dump(round_trip=True, include={"periodic_bonds"})
    assert payload == {}
    assert frame.periodic_bonds == ()
    assert "periodic_bonds" not in frame.model_fields_set
    if edit in {"remove_cell", "remove_coords"}:
        assert (
            frame.periodic_structure is frame.periodic_topology is frame.fractional_coords is None
        )
    else:
        assert frame.periodic_structure.topology.bonds == ()


def test_physical_geometry_survives_unit_changes_and_molecular_graph_edits():
    frame = _frame(periodic_structure=_crystal())
    original = frame.periodic_bonds
    frame.coords.ito("bohr")
    frame.cell.ito("bohr")
    assert frame.periodic_bonds == original
    frame.cell = frame.cell.to("nanometer")
    frame.coords = frame.coords.to("nanometer")
    frame.charge = 1
    frame.multiplicity = 2
    frame.bonds = [(0, 1, 1, 0)]
    assert frame.periodic_bonds == original
    assert frame.periodic_topology == _crystal().topology
    for copy in (frame.model_copy(deep=True), pickle.loads(pickle.dumps(frame))):
        assert copy.periodic_bonds == original
        np.testing.assert_allclose(copy.fractional_coords, _crystal().fractional_coords)
        copy.coords.m[0, 0] += 0.02
        assert copy.periodic_bonds == () and frame.periodic_bonds == original


def test_invalid_assignments_leave_the_original_frame_usable():
    frame = _frame(periodic_structure=_crystal())
    original = frame.periodic_structure
    for name, value in (
        ("site_properties", {"weight": [0.5]}),
        ("site_properties", {"  ": [0.5, 1]}),
        ("site_properties", {"tags": [{"score": np.inf}, 2]}),
        ("selective_dynamics", [(True, False, True)]),
        ("selective_dynamics", [(1, 0, 0), (True, False, False)]),
        ("cell", None),
        ("cell", np.zeros((3, 3))),
        ("cell", frame.cell.m * atom_ureg.s),
        ("coords", np.empty((0, 3)) * atom_ureg.angstrom),
        ("pbc", (False, True)),
        ("periodic_bonds", [PeriodicBond(i=3, j=0)]),
        ("periodic_bonds", [PeriodicBond(i=1, j=1, image_shift=(0, -1, 0))]),
    ):
        with pytest.raises(ValueError):
            setattr(frame, name, value)
        assert frame.periodic_structure == original
    with pytest.raises(ValueError):
        frame.infer_periodic_bonds(cutoff=0)
    assert frame.periodic_structure == original
    frame.periodic_bonds = [PeriodicBond(i=1, j=0, image_shift=(-1, 0, 0), bond_order=2)]
    assert frame.periodic_bonds == (PeriodicBond(i=0, j=1, image_shift=(1, 0, 0), bond_order=2),)


def test_cp2k_edits_and_incomplete_frames():
    source = AutoFileParser(DATA / "cp2kinp" / "water.inp")[0]
    old = source.periodic_structure
    for labels in (["O", "H"], ["O", "", "H"]):
        with pytest.raises(ValueError, match="kind label"):
            source.kind_labels = labels
    assert source.periodic_structure == old
    source.kind_labels = ("O1", "H1", "H2")
    assert source.kind_labels == ["O1", "H1", "H2"]
    source.periodic_structure = old
    assert source.periodic_structure == old
    bare = AutoFileParser(GEO, only_last_frame=True)[0]
    assert bare.periodic_cell is not None
    assert bare.periodic_topology is bare.fractional_coords is None
    with pytest.raises(ValueError, match="atomic positions"):
        bare.infer_periodic_bonds()
    with pytest.raises(ValueError, match="atomic positions"):
        bare.site_properties = {"mass": []}
    for fields in (
        {"site_properties": {"x": [1, 2]}},
        {"periodic_bonds": [PeriodicBond(i=0, j=1)]},
    ):
        with pytest.raises(ValueError, match="require a cell"):
            _frame(atoms=[1, 8], coords=old.coords[:2], **fields)
    unknown = AutoFileParser(DATA / "cp2kout" / "water.out")[0]
    assert unknown.pbc is None and unknown.periodic_structure is not None
    with pytest.raises(ValueError, match="known periodic axes"):
        unknown.infer_periodic_bonds()
    unknown.pbc = (True, True, True)
    assert len(unknown.infer_periodic_bonds(cutoff=1.1)) == 2


@pytest.mark.parametrize(
    "field", ["cell", "kind_labels", "selective_dynamics", "site_properties", "nested"]
)
def test_frame_rejects_invalid_alias_edits_on_storage(field):
    frame = _frame(periodic_structure=_crystal())
    if field == "cell":
        frame.cell.m[1] = 0
    elif field == "kind_labels":
        frame = AutoFileParser(DATA / "cp2kinp" / "water.inp")[0]
        frame.kind_labels.pop()
    elif field == "selective_dynamics":
        frame.selective_dynamics.pop()
    elif field == "site_properties":
        frame.site_properties["weight"] = (0.5,)
    elif field == "nested":
        frame.site_properties["labels"][1]["ids"].append(np.inf)
    with pytest.raises(ValueError):
        frame.model_dump(round_trip=True)
    with pytest.raises(ValueError):
        pickle.dumps(frame)


def test_model_copy_applies_new_bonds_to_the_right_geometry_and_tracks_changes():
    frame = _frame(periodic_structure=_crystal())
    graph = frame.periodic_topology
    assert graph is frame.periodic_topology and graph.bonds is frame.periodic_bonds
    assert graph.coordination(0) == 1
    copied = frame.model_copy(update={"pbc": None})
    assert copied.periodic_bonds == ()
    with pytest.raises(ValueError, match="known periodic axes"):
        copied.model_copy(update={"periodic_bonds": graph.bonds})
    with_edges = copied.model_copy(
        update={"periodic_bonds": graph.bonds, "periodic_cell": frame.periodic_cell}
    )
    assert with_edges.periodic_structure == frame.periodic_structure
    assert with_edges.periodic_topology == graph
    with_edges.pbc = None
    assert with_edges.periodic_bonds == ()
    no_edges = frame.model_copy(update={"coords": frame.coords * 0.9})
    assert no_edges.periodic_topology.coordination(0) == 0
    assert frame.periodic_topology is graph and frame.periodic_bonds == graph.bonds
    no_edges.periodic_bonds = ()
    assert no_edges.periodic_topology.bonds == ()
    with pytest.raises(ValueError):
        frame.model_copy(update={"periodic_bonds": None})


def test_model_copy_retains_per_site_order_and_clears_metadata_before_dropping_cell():
    frame = _frame(periodic_structure=_crystal())
    swapped = _crystal().model_copy(update={"atoms": [8, 1]})
    with pytest.raises(ValueError, match="same atoms"):
        frame.model_copy(update={"periodic_structure": swapped})
    with pytest.raises(ValueError, match="ordered"):
        frame.atoms = {1, 8}
    with pytest.raises(ValueError, match="ordered"):
        _frame(atoms={1, 8}, coords=frame.coords, cell=frame.cell)
    for update in ({"cell": None, "site_properties": {}}, {"site_properties": {}, "cell": None}):
        copied = frame.model_copy(update=update)
        assert copied.periodic_structure is None and copied.periodic_bonds == ()
        assert copied.site_properties == {}
    assert frame.periodic_structure == _crystal()
