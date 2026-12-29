"""Independent structures, Cartesian geometry and changes of periodic images."""

from __future__ import annotations

import json
import pickle
from itertools import product

import numpy as np
import pytest
from pydantic import TypeAdapter, ValidationError

from molop import PeriodicBond, PeriodicCell, PeriodicStructure, PeriodicTopology
from molop.unit import atom_ureg


SLAB = np.array([[2.0, 0.0, 0.0], [0.5, 1.5, 0.0], [0.5, -1.0, 4.0]])
PBC = (True, True, False)
FRAC = np.array([[-1.25, 0.25, -1.0], [2.5, -1.75, 1.125]])


def _slab():
    return PeriodicStructure.from_fractional(
        cell=PeriodicCell(vectors=SLAB, pbc=PBC),
        atoms=["C", np.int64(8)],
        fractional_coords=FRAC,
        kind_labels=["C1", "O"],
        selective_dynamics=[(True, False, True), (False, False, False)],
        site_properties={"layer": [1, 2], "tags": [{"site": ["a"]}, None]},
        periodic_bonds=[
            PeriodicBond(i=1, j=0, image_shift=(5, -2, 0), bond_order=2),
            PeriodicBond(i=0, j=1),
            PeriodicBond(i=0, j=0, image_shift=(0, -1, 0)),
        ],
    )


def _neighbors(structure, i, n):
    """Observe outgoing displacements without relying on the canonical edge orientation."""
    return sorted(
        (
            bond.j % n,
            bond.bond_order,
            tuple(np.round(bond.displacement(structure.coords, structure.cell).m, 11)),
        )
        for bond in structure.topology.neighbors(i)
    )


def test_structure_owns_positions_cell_and_nested_per_site_values():
    cell = PeriodicCell(vectors=SLAB, pbc=PBC)
    raw = np.array([[0.5, -0.25, 0.0], [2.5, 0.0, -1.0]])
    metadata = [{"label": ["a"]}, None]
    s = PeriodicStructure(
        cell=cell,
        atoms=["C", 8],
        coords=[raw[0] * atom_ureg.nm, raw[1] * atom_ureg.angstrom],
        site_properties={"tags": metadata},
    )
    cell.vectors.m[:] = 0
    raw[:] = 0
    metadata[0]["label"].append("b")
    assert s.atoms == (6, 8) and s.site_properties["tags"][0] == {"label": ["a"]}
    np.testing.assert_array_equal(s.cell.vectors.m, SLAB)
    assert s.coords.units == atom_ureg.angstrom
    np.testing.assert_allclose(s.coords.m, [[5, -2.5, 0], [2.5, 0, -1]])
    np.testing.assert_allclose(s.fractional_coords @ SLAB, s.coords.m, atol=1e-13)
    assert s.topology.bonds == ()
    assert s.pbc == PBC
    assert [c.atom_indices for c in s.topology.components] == [(0,), (1,)]


def test_structure_round_trip_includes_one_source_of_geometry_and_edges():
    s = _slab()
    assert isinstance(s.topology, PeriodicTopology)
    assert s.topology is s.topology
    assert s.topology.dimensionality == 2
    np.testing.assert_allclose(s.fractional_coords, FRAC)
    assert sum(len(s.topology.neighbors(i)) for i in range(2)) == 6
    py = s.model_dump(round_trip=True)
    assert set(py) == {
        "cell",
        "coords",
        "atoms",
        "site_properties",
        "kind_labels",
        "selective_dynamics",
        "periodic_bonds",
    }
    assert py["coords"].units == py["cell"]["vectors"].units == atom_ureg.angstrom
    portable = s.model_dump_json(round_trip=True)
    record = json.loads(portable)
    assert record["cell"] == {"vectors": SLAB.tolist(), "pbc": list(PBC)}
    assert record["coords"] == (FRAC @ SLAB).tolist()
    assert record["atoms"] == [6, 8]
    for mode in ("validation", "serialization"):
        schema = PeriodicStructure.model_json_schema(mode=mode)
        assert set(schema["properties"]) == set(py)
        assert set(schema["required"]) == {"atoms", "cell", "coords"}
    for reloaded in (
        PeriodicStructure.model_validate(py),
        PeriodicStructure.model_validate_json(portable),
        TypeAdapter(PeriodicStructure).validate_python(record),
        pickle.loads(pickle.dumps(s)),
        s.model_copy(),
    ):
        assert reloaded == s
        assert reloaded.topology.components == s.topology.components
        assert not np.shares_memory(reloaded.coords.m, s.coords.m)
    annotated = s.to_unitless_dump_with_unit_keys()
    assert "coords (angstrom)" in annotated and "vectors (angstrom)" in annotated["cell"]
    assert json.loads(json.dumps(annotated))["periodic_bonds"] == record["periodic_bonds"]


@pytest.mark.parametrize(
    "update",
    [
        {"coords": [[0, 0, 0]]},
        {"coords": np.zeros((2, 3)) * atom_ureg.second},
        {"coords": [[True, 0, 0], [1, 2, 3]]},
        {"coords": [[0, 0, 0], [np.inf, 0, 0]]},
        {"coords": np.zeros((2, 3), dtype=complex)},
        {"coords": np.zeros((2, 1, 3))},
        {"coords": np.ma.array(np.zeros((2, 3)), mask=[[1, 0, 0], [0, 0, 0]])},
        {"atoms": ["Xx", "O"]},
        {"atoms": [0, 6]},
        {"atoms": [True, "O"]},
        {"atoms": []},
        {"atoms": ["Fe", 119]},
        {"kind_labels": ["C"]},
        {"kind_labels": ["C1", "  "]},
        {"selective_dynamics": [(True, False, True)]},
        {"selective_dynamics": [[True, False, 1], [False, True, False]]},
        {"site_properties": {"": [1, 2]}},
        {"site_properties": {"foo": [1]}},
        {"site_properties": {"foo": [1, {"a": float("inf")}]}},
        {"periodic_bonds": [{"i": 0, "j": 2}]},
        {"periodic_bonds": [{"i": 0, "j": 1, "image_shift": (0, 0, 1)}]},
        {"periodic_bonds": [{"i": 0, "j": 1}, {"i": 1, "j": 0, "bond_order": 2}]},
        {"fractional_coords": FRAC},
    ],
)
def test_structure_rejects_invalid_geometry_site_data_and_graph_updates(update):
    s = _slab()
    with pytest.raises(ValidationError):
        s.model_copy(update=update)
    assert s == _slab()


def test_distance_uses_shortest_image_while_bonds_keep_their_specified_shift():
    s = PeriodicStructure(
        cell=PeriodicCell(vectors=np.diag([3, 5, 7]), pbc=(True, False, True)),
        atoms=["C", "C"],
        coords=[[0.25, 0, 0], [2.75, 0, 0]],
    )
    assert s.distance(0, np.int64(1)).m_as("angstrom") == pytest.approx(0.5)
    assert s.distance(1, 0, mic=False).m_as("angstrom") == pytest.approx(2.5)
    np.testing.assert_allclose(s.displacement(0, 1).m, [-0.5, 0, 0])
    assert s.infer_bonds() == (PeriodicBond(i=0, j=1, image_shift=(-1, 0, 0)),)
    result = s.with_inferred_bonds(cutoff=0.25 * atom_ureg.nm)
    assert result.periodic_bonds == (*s.infer_bonds(), PeriodicBond(i=0, j=1))
    assert s.periodic_bonds == () and s.topology.dimensionality == 0
    assert result.topology.dimensionality == 1
    single = result.with_bonds([*s.infer_bonds(), s.infer_bonds()[0].reversed()])
    assert single.periodic_bonds == s.infer_bonds()
    assert single.topology.dimensionality == 0
    assert single.topology.components[0].kind == "molecule"
    assert result.with_bonds([]).topology.bonds == ()
    with pytest.raises(IndexError):
        s.distance(-1, 0)
    with pytest.raises(IndexError):
        s.displacement(0, 2)
    with pytest.raises(TypeError):
        s.displacement(0, True)


def test_unknown_periodicity_retains_geometry_and_explicit_zero_shift_bonds():
    s = PeriodicStructure(
        cell=PeriodicCell(vectors=SLAB, pbc=None),
        atoms=[1, 1],
        coords=[[0, 0, 0], [0.75, 0, 0]],
        periodic_bonds=[PeriodicBond(i=0, j=1)],
    )
    assert s.distance(0, 1, mic=False).m == pytest.approx(0.75)
    np.testing.assert_allclose(s.fractional_coords[1], [0.375, 0, 0])
    assert s.topology.pbc is None and s.topology.coordination(1) == 1
    for operation in (s.wrap, s.infer_bonds, lambda: s.distance(0, 1)):
        with pytest.raises(ValueError):
            operation()
    with pytest.raises(ValidationError):
        s.with_bonds([PeriodicBond(i=0, j=1, image_shift=(1, 0, 0))])
    s.cell.pbc = (False, False, False)
    assert s.topology.pbc == s.pbc
    assert s.infer_bonds(cutoff=0.8) == s.periodic_bonds


def test_wrap_updates_the_integer_image_and_keeps_each_bond_vector():
    s = _slab()
    folded = s.wrap()
    np.testing.assert_allclose(folded.fractional_coords, [[0.75, 0.25, -1], [0.5, 0.25, 1.125]])
    np.testing.assert_allclose(s.fractional_coords, FRAC)
    assert [(b.image_shift, b.bond_order) for b in folded.periodic_bonds] == [
        ((0, 1, 0), 1),
        ((-1, 0, 0), 2),
        ((4, -2, 0), 1),
    ]
    assert folded.wrap() == folded
    for i in range(2):
        assert _neighbors(folded, i, 2) == _neighbors(s, i, 2)
    assert folded.topology.components == s.topology.components
    assert folded.kind_labels == s.kind_labels and folded.site_properties == s.site_properties


def test_supercell_reindexes_multicell_negative_images_and_repeats_site_data():
    s = _slab()
    copies = 12
    enlarged = s.supercell((2, np.int64(3), 2))
    assert enlarged.atoms == s.atoms * copies
    assert enlarged.kind_labels == s.kind_labels * copies
    assert enlarged.selective_dynamics == s.selective_dynamics * copies
    assert enlarged.site_properties["layer"] == s.site_properties["layer"] * copies
    enlarged.site_properties["tags"][0]["site"].append("new")
    assert enlarged.site_properties["tags"][2] == s.site_properties["tags"][0] == {"site": ["a"]}
    assert enlarged.pbc == s.pbc
    np.testing.assert_array_equal(enlarged.cell.vectors.m, np.diag([2, 3, 2]) @ SLAB)
    assert len(enlarged.periodic_bonds) == len(s.periodic_bonds) * copies
    assert enlarged.topology.dimensionality == s.topology.dimensionality
    for index, image in enumerate(product(range(2), range(3), range(2))):
        block = enlarged.coords.m[2 * index : 2 * index + 2]
        np.testing.assert_allclose(block, s.coords.m + np.asarray(image) @ SLAB)
        for i in range(2):
            assert _neighbors(enlarged, 2 * index + i, 2) == _neighbors(s, i, 2)
    assert s.supercell((1, 1, 1)) == s


@pytest.mark.parametrize("sizes", [(1, 2), (0, 1, 1), (-1, 2, 2), (1.0, 1, 2), (True, 2, 3)])
def test_supercell_requires_three_positive_integer_counts(sizes):
    with pytest.raises((ValueError, TypeError)):
        _slab().supercell(sizes)


def test_nonperiodic_replicas_do_not_invent_connections_between_copies():
    s = PeriodicStructure(
        atoms=["H"],
        cell=PeriodicCell(vectors=np.eye(3), pbc=(False, False, False)),
        coords=[[0, 0, 0]],
    ).with_inferred_bonds(cutoff=1.1)
    pair = s.supercell((1, 1, 2))
    assert pair.periodic_bonds == ()
    assert len(pair.topology.components) == 2
    assert pair.infer_bonds(cutoff=1.1) == (PeriodicBond(i=0, j=1),)


@pytest.mark.parametrize("pbc", list(product((False, True), repeat=3)))
def test_transformed_graph_matches_an_independent_search_on_a_skew_supercell(pbc):
    s = PeriodicStructure.from_fractional(
        atoms=["C", "C", "C"],
        cell=PeriodicCell(vectors=[[1.1, 0, 0], [1.8, 1.3, 0], [0.5, 1.2, 2.5]], pbc=pbc),
        fractional_coords=[[-1.1, 2.2, 1.8], [0.3, 1.7, 2.0], [-0.5, 1.9, 2.3]],
    ).with_inferred_bonds(cutoff=1.5)
    sizes = tuple(2 if axis else 1 for axis in pbc)
    for changed in (s.wrap(), s.supercell(sizes), s.wrap().supercell(sizes).wrap()):
        assert changed.periodic_bonds == changed.infer_bonds(cutoff=1.5)
        assert changed.topology.dimensionality == s.topology.dimensionality


@pytest.mark.parametrize("field", ["pbc", "coords", "site_properties", "nested"])
def test_structure_rejects_invalid_alias_edits_on_storage(field):
    s = _slab()
    if field == "pbc":
        s.cell.pbc = None
    elif field == "coords":
        s.coords.m[0, 0] = np.nan
    elif field == "site_properties":
        s.site_properties["weight"] = (0.33,)
    elif field == "nested":
        s.site_properties["tags"][0]["site"].append(float("inf"))
    for save in (s.model_dump, s.model_dump_json, lambda: pickle.dumps(s)):
        with pytest.raises(ValueError):
            save()


@pytest.mark.parametrize(
    "update",
    [
        {"atoms": {6, 8}},
        {"kind_labels": frozenset({"C", "O"})},
        {"selective_dynamics": {(True, False, True), (False, True, False)}},
        {"site_properties": {"occupation": {0.5, 1.0}}},
    ],
)
def test_unordered_values_cannot_determine_site_order(update):
    s = _slab()
    with pytest.raises(ValueError, match="ordered"):
        s.model_copy(update=update)


def test_supercell_rejects_unordered_replication_factors():
    with pytest.raises(ValueError, match="ordered"):
        _slab().supercell({1, 2, 3})


def test_structure_copy_preserves_user_field_selection():
    s = PeriodicStructure(atoms=["O"], cell=PeriodicCell(vectors=SLAB), coords=[[1, 2, 3]])
    clone = s.model_copy()
    assert clone.model_fields_set == s.model_fields_set == {"coords", "atoms", "cell"}
    assert clone.with_bonds(()).model_fields_set == s.model_fields_set | {"periodic_bonds"}
    assert clone.model_dump(exclude_unset=True)["cell"].keys() == {"vectors"}


def test_topology_caches_do_not_change_structure_equality_or_pickle_size():
    s = _slab()
    before = pickle.dumps(s)
    assert s.topology.coordination(0) == 4
    assert s.topology.components[0].kind == "layer"
    assert PeriodicTopology.model_validate(s.topology) == s.topology
    assert PeriodicStructure.model_validate(s) == s
    assert pickle.dumps(s) == before
    assert pickle.loads(before) == s
    s.cell.pbc = (True, True, True)
    clone = s.model_copy()
    assert clone == s
    assert clone.topology.pbc == s.topology.pbc
    assert s == PeriodicStructure.model_validate_json(s.model_dump_json())


def test_numpy_site_columns_use_python_values_and_keep_rows_aligned():
    flags = np.array([[True, False, True], [False, True, False]])
    layers = np.array([2, 4])
    spins = np.arange(6).reshape(2, 3)
    s = _slab().model_copy(
        update={
            "selective_dynamics": flags,
            "site_properties": {"layer": layers, "spin": spins},
        }
    )
    flags[:] = False
    layers[:] = spins[:] = 0
    assert s.selective_dynamics == ((True, False, True), (False, True, False))
    assert s.site_properties == {"layer": (2, 4), "spin": ([0, 1, 2], [3, 4, 5])}
    assert s == PeriodicStructure.model_validate_json(s.model_dump_json())
    with pytest.raises(ValueError, match="Masked"):
        s.model_copy(update={"site_properties": {"q": np.ma.array([1, 2], mask=[1, 0])}})


def test_bond_arrays_use_stored_images_including_nonminimal_shifts():
    s = _slab()
    s.coords.ito("bohr")
    s.cell.vectors.ito("nanometer")
    vectors = np.array([b.displacement(s.coords, s.cell).m for b in s.periodic_bonds])
    np.testing.assert_allclose(s.bond_vectors.m_as("angstrom"), vectors)
    np.testing.assert_allclose(s.bond_lengths.m_as("angstrom"), np.linalg.norm(vectors, axis=1))
    isolated = s.with_bonds([])
    assert isolated.bond_vectors.shape == (0, 3)
    assert isolated.bond_lengths.shape == (0,)


def test_graphene_has_three_neighbor_images_and_spans_a_layer_in_a_periodic_box():
    a = 2.46
    sheet = PeriodicStructure.from_fractional(
        cell=PeriodicCell.from_parameters(lengths=[a, a, 12], angles=[90, 90, 120]),
        atoms=["C", "C"],
        fractional_coords=[[0, 0, 0.5], [1 / 3, 2 / 3, 0.5]],
    ).with_inferred_bonds()
    assert sheet.pbc == (True, True, True)
    assert len(sheet.periodic_bonds) == 3
    assert {b.image_shift for b in sheet.topology.neighbors(0)} == {
        (-1, -1, 0),
        (0, -1, 0),
        (0, 0, 0),
    }
    np.testing.assert_allclose(sheet.bond_lengths.m, a / np.sqrt(3))
    assert sheet.topology.coordination(1) == 3
    assert sheet.topology.components[0].kind == "layer"
    assert sheet.topology.dimensionality == 2


def test_diamond_cell_has_four_neighbors_per_site_and_one_three_dimensional_network():
    a = 3.567
    fcc = np.array([[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]])
    diamond = PeriodicStructure.from_fractional(
        cell=PeriodicCell(vectors=a * np.eye(3)),
        atoms=["C"] * 8,
        fractional_coords=np.vstack((fcc, fcc + 0.25)),
    ).with_inferred_bonds()
    assert len(diamond.periodic_bonds) == 16
    np.testing.assert_allclose(diamond.bond_lengths.m, a * np.sqrt(3) / 4)
    graph = diamond.topology
    assert all(graph.coordination(i) == 4 for i in range(8))
    assert len(graph.components) == 1 and graph.components[0].kind == "network"
    assert graph.dimensionality == 3
