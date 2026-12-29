"""Periodic edges, their translated neighbors and integer cycle ranks."""

from itertools import product

import numpy as np
import pytest
from pydantic import ValidationError

from molop.io.base_models.data_classes.periodic_cell import PeriodicCell
from molop.io.base_models.data_classes.periodic_topology import (
    PeriodicBond,
    PeriodicComponent,
    PeriodicTopology,
    infer_periodic_bonds,
)
from molop.unit import atom_ureg


_FULL = (True, True, True)
_NONE = (False, False, False)


def _bond(i, j, shift=(0, 0, 0), order=1.0):
    return PeriodicBond(i=i, j=j, image_shift=shift, bond_order=order)


def _coords(values):
    return atom_ureg.Quantity(np.asarray(values), "angstrom")


def test_periodic_bond_uses_the_specified_image_not_the_nearest_image():
    vectors = np.array([[3.0, 0, 0], [1.5, 2.0, 0], [0.5, 1.0, 3.0]])
    cell = PeriodicCell(vectors=_coords(vectors).to("nm"))
    coords = _coords([[0.5, 1, 0.5], [1.0, 1.25, 0]]).to("bohr")
    edge = _bond(np.int64(0), 1, np.array([2, -1, 1]), 1.5)
    expected = np.array([5.5, -0.75, 2.5])
    np.testing.assert_allclose(edge.displacement(coords, cell).m_as("angstrom"), expected)
    np.testing.assert_allclose(
        edge.reversed().displacement(coords, cell).m_as("angstrom"), -expected
    )
    assert edge.distance(coords, cell).m_as("angstrom") == pytest.approx(np.linalg.norm(expected))
    assert edge.reversed().reversed() == edge.reversed().canonical() == edge
    assert edge.reversed().bond_order == 1.5
    with pytest.raises(ValueError, match="index"):
        edge.displacement(coords[:1], cell)
    with pytest.raises(ValueError, match="nonperiodic"):
        edge.displacement(coords, PeriodicCell(vectors=vectors, pbc=(True, False, True)))


def test_periodic_bond_only_converts_and_validates_the_two_endpoints():
    cell = PeriodicCell(vectors=np.eye(3))
    coords = _coords([[0, 0, 0], [np.nan, 0, 0], [4, 0, 0]]).to("nm")
    edge = _bond(2, 0, (2, 0, 0))
    np.testing.assert_allclose(edge.displacement(coords, cell).m, [-2, 0, 0])
    assert edge.distance(coords, cell).m == pytest.approx(2)
    with pytest.raises(ValueError, match="finite"):
        _bond(0, 1).distance(coords, cell)
    for invalid in (coords.m, coords.m * atom_ureg.eV, coords[:, :2], coords[0]):
        with pytest.raises(ValueError):
            edge.displacement(invalid, cell)


def test_periodic_topology_keeps_images_and_orients_both_ends():
    first = _bond(0, 1, order=1.5)
    other = _bond(0, 1, (-1, 0, 0), 2)
    loop = _bond(1, 1, (0, 2, -1))
    topology = PeriodicTopology(
        n_atoms=3,
        pbc=np.array(_FULL),
        bonds=(loop.reversed(), first, first, other.reversed(), first.reversed(), loop),
    )
    assert topology.bonds == (other, first, loop)
    assert topology.neighbors(0) == (other, first)
    assert topology.neighbors(np.int64(1)) == (
        first.reversed(),
        other.reversed(),
        loop.reversed(),
        loop,
    )
    assert [topology.coordination(i) for i in range(3)] == [2, 4, 0]
    assert topology.neighbors(2) == ()
    assert topology.dimensionality == 2
    assert PeriodicTopology.model_validate_json(topology.model_dump_json()) == topology
    updated = topology.model_copy(update={"bonds": (first.reversed(),)})
    assert updated.bonds == (first,)
    assert updated.dimensionality == 0 and updated.coordination(1) == 1
    assert topology.dimensionality == 2 and topology.coordination(1) == 4
    for index in (-1, 3):
        with pytest.raises(IndexError):
            topology.neighbors(index)
    with pytest.raises(TypeError):
        topology.coordination(True)
    with pytest.raises(ValidationError):
        first.i = 1
    with pytest.raises(ValueError):
        first.model_copy(update={"bond_order": -1})


def test_periodic_component_rejects_invalid_indices():
    for indices in ((), (1, 1), (-1, 0), (True,)):
        with pytest.raises(ValueError):
            PeriodicComponent(atom_indices=indices, dimensionality=0)


def test_periodic_model_copy_preserves_explicit_fields_and_nested_defaults():
    edge = PeriodicBond(i=0, j=1)
    edited = edge.model_copy(update={"bond_order": 1.0})
    assert edited.model_fields_set == {"i", "j", "bond_order"}
    assert edge.model_fields_set == edge.model_copy(update={}).model_fields_set == {"i", "j"}
    topology = PeriodicTopology(n_atoms=2, bonds=(edge,))
    copied = topology.model_copy(update={"n_atoms": 3})
    assert copied.model_fields_set == {"n_atoms", "bonds"}
    assert copied.model_dump(exclude_unset=True) == {"n_atoms": 3, "bonds": ({"i": 0, "j": 1},)}
    assert copied.model_copy(update={"pbc": None}).model_fields_set == {"n_atoms", "bonds", "pbc"}


@pytest.mark.parametrize(
    "shift",
    [
        (1, 2),
        (1, 0, 0, 0),
        (True, 0, 0),
        (1.0, 0, 0),
        ("1", 0, 0),
        (0, 1.25, 0),
        (0, 0, np.nan),
        {0, 1, 2},
        [[0, 0, 0]],
        None,
    ],
)
def test_periodic_bond_requires_exact_integer_triples(shift):
    with pytest.raises(ValueError):
        _bond(0, 1, shift)


@pytest.mark.parametrize("i,j", [(-1, 0), (0, -2), (0, 0), (True, 2), (1, 2.0), ("0", 1)])
def test_periodic_bond_rejects_invalid_endpoints_and_origin_self_loop(i, j):
    with pytest.raises(ValueError):
        _bond(i, j)


@pytest.mark.parametrize("order", [-1, 0, np.nan, np.inf, False, np.bool_(True), "1"])
def test_periodic_bond_rejects_invalid_order(order):
    with pytest.raises(ValueError):
        _bond(0, 1, order=order)


def test_periodic_topology_checks_context_and_rejects_conflicting_orders():
    edge = _bond(1, 0, (0, -1, 0))
    for pbc in (None, _NONE, (True, False, True)):
        with pytest.raises(ValueError):
            PeriodicTopology(n_atoms=2, pbc=pbc, bonds=(edge,))
    for flags in ((1, 0, 0), (True,), ("T", "F", "T")):
        with pytest.raises(ValueError):
            PeriodicTopology(n_atoms=1, pbc=flags)
    for count in (1, 0, -1, 2.0, True):
        with pytest.raises(ValueError):
            PeriodicTopology(n_atoms=count, pbc=_FULL, bonds=(edge,))
    with pytest.raises(ValueError, match="Conflicting"):
        PeriodicTopology(n_atoms=2, pbc=_FULL, bonds=(edge, _bond(0, 1, (0, 1, 0), 2)))
    with pytest.raises(ValueError, match="Conflicting"):
        PeriodicTopology(
            n_atoms=1, pbc=_FULL, bonds=(_bond(0, 0, (2, 0, 0)), _bond(0, 0, (-2, 0, 0), 1.5))
        )
    unknown = PeriodicTopology(n_atoms=2, pbc=None, bonds=(_bond(0, 1),))
    assert unknown.coordination(0) == 1 and unknown.dimensionality == 0
    assert PeriodicTopology(n_atoms=0).components == ()


def test_periodic_components_use_net_cycle_translation_not_edge_direction():
    # The first triangle straddles two cell faces but all its paths agree.
    topology = PeriodicTopology(
        n_atoms=9,
        pbc=_FULL,
        bonds=(
            _bond(0, 1, (2, 0, 0)),
            _bond(1, 2, (0, -1, 0)),
            _bond(2, 0, (-2, 1, 0)),
            _bond(3, 4, (3, 1, 0)),
            _bond(3, 4, (4, 2, 0)),
            _bond(3, 4, (5, 3, 0)),
            _bond(5, 5, (1, 0, 1)),
            _bond(5, 5, (0, 1, 1)),
            _bond(6, 7),
            _bond(6, 7, (1, 0, 0)),
            _bond(6, 7, (0, 1, 0)),
            _bond(7, 7, (1, 1, -1)),
        ),
    )
    assert [(c.atom_indices, c.dimensionality, c.kind) for c in topology.components] == [
        ((0, 1, 2), 0, "molecule"),
        ((3, 4), 1, "chain"),
        ((5,), 2, "layer"),
        ((6, 7), 3, "network"),
        ((8,), 0, "molecule"),
    ]
    assert topology.dimensionality == 3


def test_periodic_cycle_rank_is_exact_even_for_large_nearly_parallel_translations():
    m = 10**18
    edges = tuple(_bond(0, 0, s) for s in ((m, 1, 0), (m + 1, 1, 0), (m, 1, 1)))
    for size in (1, 2, 3):
        assert PeriodicTopology(n_atoms=1, pbc=_FULL, bonds=edges[:size]).dimensionality == size


@pytest.mark.parametrize("pbc", [_NONE, (True, False, False), (True, True, False), _FULL])
def test_periodic_search_self_neighbors_for_each_dimension(pbc):
    cell = PeriodicCell(vectors=np.eye(3), pbc=pbc)
    bonds = infer_periodic_bonds([6], _coords([[0, 0, 0]]), cell, cutoff=1.0)
    topology = PeriodicTopology(n_atoms=1, pbc=pbc, bonds=bonds)
    assert topology.dimensionality == len(bonds) == sum(pbc)
    assert topology.coordination(0) == 2 * sum(pbc)


def test_periodic_search_finds_distant_cells_and_multiple_images():
    cell = PeriodicCell(vectors=np.diag([1.0, 3, 4]), pbc=(True, False, False))
    coords = _coords([[-8.75, 0, 0], [11.75, 0, 0]])
    bonds = infer_periodic_bonds(["C", "C"], coords.to("bohr"), cell, cutoff=0.2 * atom_ureg.nm)
    assert bonds == (
        _bond(0, 0, (1, 0, 0)),
        _bond(0, 0, (2, 0, 0)),
        *(_bond(0, 1, (n, 0, 0)) for n in (-22, -21, -20, -19)),
        _bond(1, 1, (1, 0, 0)),
        _bond(1, 1, (2, 0, 0)),
    )
    assert all(edge.bond_order == 1 for edge in bonds)


def test_periodic_search_extreme_shear_requires_large_image_indices():
    cell = PeriodicCell(vectors=[[1, 0, 0], [10000, 0.25, 0], [10, 20, 5]], pbc=(True, True, False))
    assert infer_periodic_bonds([6], _coords([[0, 0, 0]]), cell, cutoff=0.25) == (
        _bond(0, 0, (10000, -1, 0)),
    )


@pytest.mark.parametrize("pbc", list(product((False, True), repeat=3)))
def test_periodic_search_matches_independent_cartesian_enumeration(pbc):
    vectors = np.array([[1.8, 0.3, 0], [3.1, 1.1, 0.1], [-1.2, 0.1, 1.7]])
    rng = np.random.default_rng(58)
    atoms = [1, 7, 6, 14, 8]
    # Offset the source atoms by known integer translations. Exhaustive
    # Cartesian enumeration then needs only a small box around those images.
    images = rng.integers(-30, 30, size=(len(atoms), 3)) * pbc
    xyz = (rng.random((len(atoms), 3)) + images) @ vectors
    cell = PeriodicCell(vectors=vectors, pbc=pbc)
    candidates = np.array(list(product(*(range(-8, 9) if flag else (0,) for flag in pbc))))
    expected = set()
    for i in range(len(atoms)):
        for j in range(i, len(atoms)):
            shifts = candidates + images[i] - images[j]
            lengths = np.linalg.norm(xyz[j] - xyz[i] + shifts @ vectors, axis=1)
            for shift in shifts[(lengths > 0) & (lengths <= 1.15)]:
                if i < j or tuple(shift) > (0, 0, 0):
                    expected.add((i, j, tuple(shift)))
    coords = _coords(xyz)
    found = infer_periodic_bonds(atoms, coords, cell, cutoff=1.15)
    assert len(found) == len(expected)
    assert {(b.i, b.j, b.image_shift) for b in found} == expected
    assert all(b.distance(coords, cell).m_as("angstrom") <= 1.15 for b in found)


def test_periodic_covalent_radii_are_pair_specific_and_cutoff_overrides_scale():
    cell = PeriodicCell(vectors=np.eye(3) * 20)
    coords = _coords([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]])
    atoms = ["H", "H", "C", "C"]
    assert infer_periodic_bonds(atoms, coords, cell) == (_bond(0, 3), _bond(1, 2), _bond(2, 3))
    assert infer_periodic_bonds(atoms, coords, cell, scale=0.7) == (_bond(2, 3),)
    assert len(infer_periodic_bonds(atoms, coords, cell, scale=0.7, cutoff=1.0)) == 4
    assert infer_periodic_bonds([], _coords(np.empty((0, 3))), cell) == ()


def test_periodic_search_scalar_quantity_and_zero_length_contacts():
    cell = PeriodicCell(vectors=np.eye(3) * 10)
    coords = _coords([[0, 0, 0], [10, 0, 0], [9.75, 0, 0]])
    cutoff = atom_ureg.Quantity(np.array(0.025), "nm")
    assert infer_periodic_bonds([6, 6, 6], coords, cell, cutoff=cutoff) == (
        _bond(0, 2, (-1, 0, 0)),
        _bond(1, 2),
    )


@pytest.mark.parametrize("order", [(0, 1, 2), (1, 2, 0), (2, 0, 1)])
@pytest.mark.parametrize("skew", [False, True])
def test_periodic_search_ignores_translated_coincident_sites_in_any_order(order, skew):
    vectors = np.eye(3) * 2
    if skew:
        vectors[0] = [2, 0.23, -0.37]
    cell = PeriodicCell(vectors=vectors)
    point = np.array([0.1, 0.0, 0.0])
    xyz = np.array([[0, 3, 3], point, point + vectors[0]])
    assert infer_periodic_bonds([6] * 3, _coords(xyz[list(order)]), cell, cutoff=0.05) == ()


def test_periodic_search_keeps_short_nonzero_distances_even_when_wrapping_rounds_to_zero():
    cell = PeriodicCell(vectors=np.eye(3) * 2)
    # Subtracting the first atom from the last two can round both to the
    # same float. Their original coordinates still differ.
    coords = _coords([[1, 1, 1], [0, 0, 0], [1e-18, 0, 0]])
    assert infer_periodic_bonds([6] * 3, coords, cell, cutoff=1e-8) == (_bond(1, 2),)
    assert infer_periodic_bonds([6] * 3, coords, cell, cutoff=1e-19) == ()
    coords = _coords([[0, 0, 0], [2, 1e-18, 0], [0, 2 + 1e-12, 0]])
    assert infer_periodic_bonds([6] * 3, coords, cell, cutoff=1e-8) == (
        _bond(0, 1, (-1, 0, 0)),
        _bond(0, 2, (0, -1, 0)),
        _bond(1, 2, (1, -1, 0)),
    )
    tiny = PeriodicCell(vectors=np.eye(3) * 1e-8, pbc=(True, False, False))
    assert infer_periodic_bonds([6], _coords([[1e8, 0, 0]]), tiny, cutoff=1e-8) == (
        _bond(0, 0, (1, 0, 0)),
    )


@pytest.mark.parametrize(
    "options",
    [
        {"cutoff": 0},
        {"cutoff": -1},
        {"cutoff": np.inf},
        {"cutoff": 10**1000},
        {"cutoff": True},
        {"cutoff": "2"},
        {"cutoff": 1 * atom_ureg.eV},
        {"cutoff": np.array([1, 2]) * atom_ureg.angstrom},
        {"scale": False},
        {"scale": np.nan},
        {"scale": 0},
    ],
)
def test_periodic_search_requires_positive_finite_length_and_scale(options):
    with pytest.raises(ValueError):
        infer_periodic_bonds([6], _coords([[0, 0, 0]]), PeriodicCell(vectors=np.eye(3)), **options)


def test_periodic_search_rejects_unknown_pbc_bad_atoms_and_invalid_coordinates():
    points = _coords([[0, 0, 0]])
    with pytest.raises(ValueError, match="periodic"):
        infer_periodic_bonds([1], points, PeriodicCell(vectors=np.eye(3), pbc=None))
    cell = PeriodicCell(vectors=np.eye(3))
    for atoms in ([0], [119], [True], ["Unknown"], [6, 6], []):
        with pytest.raises(ValueError):
            infer_periodic_bonds(atoms, points, cell)
    for coords in (
        points.magnitude,
        points.magnitude * atom_ureg.eV,
        _coords([0, 0, 0]),
        _coords([[0, 0]]),
        _coords([[0, np.inf, 0]]),
        _coords([[1j, 0, 0]]),
    ):
        with pytest.raises(ValueError):
            infer_periodic_bonds([6], coords, cell)


def test_periodic_search_requires_an_ordered_atom_sequence():
    cell = PeriodicCell(vectors=5 * np.eye(3))
    coords = _coords([[0, 0, 0], [1, 0, 0]])
    for atoms in ({6, 8}, frozenset({6, 8}), {6: "C", 8: "O"}, "CO", b"CO", np.array([[6, 8]])):
        with pytest.raises(ValueError, match="ordered sequence"):
            infer_periodic_bonds(atoms, coords, cell, cutoff=1)
    assert infer_periodic_bonds(np.array([6, 8]), coords, cell, cutoff=1) == (_bond(0, 1),)
