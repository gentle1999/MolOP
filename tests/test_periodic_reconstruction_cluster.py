"""Finite lifts of periodic graphs and the geometry of their boundary caps."""

from __future__ import annotations

from collections import Counter
from math import sqrt

import numpy as np
import pytest

from molop import PeriodicBond, PeriodicCell, PeriodicStructure
from molop.structure.periodic_reconstruction.cluster import (
    alternate_offsets,
    build_cluster,
    exceeds_cluster_budget,
    required_repeats,
)


ORIGIN = (0.0, 0.0, 0.0)
HALF = (0.5, 0.0, 0.0)
X = (True, False, False)


def _bond(i, j, shift=(0, 0, 0), order=1):
    return PeriodicBond(i=i, j=j, image_shift=shift, bond_order=order)


def _missing(source, cluster):
    """Enumerate missing directed neighbors in the original image convention."""
    count = len(cluster.sites) - cluster.cap_count
    keys = list(zip(cluster.sites[:count], cluster.images[:count], strict=True))
    real = set(keys)
    assert len(real) == count
    assert tuple(cluster.sites[k] for k in cluster.center) == tuple(range(len(source.atoms)))
    expected = source.coords.m_as("angstrom")[list(cluster.sites[:count])] + np.asarray(
        cluster.images[:count]
    ) @ source.cell.vectors.m_as("angstrom")
    np.testing.assert_allclose(cluster.coords[:count], expected, atol=1e-12)
    assert cluster.sites[count:] == (-1,) * cluster.cap_count
    assert cluster.symbols[count:] == ("H",) * cluster.cap_count
    assert len(cluster.cap_parents) == cluster.cap_count
    missing = []
    for k, (site, image) in enumerate(keys):
        for edge in source.topology.neighbors(site):
            other = tuple(np.add(image, edge.image_shift))
            if (edge.j, other) not in real:
                assert k not in cluster.center
                missing.append((k, edge))
    return missing


def _chain(first=1.34, second=1.46, origin=0.25):
    a = sqrt(first**2 + second**2 + first * second)
    x = (first**2 + 0.5 * first * second) / a
    c0 = np.array([origin, 6.0, 6.0])
    c1 = c0 + [x, sqrt(first**2 - x**2), 0.0]
    ch = 1.085 * ((c0 - c1) / first + (c0 + [a, 0, 0] - c1) / second)
    return PeriodicStructure(
        cell=PeriodicCell(vectors=np.diag([a, 12.0, 12.0]), pbc=X),
        atoms=["C", "C", "H", "H"],
        coords=[c0, c1, c0 + ch, c1 - ch],
    ).with_inferred_bonds()


def test_unfolds_disconnected_molecules_and_a_ring_without_creating_extra_images():
    h = np.array([[7.1, 0.3, 0.4], [0.2, 7.1, 0.3], [0.3, -0.1, 7.9]])
    xyz = np.array([[0, 0, 0], [-0.957, 0, 0], [0.24, -0.927, 0], [4, 4, 4], [4, 5, 4], [5, 4, 4]])
    translations = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 0], [-6, 3, 1], [2, 1, -2]])
    source = PeriodicStructure(
        cell=PeriodicCell(vectors=h),
        atoms=[8, 1, 1, 6, 6, 6],
        coords=xyz + translations @ h,
        periodic_bonds=[
            _bond(i, j, translations[i] - translations[j])
            for i, j in [(0, 1), (0, 2), (3, 4), (4, 5), (5, 3)]
        ],
    )
    source.coords.ito("bohr")
    source.cell.vectors.ito("nm")
    assert required_repeats(source, ORIGIN) == (1, 1, 1)
    assert alternate_offsets(source, (True, True, True)) == ()
    for repeats in ((1, 1, 1), (3, 3, 3)):
        cluster = build_cluster(source, repeats, ORIGIN, "auto", max_atoms=162)
        assert not cluster.cap_count and not _missing(source, cluster)
        for component in ([0, 1, 2], [3, 4, 5]):
            positions = cluster.coords[[cluster.center[i] for i in component]]
            np.testing.assert_allclose(
                positions - positions[0], xyz[component] - xyz[component[0]], atol=1e-13
            )


def test_diagonal_multi_image_self_edges_count_corner_cuts_once():
    source = PeriodicStructure(
        cell=PeriodicCell(vectors=[[2, 0, 0], [0.5, 2, 0], [0, 0, 5]], pbc=(True, True, False)),
        atoms=["C"],
        coords=[[13.0, -3.5, 0.0]],
        periodic_bonds=[_bond(0, 0, (2, -1, 0)), _bond(0, 0, (-1, -1, 0))],
    )
    assert required_repeats(source, ORIGIN) == (5, 3, 1)
    assert alternate_offsets(source, (True, True, False)) == ()
    cluster = build_cluster(source, (5, 3, 1), ORIGIN, "hydrogen", max_atoms=47)
    missing = _missing(source, cluster)
    assert len(missing) == cluster.cap_count == 32
    assert Counter(cluster.cap_parents) == Counter(k for k, _ in missing)
    with pytest.raises(ValueError, match="central"):
        build_cluster(source, (3, 3, 1), ORIGIN, "none", max_atoms=99)
    with pytest.raises(ValueError, match="max_atoms"):
        build_cluster(source, (5, 3, 1), ORIGIN, "hydrogen", max_atoms=46)
    assert exceeds_cluster_budget(source, (5, 3, 1), (ORIGIN,), "hydrogen", 46)
    assert not exceeds_cluster_budget(source, (5, 3, 1), (ORIGIN,), "hydrogen", 47)
    # Two hops along a multi-image bond reach offsets up to four cells away.
    shell = build_cluster(source, (9, 5, 1), ORIGIN, "hydrogen", max_atoms=40, shell_depth=2)
    assert len(shell.sites) - shell.cap_count == 13
    origin = shell.images[shell.center[0]]
    assert tuple(np.add(origin, (4, -2, 0))) in shell.images
    missing = _missing(source, shell)
    assert shell.cap_count == len(missing) == 20
    assert Counter(shell.cap_parents) == Counter(k for k, _ in missing)


@pytest.mark.parametrize("depth", [0, -1, 1.5, False])
def test_shell_depth_requires_a_positive_integer(depth):
    with pytest.raises(ValueError, match="shell_depth"):
        build_cluster(_chain(), (3, 1, 1), ORIGIN, "auto", max_atoms=32, shell_depth=depth)


def test_budget_checks_multiple_caps_on_alternate_cuts():
    source = _chain()
    # Four atoms in each of three cells, plus either two or four hydrogens.
    repeats = (3, 1, 1)
    assert not exceeds_cluster_budget(source, repeats, (ORIGIN,), "auto", 14)
    assert exceeds_cluster_budget(source, repeats, (ORIGIN, HALF), "auto", 15)
    assert not exceeds_cluster_budget(source, repeats, (ORIGIN, HALF), "auto", 16)
    assert not exceeds_cluster_budget(source, repeats, (ORIGIN, HALF), "none", 12)
    with pytest.raises(ValueError, match="max_atoms"):
        build_cluster(source, repeats, ORIGIN, "auto", max_atoms=3, shell_depth=1)


def test_different_cut_inside_a_half_cell_keeps_all_hydrogens_with_their_parent():
    source = _chain(origin=0.025)
    assert np.max(source.fractional_coords[:2, 0]) < 0.5
    (alt,) = alternate_offsets(source, X)
    assert source.fractional_coords[0, 0] < alt[0] < source.fractional_coords[1, 0]
    assert alt[1:] == (0, 0)
    for offset, expected in ((ORIGIN, 2), (alt, 4)):
        assert required_repeats(source, offset) == (3, 1, 1)
        cluster = build_cluster(source, (3, 1, 1), offset, "auto", max_atoms=16)
        missing = _missing(source, cluster)
        assert len(missing) == 2 and cluster.cap_count == expected
        assert all(edge.i < 2 and edge.j < 2 for _, edge in missing)
        assert Counter(cluster.cap_parents) == Counter({k: expected // 2 for k, _ in missing})


@pytest.mark.parametrize("copies", [1, 2, 4])
def test_alternate_cut_must_cross_the_other_phase_in_an_already_repeated_cell(copies):
    source = _chain().supercell((copies, 1, 1))
    (offset,) = alternate_offsets(source, X)
    if copies == 1:
        assert offset[0] == 0.5
    else:
        assert 0 < offset[0] < 1 / copies
    for cut, length, caps in ((ORIGIN, 1.46, 2), (offset, 1.34, 4)):
        cluster = build_cluster(source, (3, 1, 1), cut, "auto", max_atoms=60)
        assert cluster.cap_count == caps
        for _, edge in _missing(source, cluster):
            assert edge.distance(source.coords, source.cell).m == pytest.approx(length)


@pytest.mark.parametrize("pbc", [X, (True, True, True)])
@pytest.mark.parametrize("copies", [1, 2, 3])
def test_a_tilted_transverse_cell_cannot_hide_a_second_chain_cut(pbc, copies):
    base = _chain()
    x, y, _ = base.coords.m[1] - base.coords.m[0]
    h = base.cell.vectors.m.copy()
    h[1, 0] = h[1, 1] * x / y
    h[2, 0] = -1.7
    shifts = np.array([[3, 6, 4], [-2, 2, 1], [9, -2, 0], [0, 7, -6]]) * pbc
    source = (
        PeriodicStructure(
            cell=PeriodicCell(vectors=h, pbc=pbc),
            atoms=base.atoms,
            coords=base.coords.m + shifts @ h,
        )
        .with_inferred_bonds()
        .supercell((copies, 1, 1))
    )
    # A cut parallel to the tilted face could not separate the two C sites.
    frac = source.fractional_coords[:, 0] * copies
    assert frac[0] - frac[1] == pytest.approx(round(frac[0] - frac[1]))
    (offset,) = alternate_offsets(source, X)
    lengths = []
    for cut in (ORIGIN, offset):
        assert required_repeats(source, cut) == (3, 1, 1)
        cluster = build_cluster(source, (3, 1, 1), cut, "auto", max_atoms=50)
        missing = _missing(source, cluster)
        assert len(missing) == 2
        lengths.append(missing[0][1].distance(source.coords, source.cell).m)
    assert sorted(lengths) == pytest.approx([1.34, 1.46])


@pytest.mark.parametrize(
    ("length", "other", "caps"),
    [
        (1.38, 1.38, 2),
        (1.25, 1.25, 4),
        (1.24, 1.50, 6),
        # Only well separated competing links support the longer cutoffs.
        (1.38, 1.50, 4),
        (1.25, 1.50, 6),
        (1.43, 1.50, 2),
        (1.30, 1.50, 4),
    ],
)
def test_automatic_cap_thresholds_are_stable_under_independent_image_changes(length, other, caps):
    cell = PeriodicCell(vectors=np.diag([length + other, 8.0, 8.0]), pbc=X)
    for shift in (-100, -1, 0, 1, 100):
        positions = [[0.2, 0, 0], [length + 0.2 + shift * (length + other), 0, 0]]
        source = PeriodicStructure(
            cell=cell, atoms=["C", "C"], coords=positions
        ).with_inferred_bonds()
        (offset,) = alternate_offsets(source, X)
        cluster = build_cluster(source, (3, 1, 1), offset, "auto", max_atoms=12)
        assert len(_missing(source, cluster)) == 2
        assert cluster.cap_count == caps


def test_independent_backbones_share_a_cut_only_inside_their_common_gap():
    source = PeriodicStructure.from_fractional(
        cell=PeriodicCell(vectors=np.diag([5.0, 6.0, 7.0]), pbc=(True, True, False)),
        atoms=[6] * 8,
        fractional_coords=[
            [0.05, 0.2, 0.2],
            [0.24, 0.2, 0.2],
            [0.13, 0.2, 0.5],
            [0.31, 0.2, 0.5],
            [0.65, 0.2, 0.8],
            [0.91, 0.2, 0.8],
            [0.3, 0.2, 0.9],
            [0.3, 0.75, 0.9],
        ],
        periodic_bonds=[
            *(_bond(i, i + 1) for i in (0, 2, 4, 6)),
            *(_bond(i, i + 1, (-1, 0, 0)) for i in (0, 2, 4)),
            _bond(6, 7, (0, -1, 0)),
        ],
    )
    cuts = alternate_offsets(source, (True, True, False))
    assert len(cuts) == 3 and all(np.count_nonzero(row) == 1 for row in cuts)
    assert 0.13 < cuts[0][0] < 0.24
    assert 0.65 < cuts[1][0] < 0.91
    assert cuts[2] == (0, 0.5, 0)
    assert alternate_offsets(source, X) == cuts[:2]


def test_supports_long_translated_side_branches_and_transverse_periodic_faces():
    source = PeriodicStructure(
        cell=PeriodicCell(vectors=np.diag([2.5, 5.0, 9.0])),
        atoms=["C", "C", "C", "H"],
        coords=[[0.2, 4.8, 0], [1.45, 0.5, 0], [7.7, 3.3, 0], [-4.8, 2.2, 0]],
        periodic_bonds=[
            _bond(0, 1, (0, 1, 0)),
            _bond(0, 1, (-1, 1, 0)),
            _bond(0, 2, (-3, 0, 0)),
            _bond(2, 3, (5, 0, 0)),
        ],
    )
    for offset in (ORIGIN, HALF):
        assert required_repeats(source, offset) == (3, 1, 1)
        cluster = build_cluster(source, (3, 1, 1), offset, "auto", max_atoms=16)
        assert {e.i for _, e in _missing(source, cluster)} == {0, 1}
        assert cluster.cap_count == 2


@pytest.mark.parametrize("link", [1.48, 1.397, 1.35])
def test_periodic_phenylene_keeps_the_whole_local_ring_across_the_cut(link):
    radius = 1.397
    angles = np.arange(6) * np.pi / 3
    xyz = np.column_stack((np.cos(angles), np.sin(angles), np.zeros(6))) * radius
    source = (
        PeriodicStructure(
            cell=PeriodicCell(vectors=np.diag([2 * radius + link, 12, 12]), pbc=X),
            atoms=["C"] * 6,
            coords=xyz + [0.6, 6, 6],
        )
        .with_inferred_bonds()
        .wrap()
    )
    assert len(source.periodic_bonds) == 7
    assert alternate_offsets(source, X) == ()
    for offset in (ORIGIN, HALF):
        cluster = build_cluster(source, (3, 1, 1), offset, "hydrogen", max_atoms=20)
        for _, edge in _missing(source, cluster):
            assert {edge.i, edge.j} == {0, 3}
            assert edge.distance(source.coords, source.cell).m == pytest.approx(link)
        assert cluster.cap_count == 2


@pytest.mark.parametrize(
    ("order", "termination", "count"),
    [(1, "none", 0), (2, "hydrogen", 1), (2, "auto", 2), (3, "auto", 3)],
)
def test_explicit_orders_control_only_automatic_termination(order, termination, count):
    source = PeriodicStructure(
        cell=PeriodicCell(vectors=np.diag([3, 7, 7]), pbc=X),
        atoms=["C", "C"],
        coords=[[0, 0, 0], [1.5, 0, 0]],
        periodic_bonds=[_bond(0, 1), _bond(0, 1, (-1, 0, 0), order)],
    )
    cluster = build_cluster(source, (3, 1, 1), ORIGIN, termination, max_atoms=12)
    assert cluster.cap_count == 2 * count
    assert len(_missing(source, cluster)) == 2
    for parent in set(cluster.cap_parents):
        caps = cluster.coords[6:][np.array(cluster.cap_parents) == parent]
        directions = (caps - cluster.coords[parent]) / 1.09
        assert len(directions) == count
        np.testing.assert_allclose(directions @ directions.T, (4 * np.eye(count) - 1) / 3)


def test_automatic_caps_respect_equivalent_sites_and_existing_saturation():
    source = PeriodicStructure(
        cell=PeriodicCell(vectors=np.diag([1.29, 9.0, 9.0]), pbc=X),
        atoms=["C"],
        coords=[[0.5, 0, 0]],
        periodic_bonds=[_bond(0, 0, (1, 0, 0))],
    )
    assert build_cluster(source, (3, 1, 1), ORIGIN, "auto", max_atoms=7).cap_count == 4
    full = source.model_copy(
        update={
            "atoms": ["C", "H", "H"],
            "coords": [[0.5, 0, 0], [0.5, 1.09, 0], [0.5, -1.09, 0]],
            "periodic_bonds": [*source.periodic_bonds, _bond(0, 1), _bond(0, 2)],
        }
    )
    assert build_cluster(full, (3, 1, 1), ORIGIN, "auto", max_atoms=11).cap_count == 2
    equal = _chain(first=1.40, second=1.40)
    for offset in (ORIGIN, HALF):
        assert build_cluster(equal, (3, 1, 1), offset, "auto", max_atoms=14).cap_count == 2


@pytest.mark.parametrize(
    ("repeats", "offset", "termination", "limit", "message"),
    [
        ((2, 1, 1), ORIGIN, "auto", 30, "odd"),
        ((True, 1, 1), ORIGIN, "auto", 30, "odd"),
        ((3, 1, 3), ORIGIN, "auto", 60, "nonperiodic"),
        ((3, 1, 1), (0, 0.1, 0), "auto", 60, "nonperiodic"),
        ((3, 1, 1), (np.nan, 0, 0), "auto", 60, "finite"),
        ((3, 1, 1), ORIGIN, "invalid", 60, "termination"),
        ((3, 1, 1), ORIGIN, "none", 0, "max_atoms"),
        ((10**100 + 1, 1, 1), ORIGIN, "none", 100, "max_atoms"),
    ],
)
def test_invalid_cluster_or_oversized_tile_request(repeats, offset, termination, limit, message):
    with pytest.raises(ValueError, match=message):
        build_cluster(_chain(), repeats, offset, termination, max_atoms=limit)


def test_unknown_boundaries_and_unsupported_termination_are_explicit():
    structure = PeriodicStructure(
        cell=PeriodicCell(vectors=np.eye(3) * 2, pbc=None), coords=[[0, 0, 0]], atoms=["Fe"]
    )
    with pytest.raises(ValueError, match="pbc"):
        required_repeats(structure, ORIGIN)
    structure.cell.pbc = X
    iron = structure.with_bonds([_bond(0, 0, (1, 0, 0))])
    with pytest.raises(ValueError, match="termination on Fe"):
        build_cluster(iron, (3, 1, 1), ORIGIN, "auto", max_atoms=10)
    assert not build_cluster(iron, (3, 1, 1), ORIGIN, "none", max_atoms=3).cap_count
