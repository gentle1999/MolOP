"""Recover known image labels and bond orders with the installed MolGR backends."""

from math import sqrt

import numpy as np
import pytest

from molop import AutoTextParser, PeriodicBond, PeriodicCell, PeriodicStructure


def _chain_cell(period):
    return PeriodicCell(vectors=np.diag([period, 12.0, 12.0]), pbc=(True, False, False))


def _polyethylene():
    # Tetrahedral C-C-C angles, 1.54 angstrom C-C and 1.09 angstrom C-H.
    half = 1.54 * sqrt(2 / 3)
    a = np.array([0.1, 6.0, 6.0])
    b = a + [half, 1.54 / sqrt(3), 0]
    hydrogens = [
        center + 1.09 * np.array([0, side / sqrt(3), z * sqrt(2 / 3)])
        for center, side in ((a, -1), (b, 1))
        for z in (-1, 1)
    ]
    return PeriodicStructure(
        cell=_chain_cell(2 * half), atoms=[6, 6, 1, 1, 1, 1], coords=[a, b, *hydrogens]
    )


def _polyacetylene(first=1.34, second=1.46, origin=0.0):
    # A planar zigzag with 120-degree angles and alternating backbone lengths.
    period = sqrt(first**2 + second**2 + first * second)
    dx = first * (first + 0.5 * second) / period
    a = np.array([0.25 - origin * period, 6.0, 6.0])
    b = a + [dx, sqrt(first**2 - dx**2), 0]
    ch = 1.085 * ((a - b) / first + (a + [period, 0, 0] - b) / second)
    return PeriodicStructure(
        cell=_chain_cell(period), atoms=[6, 6, 1, 1], coords=[a, b, a + ch, b - ch]
    )


def _polyacetylene_edges(start=0, order=2):
    return [
        PeriodicBond(i=start, j=start + 1, bond_order=order),
        PeriodicBond(i=start, j=start + 1, image_shift=(-1, 0, 0), bond_order=3 - order),
        PeriodicBond(i=start, j=start + 2),
        PeriodicBond(i=start + 1, j=start + 3),
    ]


def _check_extended(source, result, expected, dimension=1):
    assert result.ok, result.issues
    assert result.converged is True and len(result.attempts) >= 2
    assert result.formal_charges == result.radicals == (0,) * len(source.atoms)
    recovered = result.structure
    assert recovered is not source and source.periodic_bonds == ()
    assert recovered.with_bonds(()) == source
    assert set(recovered.periodic_bonds) == set(expected)
    topology = recovered.topology
    assert topology.dimensionality == dimension
    for i, number in enumerate(source.atoms):
        valence = sum(b.bond_order for b in topology.neighbors(i))
        assert valence == {1: 1, 6: 4, 7: 3, 8: 2}[number]


@pytest.mark.parametrize("engine", ["cpp", "python"])
def test_molgr_polyethylene_excludes_terminal_hydrogens_and_observes_both_images(engine):
    source = _polyethylene()
    result = source.reconstruct_periodic_bonds(
        backend="molgr", molgr_backend=engine, repeats=(5, 1, 1), termination="hydrogen"
    )
    assert result.molgr_backend == engine
    expected = [
        PeriodicBond(i=0, j=1, image_shift=(-1, 0, 0)),
        PeriodicBond(i=0, j=1),
        *(PeriodicBond(i=0, j=j) for j in (2, 3)),
        *(PeriodicBond(i=1, j=j) for j in (4, 5)),
    ]
    _check_extended(source, result, expected)
    assert {attempt.cap_count for attempt in result.attempts} == {2}


@pytest.mark.parametrize(
    ("engine", "origin", "first", "second", "order"),
    [("cpp", 0.0, 1.34, 1.46, 2), ("python", 0.5, 1.34, 1.46, 2), ("cpp", 0.1, 1.46, 1.34, 1)],
)
def test_molgr_polyacetylene_double_bond_follows_the_short_link(
    engine, origin, first, second, order
):
    source = _polyacetylene(first, second, origin)
    # Geometric neighbors identify the two images but supply no pi bond.
    assert {b.bond_order for b in source.infer_bonds()} == {1.0}
    result = source.reconstruct_periodic_bonds(backend="molgr", molgr_backend=engine)
    assert result.molgr_backend == engine
    _check_extended(source, result, _polyacetylene_edges(order=order))
    # Cutting the short link takes two H atoms per end, the long link takes one.
    assert {attempt.cap_count for attempt in result.attempts} == {2, 4}


def test_molgr_periodic_bonds_return_to_unwrapped_sites_in_a_rotated_oblique_cell():
    base = _polyacetylene(origin=0.5)
    period = base.cell.vectors.m[0, 0]
    rotation = np.array([[0.6, 0.8, 0], [-0.8, 0.6, 0], [0, 0, 1]])
    # Put the chain along b, then translate each atom by a different number of cells.
    vectors = np.array([[0.75, -12, 0], [period, 0, 0], [0.1, 1, 11]]) @ rotation
    # Small out-of-plane distortions break the exact planar symmetry.
    coords = base.coords.m.copy()
    coords[:, 2] += [0.012, -0.011, 0.018, 0.003]
    source = PeriodicStructure(
        cell=PeriodicCell(vectors=vectors, pbc=(False, True, False)),
        atoms=base.atoms,
        coords=coords @ rotation + np.array([-2, 3, 1, -1])[:, None] * vectors[1],
        kind_labels=["C1", "C2", "H1", "H2"],
        site_properties={"index": [1, 2, 3, 4]},
    )
    result = source.reconstruct_periodic_bonds(backend="molgr")
    # s' = s + t_i - t_j. None of the bond indices are nearest-cell labels.
    expected = [
        PeriodicBond(i=0, j=1, image_shift=(0, -5, 0), bond_order=2),
        PeriodicBond(i=0, j=1, image_shift=(0, -6, 0)),
        PeriodicBond(i=0, j=2, image_shift=(0, -3, 0)),
        PeriodicBond(i=1, j=3, image_shift=(0, 4, 0)),
    ]
    _check_extended(source, result, expected)


def test_molgr_single_carbon_repeat_has_two_directed_double_bonds():
    source = PeriodicStructure(cell=_chain_cell(1.29), atoms=[6], coords=[[0.3, 6, 6]])
    result = source.reconstruct_periodic_bonds(backend="molgr")
    edge = PeriodicBond(i=0, j=0, image_shift=(1, 0, 0), bond_order=2)
    _check_extended(source, result, [edge])
    assert set(result.structure.topology.neighbors(0)) == {edge, edge.reversed()}


def test_molgr_polyyne_resolves_alternating_triple_and_single_bonds():
    source = PeriodicStructure(
        cell=_chain_cell(1.20 + 1.36),
        atoms=[6, 6],
        coords=[[0.25, 6, 6], [0.25 + 1.20, 6, 6]],
    )
    result = source.reconstruct_periodic_bonds(backend="molgr", molgr_backend="cpp")
    expected = [
        PeriodicBond(i=0, j=1, bond_order=3),
        PeriodicBond(i=0, j=1, image_shift=(-1, 0, 0)),
    ]
    _check_extended(source, result, expected)


@pytest.mark.parametrize(
    ("atoms", "first", "second"),
    [pytest.param([6, 7, 1], 1.28, 1.45, id="imine"), pytest.param([7, 7], 1.25, 1.44, id="azo")],
)
def test_molgr_nitrogen_chains_resolve_the_short_double_bond(atoms, first, second):
    # Replace CH by N on one or both sites of the same planar zigzag.
    base = _polyacetylene(first, second)
    source = PeriodicStructure(cell=base.cell, atoms=atoms, coords=base.coords[: len(atoms)])
    result = source.reconstruct_periodic_bonds(backend="molgr", molgr_backend="cpp")
    expected = [
        PeriodicBond(i=0, j=1, bond_order=2),
        PeriodicBond(i=0, j=1, image_shift=(-1, 0, 0)),
    ]
    if atoms[0] == 6:
        expected.append(PeriodicBond(i=0, j=2))
    _check_extended(source, result, expected)


@pytest.mark.parametrize("copies", [2, 3])
def test_molgr_polyacetylene_keeps_the_same_alternation_in_a_nonprimitive_cell(copies):
    source = _polyacetylene().supercell((copies, 1, 1))
    result = source.reconstruct_periodic_bonds(backend="molgr", molgr_backend="cpp")
    # Only the link between the last and first C2H2 units still crosses the cell.
    expected = [PeriodicBond(i=0, j=4 * copies - 3, image_shift=(-1, 0, 0))]
    for i in range(0, 4 * copies, 4):
        expected.extend(
            [
                PeriodicBond(i=i, j=i + 1, bond_order=2),
                PeriodicBond(i=i, j=i + 2),
                PeriodicBond(i=i + 1, j=i + 3),
            ]
        )
        if i:
            expected.append(PeriodicBond(i=i - 3, j=i))
    _check_extended(source, result, expected)
    assert {attempt.cap_count for attempt in result.attempts} == {2, 4}


def test_molgr_polyphenylene_keeps_aromatic_rings_connected_by_single_bonds():
    radius = 1.397
    center = np.array([radius + 0.61, 6.0, 6.0])
    angles = np.pi + np.arange(6) * np.pi / 3
    directions = np.column_stack([np.cos(angles), np.sin(angles), np.zeros(6)])
    # Attach four H atoms. The two para carbons link adjacent rings.
    sites = [1, 2, 4, 5]
    source = PeriodicStructure(
        cell=_chain_cell(2 * radius + 1.48),
        atoms=[6] * 6 + [1] * 4,
        coords=np.vstack(
            [center + radius * directions, center + (radius + 1.08) * directions[sites]]
        ),
    )
    result = source.reconstruct_periodic_bonds(backend="molgr", molgr_backend="cpp")
    expected = [
        PeriodicBond(i=0, j=3, image_shift=(-1, 0, 0)),
        PeriodicBond(i=0, j=5, bond_order=1.5),
        *(PeriodicBond(i=i, j=i + 1, bond_order=1.5) for i in range(5)),
        *(PeriodicBond(i=i, j=j) for j, i in enumerate(sites, 6)),
    ]
    _check_extended(source, result, expected)


def test_molgr_staggered_parallel_polyacetylenes_and_a_water_guest():
    first = _polyacetylene(origin=0.1)
    second = _polyacetylene()
    # The water is finite even though one O-H bond crosses the cell face.
    period = first.cell.vectors.m[0, 0]
    water = [[0.15, 2, 2], [0.15 - 0.957 + period, 2, 2], [0.39, 2.927, 2]]
    source = PeriodicStructure(
        cell=first.cell,
        atoms=first.atoms + second.atoms + (8, 1, 1),
        coords=np.vstack([first.coords.m, second.coords.m + [0.95, 0, 5], water]),
    )
    result = source.reconstruct_periodic_bonds(backend="molgr", molgr_backend="cpp")
    expected = [
        *_polyacetylene_edges(),
        *_polyacetylene_edges(start=4),
        PeriodicBond(i=8, j=9, image_shift=(-1, 0, 0)),
        PeriodicBond(i=8, j=10),
    ]
    _check_extended(source, result, expected)
    assert sorted(c.dimensionality for c in result.structure.topology.components) == [0, 1, 1]


def test_molgr_graphane_layer_keeps_all_three_carbon_images():
    # Tetrahedral chair conformation with alternating out-of-plane C-H groups.
    length = 1.54
    planar = length * sqrt(8 / 9)
    a = planar * sqrt(3)
    vectors = [[a, 0, 0], [a / 2, 1.5 * planar, 0], [0, 0, 12]]
    lower = np.array([0.42, 0.16, 6.0])
    upper = lower + [0, planar, length / 3]
    source = PeriodicStructure(
        cell=PeriodicCell(vectors=vectors, pbc=(True, True, False)),
        atoms=[6, 6, 1, 1],
        coords=[lower, upper, lower - [0, 0, 1.09], upper + [0, 0, 1.09]],
    )
    result = source.reconstruct_periodic_bonds(backend="molgr", molgr_backend="cpp")
    expected = [
        PeriodicBond(i=0, j=1),
        PeriodicBond(i=0, j=1, image_shift=(0, -1, 0)),
        PeriodicBond(i=0, j=1, image_shift=(1, -1, 0)),
        PeriodicBond(i=0, j=2),
        PeriodicBond(i=1, j=3),
    ]
    _check_extended(source, result, expected, dimension=2)


def test_molgr_diamond_primitive_cell_keeps_all_four_tetrahedral_images():
    a = 4 * 1.54 / sqrt(3)
    source = PeriodicStructure(
        cell=PeriodicCell(vectors=(np.ones((3, 3)) - np.eye(3)) * (a / 2)),
        atoms=[6, 6],
        coords=[[0.2] * 3, [0.2 + a / 4] * 3],
    )
    result = source.reconstruct_periodic_bonds(backend="molgr", molgr_backend="cpp")
    shifts = [(0, 0, 0), (-1, 0, 0), (0, -1, 0), (0, 0, -1)]
    expected = [PeriodicBond(i=0, j=1, image_shift=shift) for shift in shifts]
    _check_extended(source, result, expected, dimension=3)


def test_molgr_finite_water_across_two_cell_faces_updates_only_the_frame_periodic_graph():
    vectors = np.array([[7.1, 0.3, 0.4], [0.2, 7.1, 0.3], [0.3, -0.1, 7.9]])
    oxygen = np.array([0.15, 0.14, 2.0])
    water = PeriodicStructure(
        cell=PeriodicCell(vectors=vectors),
        atoms=["O", "H", "H"],
        coords=[
            oxygen,
            oxygen + [-0.957, 0, 0] + vectors[0],
            oxygen + [0.24, -0.927, 0] + vectors[1],
        ],
    )
    frame = AutoTextParser(water.format_transform("cp2kinp", structure_only=True))[0]
    before = frame.periodic_structure
    result = frame.reconstruct_periodic_bonds(backend="molgr", termination="none")
    assert result.ok, result.issues
    assert result.converged is None and len(result.attempts) == 1
    assert result.attempts[0].atom_count == 3 and result.attempts[0].cap_count == 0
    assert frame.periodic_structure == result.structure
    assert result.structure.with_bonds(()) == before
    assert frame.periodic_bonds == (
        PeriodicBond(i=0, j=1, image_shift=(-1, 0, 0)),
        PeriodicBond(i=0, j=2, image_shift=(0, -1, 0)),
    )
    assert frame.periodic_topology.dimensionality == 0
    assert frame.bonds == [] and frame.topology_reconstruction_status is None


@pytest.mark.parametrize(("charge", "multiplicity"), [(-1, 1), (0, 2)])
def test_molgr_distinguishes_hydroxide_and_hydroxyl_at_the_same_boundary(charge, multiplicity):
    source = PeriodicStructure(
        cell=PeriodicCell(vectors=8 * np.eye(3)),
        atoms=["O", "H"],
        coords=[[0.1, 0, 0], [7.16, 0, 0]],
    )
    result = source.reconstruct_periodic_bonds(
        backend="molgr", total_charge=charge, spin_multiplicity=multiplicity
    )
    assert result.ok, result.issues
    assert result.structure.periodic_bonds == (PeriodicBond(i=0, j=1, image_shift=(-1, 0, 0)),)
    assert result.formal_charges == (charge, 0)
    assert result.radicals == (multiplicity - 1, 0)


def test_molgr_rejects_a_polyacetylene_cut_that_reverses_the_bond_orders():
    # A one-H cap on the short bond can give the same inverted pattern at
    # several cluster sizes. Agreement in size alone is insufficient.
    source = _polyacetylene(origin=0.5)
    result = source.reconstruct_periodic_bonds(
        backend="molgr", molgr_backend="cpp", termination="hydrogen"
    )
    assert not result.ok and result.issues
    assert result.structure == source and not result.structure.periodic_bonds


@pytest.mark.parametrize("copies", [1, 2])
@pytest.mark.parametrize("skew", [False, True])
def test_molgr_equivalent_polyacetylene_links_cannot_choose_a_unique_alternation(copies, skew):
    # Both phases satisfy the same local valences at equal C-C distances.
    source = _polyacetylene(first=1.4, second=1.4).supercell((copies, 1, 1))
    if skew:
        # Both carbons in each repeat have the same fractional x. Cuts
        # parallel to the cell face cannot reveal the alternative phase.
        vectors = source.cell.vectors.m.copy()
        vectors[1, 0] = 12 * sqrt(3)
        source = source.model_copy(update={"cell": PeriodicCell(vectors=vectors, pbc=source.pbc)})
    result = source.reconstruct_periodic_bonds(backend="molgr", molgr_backend="cpp")
    assert not result.ok and result.converged is False and result.issues
    assert result.structure == source
    if not skew:
        # In a rectangular cell the cutting plane reveals both phases.
        assert len({attempt.bonds for attempt in result.attempts if attempt.bonds}) > 1


def test_molgr_a_converging_chain_cannot_hide_a_second_ambiguous_chain():
    first = _polyacetylene(origin=0.1)
    equal_link = first.cell.vectors.m[0, 0] / sqrt(3)
    second = _polyacetylene(equal_link, equal_link)
    # A plane cutting the short bond of chain one leaves chain two's cut
    # unchanged. Only a second, disjoint interval reveals the ambiguity.
    source = PeriodicStructure(
        cell=first.cell,
        atoms=first.atoms + second.atoms,
        coords=np.vstack([first.coords.m, second.coords.m + [0.95, 0, 5]]),
    )
    result = source.reconstruct_periodic_bonds(backend="molgr", molgr_backend="cpp")
    assert not result.ok and result.converged is False and result.issues
    assert result.structure == source


def test_molgr_image_roundoff_at_a_termination_threshold_does_not_change_acceptance():
    source = _polyacetylene(1.38, 1.42)
    coords = source.coords.m.copy()
    coords[1] += source.cell.vectors.m[0]
    translated = source.model_copy(update={"coords": coords})
    # In double precision the same C-C distance can read as 1.38 or 1.3799999999999997.
    reference = source.reconstruct_periodic_bonds(backend="molgr", molgr_backend="cpp")
    changed = translated.reconstruct_periodic_bonds(backend="molgr", molgr_backend="cpp")
    assert reference.attempts and changed.attempts
    assert reference.ok == changed.ok
    assert [a.cap_count for a in reference.attempts] == [a.cap_count for a in changed.attempts]
