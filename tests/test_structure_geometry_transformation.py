import sys
from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem

from molop.io.base_models.Molecule import Molecule
from molop.structure.GeometryTransformation import (
    fibonacci_sphere,
    get_geometry_info,
    get_random_vector,
    is_overlap,
    merge_mols,
    merge_mols_directly,
    rotate_anchor_to_axis,
    rotate_anchor_to_plane,
    rotate_mol_anchor_to_axis,
    rotate_mol_anchor_to_plane,
    set_conformer_position,
    standard_orient,
    standard_orient_all_conformer,
    translate_anchor,
    translate_mol,
    translate_mol_anchor,
    translate_sub_mol,
    unique_conformer,
    xyz_to_point,
)


sys.path.append(str(Path(__file__).resolve().parent))

from _helpers_structure import build_rdmol_with_conformer


@pytest.fixture
def shifted_graph():
    mol = Chem.MolFromSmiles("CCO")
    set_conformer_position(mol, np.array([[3, 1, 2], [3, 2, 2], [3, 2, 4]]), conformer_id=8)
    return mol


def test_molecule_orientation_uses_the_same_conformer_as_its_coordinates(shifted_graph):
    mol = Molecule.from_rdmol(shifted_graph)
    before = mol.coords.magnitude.copy()
    oriented = mol.standard_orient([0, 1, 2, 100])
    np.testing.assert_allclose(
        oriented.coords.magnitude, [[0, 0, 0], [1, 0, 0], [1, 2, 0]], atol=1e-12
    )
    np.testing.assert_array_equal(mol.coords.magnitude, before)
    assert oriented.rdmol.GetConformer().GetId() == 8


def test_invalid_final_anchor_does_not_leave_a_partial_orientation(shifted_graph):
    before = shifted_graph.GetConformer().GetPositions()
    with pytest.raises(IndexError):
        standard_orient(shifted_graph, [0, 1, 7], conformer_id=8)
    np.testing.assert_array_equal(shifted_graph.GetConformer().GetPositions(), before)


def test_numpy_atom_indices_work_across_geometry_and_topology(shifted_graph):
    mol = Molecule.from_rdmol(shifted_graph)
    assert get_geometry_info(shifted_graph, np.array([1, 2])) == pytest.approx(2)
    assert mol.geometry_analysis(np.array([1, 2, 3]), one_start=True) == pytest.approx(90)
    reordered = mol.reset_atom_index(mapping_indice=np.array([2, 0]))
    assert reordered.atoms == [8, 6, 6]
    np.testing.assert_allclose(reordered.coords.magnitude, mol.coords.magnitude[[2, 0, 1]])
    moved = translate_sub_mol(shifted_graph, xyz_to_point([1, 0, 0]), np.array([1]), 8)
    np.testing.assert_allclose(moved.GetConformer().GetPositions()[:, 0], [3, 4, 3])


@pytest.mark.parametrize("bad", [True, np.bool_(False), 1.0])
def test_atom_positions_reject_masks_and_floats(shifted_graph, bad):
    mol = Molecule.from_rdmol(shifted_graph)
    with pytest.raises(TypeError):
        mol.geometry_analysis([bad, 2], one_start=True)
    with pytest.raises(TypeError):
        mol.reset_atom_index(mapping_indice=[bad])
    with pytest.raises(TypeError):
        translate_sub_mol(shifted_graph, xyz_to_point([1, 2, 3]), [bad], 8)


@pytest.mark.parametrize("style", ["pairs", "candidates", "array"])
def test_rmsd_accepts_single_and_multiple_atom_maps_without_mutating_inputs(shifted_graph, style):
    mol = Molecule.from_rdmol(shifted_graph)
    reordered = mol.reset_atom_index(mapping_indice=[2, 1, 0])
    pairs = [(0, 2), (1, 1), (2, 0)]
    mapping = {
        "pairs": pairs,
        "candidates": [[(i, i) for i in range(3)], pairs],
        "array": np.array(pairs),
    }
    before = mol.coords.magnitude.copy()
    assert mol.compare_rmsd(reordered, map=mapping[style], weights=np.ones(3)) == pytest.approx(
        0, abs=1e-6
    )
    np.testing.assert_array_equal(mol.rdmol.GetConformer().GetPositions(), before)


@pytest.mark.parametrize("mapping", [[(0, 4)], [(-1, 0)], [(0, 1, 2)], [[]], [(0, 0), (0, 1)]])
def test_invalid_rmsd_map_is_rejected_before_rdkit(shifted_graph, mapping):
    mol = Molecule.from_rdmol(shifted_graph)
    with pytest.raises(ValueError, match="atom map"):
        mol.compare_rmsd(mol, map=mapping)


@pytest.mark.parametrize("weights", [[1], [1, 0], [-1, 2], [np.inf, 1], [1, np.nan], [[1, 2]]])
def test_rmsd_rejects_invalid_weights_for_partial_maps(shifted_graph, weights):
    mol = Molecule.from_rdmol(shifted_graph)
    with pytest.raises(ValueError, match="weights"):
        mol.compare_rmsd(mol, map=[(0, 0), (2, 2)], weights=weights)


def test_rmsd_indices_and_weights_apply_after_hydrogen_removal(shifted_graph):
    mol = Molecule.from_rdmol(Chem.AddHs(shifted_graph, addCoords=True))
    assert mol.compare_rmsd(mol, ignore_H=True, weights=[1, 1, 2]) == pytest.approx(0, abs=1e-6)
    with pytest.raises(ValueError, match="out of range"):
        mol.compare_rmsd(mol, map=[(3, 3)], ignore_H=True)


def test_xyz_to_point_accepts_valid_xyz() -> None:
    point = xyz_to_point([1, 2.5, -3.0])
    assert (point.x, point.y, point.z) == pytest.approx((1.0, 2.5, -3.0), abs=1e-12)


@pytest.mark.parametrize(
    "bad_xyz",
    [
        [1.0, 2.0],
        [1.0, 2.0, 3.0, 4.0],
        np.array([[0.0, 1.0], [2.0, 3.0]]),
    ],
)
def test_xyz_to_point_rejects_invalid_shape(bad_xyz: list[float] | np.ndarray) -> None:
    with pytest.raises(AssertionError, match="xyz must have length 3"):
        xyz_to_point(bad_xyz)


def test_translate_anchor_handles_scalar_and_sequence_indices() -> None:
    pos = np.array(
        [
            [1.0, 2.0, 3.0],
            [2.0, 2.0, 3.0],
            [1.0, 4.0, 3.0],
        ]
    )

    translated_scalar = translate_anchor(pos, 0)
    translated_sequence_single = translate_anchor(pos, [0])
    translated_sequence_mean = translate_anchor(pos, [0, 1])

    assert translated_scalar == pytest.approx(translated_sequence_single, abs=1e-12)
    assert translated_scalar[0] == pytest.approx((0.0, 0.0, 0.0), abs=1e-12)
    assert translated_sequence_mean[0] == pytest.approx((-0.5, 0.0, 0.0), abs=1e-12)
    assert translated_sequence_mean[1] == pytest.approx((0.5, 0.0, 0.0), abs=1e-12)


def test_translate_anchor_rejects_invalid_index_types() -> None:
    pos = np.array([[1.0, 2.0, 3.0], [2.0, 2.0, 3.0]])

    with pytest.raises(TypeError, match="idx must be int or sequence of int"):
        translate_anchor(pos, 1.5)  # type: ignore[arg-type]

    with pytest.raises(AssertionError, match="idx must be int or sequence of int"):
        translate_anchor(pos, [0, "bad"])  # type: ignore[list-item]


@pytest.mark.parametrize("axis", ["x", "y", "z"])
def test_rotate_anchor_to_axis_aligns_anchor_to_requested_axis(axis: str) -> None:
    positions = np.array([[0.0, 0.0, 0.0], [1.0, 2.0, 3.0]])
    rotated = rotate_anchor_to_axis(positions, 1, axis)  # type: ignore[arg-type]

    anchor = rotated[1]
    if axis == "x":
        assert anchor[1] == pytest.approx(0.0, abs=1e-10)
        assert anchor[2] == pytest.approx(0.0, abs=1e-10)
    elif axis == "y":
        assert anchor[0] == pytest.approx(0.0, abs=1e-10)
        assert anchor[2] == pytest.approx(0.0, abs=1e-10)
    else:
        assert anchor[0] == pytest.approx(0.0, abs=1e-10)
        assert anchor[1] == pytest.approx(0.0, abs=1e-10)


@pytest.mark.parametrize("plane", ["xy", "yx", "yz", "zy", "zx", "xz"])
def test_rotate_anchor_to_plane_rotates_deterministically(plane: str) -> None:
    positions = np.array([[0.0, 0.0, 0.0], [1.0, 2.0, 3.0], [2.0, 0.5, 1.5]])
    original_mean = np.mean(positions[[1, 2]], axis=0)
    rotated = rotate_anchor_to_plane(positions, [1, 2], plane)  # type: ignore[arg-type]

    rotated_mean = np.mean(rotated[[1, 2]], axis=0)
    assert np.linalg.norm(rotated_mean) == pytest.approx(np.linalg.norm(original_mean), abs=1e-10)
    normal = next(i for i, axis in enumerate("xyz") if axis not in plane)
    assert rotated_mean[normal] == pytest.approx(0, abs=1e-12)
    assert rotated_mean["xyz".index(plane[0])] == pytest.approx(
        original_mean["xyz".index(plane[0])]
    )
    assert rotated_mean["xyz".index(plane[1])] >= 0


def test_rotate_anchor_to_axis_rejects_invalid_axis() -> None:
    positions = np.array([[0.0, 0.0, 0.0], [1.0, 2.0, 3.0]])
    with pytest.raises(ValueError, match="axis must be one of"):
        rotate_anchor_to_axis(positions, 1, "invalid")  # type: ignore[arg-type]


def test_rotate_anchor_to_plane_rejects_invalid_plane() -> None:
    positions = np.array([[0.0, 0.0, 0.0], [1.0, 2.0, 3.0]])
    with pytest.raises(ValueError, match="plane must be one of"):
        rotate_anchor_to_plane(positions, 1, "invalid")  # type: ignore[arg-type]


def test_standard_orient_all_conformer_raises_without_conformer() -> None:
    mol = Chem.MolFromSmiles("O")
    assert mol is not None
    assert mol.GetNumConformers() == 0

    with pytest.raises(ValueError, match="at least one conformer"):
        standard_orient_all_conformer(mol, [0])


def test_vector_and_sphere_generators_are_deterministic() -> None:
    vec1 = get_random_vector(scale=2.5, random_state=77)
    vec2 = get_random_vector(scale=2.5, random_state=77)
    assert (vec1.x, vec1.y, vec1.z) == pytest.approx((vec2.x, vec2.y, vec2.z), abs=1e-12)
    assert np.linalg.norm([vec1.x, vec1.y, vec1.z]) == pytest.approx(2.5, abs=1e-10)

    pts1 = fibonacci_sphere(samples=4, random_state=99)
    pts2 = fibonacci_sphere(samples=4, random_state=99)
    assert pts1 == pytest.approx(pts2, abs=1e-12)
    assert len(pts1) == 4
    for point in pts1:
        assert np.linalg.norm(point) == pytest.approx(1.0, abs=1e-10)


def test_molecule_translation_helpers_preserve_expected_geometry() -> None:
    mol = build_rdmol_with_conformer(
        atom_symbols=["O", "H", "H"],
        bonds=[(0, 1, 1), (0, 2, 1)],
        coordinates=[
            (0.0, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            (0.0, 1.0, 0.0),
        ],
    )
    conf = mol.GetConformer()
    before = conf.GetAtomPosition(0)

    translate_mol(mol, xyz_to_point([1.0, -2.0, 3.5]))
    moved = mol.GetConformer().GetAtomPosition(0)
    assert (moved.x - before.x, moved.y - before.y, moved.z - before.z) == pytest.approx(
        (1.0, -2.0, 3.5), abs=1e-12
    )

    sub_mol = translate_sub_mol(mol, xyz_to_point([10.0, 0.0, 0.0]), [1])
    sub_original = mol.GetConformer().GetAtomPosition(1)
    sub_shifted = sub_mol.GetConformer().GetAtomPosition(1)
    assert sub_shifted.x - sub_original.x == pytest.approx(10.0, abs=1e-12)
    atom0_original = mol.GetConformer().GetAtomPosition(0)
    atom0_shifted = sub_mol.GetConformer().GetAtomPosition(0)
    assert (atom0_shifted.x, atom0_shifted.y, atom0_shifted.z) == pytest.approx(
        (atom0_original.x, atom0_original.y, atom0_original.z),
        abs=1e-12,
    )


def test_orientation_helpers_mutate_molecule_without_embedding() -> None:
    mol = build_rdmol_with_conformer(
        atom_symbols=["C", "O", "H"],
        bonds=[(0, 1, 1), (0, 2, 1)],
        coordinates=[
            (1.0, 0.5, 0.2),
            (2.0, 1.5, 1.2),
            (0.8, 1.7, -0.1),
        ],
    )

    translate_mol_anchor(mol, 0)
    anchor_after_translate = mol.GetConformer().GetAtomPosition(0)
    assert (
        anchor_after_translate.x,
        anchor_after_translate.y,
        anchor_after_translate.z,
    ) == pytest.approx((0.0, 0.0, 0.0), abs=1e-10)

    rotate_mol_anchor_to_axis(mol, 1, axis="x")
    rotated_axis_anchor = mol.GetConformer().GetAtomPosition(1)
    assert rotated_axis_anchor.y == pytest.approx(0.0, abs=1e-8)
    assert rotated_axis_anchor.z == pytest.approx(0.0, abs=1e-8)

    rotate_mol_anchor_to_plane(mol, 2, plane="xy")
    rotated_plane_anchor = mol.GetConformer().GetAtomPosition(2)
    assert rotated_plane_anchor.z == pytest.approx(0.0, abs=1e-8)

    standard_orient(mol, [0, 1, 2])
    assert mol.GetNumAtoms() == 3


def test_standard_orient_all_conformer_and_unique_conformer() -> None:
    mol = build_rdmol_with_conformer(
        atom_symbols=["C", "O", "H"],
        bonds=[(0, 1, 1), (0, 2, 1)],
        coordinates=[
            (0.0, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            (0.0, 1.0, 0.0),
        ],
    )
    second_conf = Chem.Conformer(mol.GetConformer())
    second_conf.SetAtomPosition(0, xyz_to_point([0.2, 0.2, 0.2]))
    second_conf.SetAtomPosition(1, xyz_to_point([1.2, 0.2, 0.2]))
    second_conf.SetAtomPosition(2, xyz_to_point([0.2, 1.2, 0.2]))
    mol.AddConformer(second_conf, assignId=True)
    assert mol.GetNumConformers() == 2

    standard_orient_all_conformer(mol, [0, 1, 2])
    for conf in mol.GetConformers():
        origin = conf.GetAtomPosition(0)
        assert (origin.x, origin.y, origin.z) == pytest.approx((0.0, 0.0, 0.0), abs=1e-8)

    only_one = unique_conformer(mol, 1)
    assert only_one.GetNumConformers() == 1
    assert only_one.GetConformer(0).GetId() == 0


def test_get_geometry_info_supports_distance_angle_dihedral_and_validation() -> None:
    mol = build_rdmol_with_conformer(
        atom_symbols=["C", "H", "H", "H"],
        bonds=[(0, 1, 1), (0, 2, 1), (0, 3, 1)],
        coordinates=[
            (0.0, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            (0.0, 1.0, 0.0),
            (0.0, 0.0, 1.0),
        ],
    )

    bond_length = get_geometry_info(mol, [0, 1])
    angle = get_geometry_info(mol, [1, 0, 2])
    dihedral = get_geometry_info(mol, [1, 0, 2, 3])

    assert bond_length == pytest.approx(1.0, abs=1e-12)
    assert angle == pytest.approx(90.0, abs=1e-12)
    assert abs(dihedral) == pytest.approx(90.0, abs=1e-12)

    with pytest.raises(ValueError, match="must be 2, 3, or 4"):
        get_geometry_info(mol, [0])


def test_merge_mols_and_is_overlap_invariants_are_deterministic() -> None:
    mol1 = build_rdmol_with_conformer(
        atom_symbols=["O", "H", "H"],
        bonds=[(0, 1, 1), (0, 2, 1)],
        coordinates=[
            (0.0, 0.0, 0.0),
            (0.96, 0.0, 0.0),
            (-0.24, 0.93, 0.0),
        ],
    )
    mol2 = build_rdmol_with_conformer(
        atom_symbols=["O", "H", "H"],
        bonds=[(0, 1, 1), (0, 2, 1)],
        coordinates=[
            (0.0, 0.0, 0.0),
            (0.96, 0.0, 0.0),
            (-0.24, 0.93, 0.0),
        ],
    )

    overlapped = Chem.CombineMols(mol1, mol2)
    assert is_overlap(overlapped) is True

    merged_1 = merge_mols([mol1, mol2], scale=3.0, overlap_threshold=0.9, random_state=123)
    merged_2 = merge_mols([mol1, mol2], scale=3.0, overlap_threshold=0.9, random_state=123)

    assert merged_1.GetNumAtoms() == mol1.GetNumAtoms() + mol2.GetNumAtoms()
    assert merged_2.GetNumAtoms() == merged_1.GetNumAtoms()

    overlap_1 = is_overlap(merged_1, threshold=0.9)
    overlap_2 = is_overlap(merged_2, threshold=0.9)
    assert overlap_1 == overlap_2
    assert overlap_1 is False


@pytest.mark.parametrize("axis", ["x", "y", "z"])
@pytest.mark.parametrize("selection", [[0, 1], (1, 0), np.array([0, 1])])
def test_multi_atom_anchor_rotations_are_rigid_and_align_the_centroid(axis, selection):
    source = np.array([[1.0, 2, 3], [0, -1, -4], [5, 0, 2], [-2, 3, 8]])
    target = np.zeros(3)
    target["xyz".index(axis)] = np.linalg.norm(source[:2].mean(axis=0))
    moved = rotate_anchor_to_axis(source, selection, axis)
    np.testing.assert_allclose(moved[:2].mean(axis=0), target, atol=1e-12)
    np.testing.assert_allclose(moved @ moved.T, source @ source.T, atol=1e-12)
    centered = translate_anchor(source, selection)
    np.testing.assert_allclose(centered[:2].mean(axis=0), 0, atol=1e-12)
    np.testing.assert_allclose(centered[2] - centered[0], source[2] - source[0])


def test_empty_anchor_and_invalid_coordinate_replacement_fail_without_mutation():
    source = np.array([[1.0, 2, 3], [0, -1, -4]])
    with pytest.raises(ValueError, match="anchor"):
        translate_anchor(source, ())
    mol = Chem.MolFromSmiles("CO")
    set_conformer_position(mol, source, conformer_id=4)
    for invalid in (source[:1], np.zeros((3, 3)), source * np.nan):
        with pytest.raises(ValueError, match="xyz"):
            set_conformer_position(mol, invalid, conformer_id=4)
        np.testing.assert_equal(mol.GetConformer(4).GetPositions(), source)


def test_merging_checks_immutably_overlapping_fragments_and_supports_zero_seed():
    atom = build_rdmol_with_conformer(atom_symbols=["C"], bonds=[], coordinates=[(0, 0, 0)])
    pinned = Chem.CombineMols(atom, atom)
    with pytest.raises(ValueError, match="overlapping fragments"):
        merge_mols([pinned])
    for step in (0, -1, np.nan):
        with pytest.raises(ValueError, match="scale"):
            merge_mols([atom, atom], scale=step)
    assert not is_overlap(merge_mols([atom, atom], scale=1e-7, random_state=0))
    np.testing.assert_equal(atom.GetConformer().GetPositions(), np.zeros((1, 3)))
    assert fibonacci_sphere(0) == []


def _carbon_conformers(*positions: tuple[int, float]):
    mol = Chem.MolFromSmiles("C")
    for conf_id, x in positions:
        conf = Chem.Conformer(1)
        conf.SetId(conf_id)
        conf.SetAtomPosition(0, (x, 0, 0))
        mol.AddConformer(conf)
    return mol


def test_merging_pairs_conformers_by_id_and_checks_each_for_overlap():
    a = _carbon_conformers((3, 1.0), (7, 2.0))
    b = _carbon_conformers((7, 2.0), (3, 5.0))
    direct = merge_mols_directly([a, b])
    np.testing.assert_equal(direct.GetConformer(3).GetPositions()[:, 0], [1, 5])
    np.testing.assert_equal(direct.GetConformer(7).GetPositions()[:, 0], [2, 2])
    assert is_overlap(direct)
    with pytest.raises(ValueError, match="overlapping fragments"):
        merge_mols([direct])
    merged = merge_mols([a, b], scale=0.01)
    assert {conf.GetId() for conf in merged.GetConformers()} == {3, 7}
    for conf in merged.GetConformers():
        assert np.linalg.norm(np.diff(conf.GetPositions(), axis=0)) > 1.3


@pytest.mark.parametrize("merge", [merge_mols, merge_mols_directly])
@pytest.mark.parametrize("ids", [(), (1,), (1, 1), (1, 3)])
def test_merge_rejects_missing_or_ambiguous_conformers(merge, ids):
    left = _carbon_conformers((1, 1.0), (2, 2.0))
    right = _carbon_conformers(*[(i, 4.0 + i) for i in ids])
    with pytest.raises(ValueError, match="conformer"):
        merge([left, right])
    np.testing.assert_equal(left.GetConformer(2).GetPositions(), [[2, 0, 0]])


def test_merge_pairs_single_conformers_without_changing_the_input_ids():
    a = _carbon_conformers((3, 1.0))
    b = _carbon_conformers((7, 2.0))
    direct = merge_mols_directly([a, b])
    np.testing.assert_equal(direct.GetConformer(3).GetPositions()[:, 0], [1, 2])
    assert b.GetConformer().GetId() == 7
    with pytest.raises(ValueError, match="finite"):
        is_overlap(direct, threshold=np.nan)
    with pytest.raises(ValueError, match="conformer"):
        is_overlap(Chem.MolFromSmiles("C.C"))
    with pytest.raises(ValueError, match="finite"):
        merge_mols([_carbon_conformers((0, np.nan))])


def _duplicate_ids():
    mol = Chem.MolFromSmiles("CO")
    set_conformer_position(mol, np.array([[1, 2, 3], [1, 2, 5]]), conformer_id=7)
    second = Chem.Conformer(mol.GetConformer())
    second.SetAtomPosition(0, xyz_to_point([1, 3, 5]))
    mol.AddConformer(second, assignId=False)
    return mol


def test_orient_all_visits_each_conformer_once_even_for_repeated_ids():
    mol = _duplicate_ids()
    standard_orient_all_conformer(mol, [0, 1])
    assert [c.GetId() for c in mol.GetConformers()] == [7, 7]
    for conformer, length in zip(mol.GetConformers(), [2, 1], strict=True):
        np.testing.assert_allclose(
            conformer.GetPositions(), [[0, 0, 0], [length, 0, 0]], atol=1e-12
        )
    with pytest.raises(ValueError, match="duplicate"):
        unique_conformer(mol, 7)
    selected = unique_conformer(mol, -1)
    assert selected.GetNumConformers() == 1
    np.testing.assert_allclose(
        selected.GetConformer(0).GetPositions(), mol.GetConformer().GetPositions()
    )


def test_orient_all_does_not_modify_an_earlier_conformer_if_a_later_one_is_invalid():
    from rdkit.Geometry import Point3D

    mol = _duplicate_ids()
    final = list(mol.GetConformers())[1]
    final.SetId(8)
    final.SetAtomPosition(1, Point3D(float("inf"), 0, 0))
    before = mol.GetConformer(7).GetPositions()
    with pytest.raises(ValueError, match="finite"):
        standard_orient_all_conformer(mol, [0])
    np.testing.assert_array_equal(mol.GetConformer(7).GetPositions(), before)


@pytest.mark.parametrize(
    "fn,args",
    [
        (translate_mol, (xyz_to_point([1, 2, 3]),)),
        (translate_sub_mol, (xyz_to_point([1, 2, 3]), [0])),
        (translate_mol_anchor, (0,)),
        (rotate_mol_anchor_to_axis, (1, "x")),
        (rotate_mol_anchor_to_plane, (1, "xy")),
        (standard_orient, ([0, 1],)),
        (unique_conformer, ()),
    ],
)
def test_conformer_ids_have_consistent_integer_semantics(fn, args):
    mol = Chem.MolFromSmiles("CO")
    set_conformer_position(mol, np.array([[2, 0, 0], [1, 2, 3]]), conformer_id=1)
    before = mol.GetConformer(1).GetPositions()
    for invalid in (True, np.bool_(True), 1.0):
        with pytest.raises(TypeError, match="Conformer ID"):
            fn(mol, *args, invalid)
    with pytest.raises(ValueError, match="Conformer ID"):
        fn(mol, *args, -2)
    np.testing.assert_array_equal(mol.GetConformer(1).GetPositions(), before)
    fn(mol, *args, np.int64(1))


@pytest.mark.parametrize("bad", [np.nan, np.inf, -np.inf])
def test_nonfinite_translation_and_points_cannot_corrupt_conformers(bad):
    from rdkit.Geometry import Point3D

    mol = Chem.MolFromSmiles("CO")
    initial = np.array([[1.0, 0.0, 0.0], [2.0, 0.0, 0.0]])
    set_conformer_position(mol, initial)
    with pytest.raises(ValueError, match="finite"):
        xyz_to_point([bad, 0, 0])
    with pytest.raises(ValueError, match="finite"):
        translate_mol(mol, Point3D(bad, 0, 0))
    with pytest.raises(ValueError, match="finite"):
        translate_sub_mol(mol, Point3D(0, 0, bad), [0])
    np.testing.assert_array_equal(mol.GetConformer().GetPositions(), initial)


def test_duplicate_indices_in_a_translation_do_not_stretch_the_molecule():
    mol = Chem.MolFromSmiles("CO")
    initial = np.array([[1.0, 0.0, 0.0], [2.0, 0.0, 0.0]])
    set_conformer_position(mol, initial)
    translated = translate_sub_mol(mol, xyz_to_point([1, 0, 0]), iter([0, 1, 1]))
    np.testing.assert_array_equal(translated.GetConformer().GetPositions(), initial + [1, 0, 0])
    np.testing.assert_array_equal(mol.GetConformer().GetPositions(), initial)


@pytest.mark.parametrize(
    "bad", [1.0, [1.0], [[1.0, 2.0, 3.0]], np.array([1j, 0, 1]), np.array([True, False, True])]
)
def test_translation_does_not_broadcast_malformed_vectors(bad):
    mol = Chem.MolFromSmiles("CO")
    positions = np.array([[0, 0, 0], [1, 0, 0]])
    set_conformer_position(mol, positions)
    with pytest.raises((ValueError, TypeError), match="vector"):
        translate_mol(mol, bad)
    np.testing.assert_array_equal(mol.GetConformer().GetPositions(), positions)


def test_sphere_counts_and_small_numpy_seeds_are_lossless():
    for invalid in (True, np.bool_(True), 0.0):
        with pytest.raises(TypeError, match="samples"):
            fibonacci_sphere(invalid)
    assert fibonacci_sphere(np.int32(4)) == fibonacci_sphere(4)
    atom = Chem.MolFromSmiles("C")
    set_conformer_position(atom, np.zeros((1, 3)))
    a = merge_mols([atom, atom], random_state=100)
    b = merge_mols([atom, atom], random_state=np.int8(100))
    np.testing.assert_array_equal(a.GetConformer().GetPositions(), b.GetConformer().GetPositions())


def test_numpy_indices_and_flags_are_normalized_for_native_rmsd(shifted_graph):
    model = Molecule.from_rdmol(shifted_graph)
    value = model.compare_rmsd(
        model,
        prbId=np.uint8(8),
        refId=np.int64(8),
        maxMatches=np.int32(5),
        numThreads=np.int32(1),
        ignore_H=np.bool_(False),
        symmetrizeConjugatedTerminalGroups=np.bool_(True),
    )
    assert value == pytest.approx(0.0, abs=1e-6)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"prbId": True},
        {"refId": np.bool_(False)},
        {"refId": -2},
        {"prbId": 2**32},
        {"numThreads": True},
        {"maxMatches": False},
        {"maxMatches": -1},
        {"ignore_H": "False"},
        {"symmetrizeConjugatedTerminalGroups": 1},
        {"weights": [1.0, True, 2.0]},
        {"weights": np.array([1, 1 + 1j, 2])},
        {"weights": ["1", "2", "3"]},
    ],
)
def test_invalid_rmsd_controls_are_rejected_before_rdkit(shifted_graph, kwargs):
    model = Molecule.from_rdmol(shifted_graph)
    with pytest.raises(
        (TypeError, ValueError), match="RMSD|Conformer ID|numThreads|maxMatches|ignore_H|symmetrize"
    ):
        model.compare_rmsd(model, **kwargs)


def test_anchors_do_not_wrap_unsigned_coordinates_or_round_the_rotation():
    xyz = np.array([[90, 81, 96], [5, 1, 8]], dtype=np.uint8)
    np.testing.assert_equal(translate_anchor(xyz, 0)[1], [-85, -80, -88])
    for axis in "xyz":
        moved = rotate_anchor_to_axis(xyz, 0, axis)
        np.testing.assert_allclose(np.delete(moved[0], "xyz".index(axis)), 0, rtol=0, atol=1e-12)
    np.testing.assert_allclose(rotate_anchor_to_plane(xyz, 0, "xy")[0, 2], 0, rtol=0, atol=1e-12)
    np.testing.assert_array_equal(xyz[0], [90, 81, 96])


@pytest.mark.parametrize("bad", [np.nan, np.inf, True, np.bool_(True)])
def test_random_translations_reject_invalid_scales_and_thresholds(bad):
    atom = _carbon_conformers((0, 0.0))
    with pytest.raises(ValueError, match="scale"):
        get_random_vector(scale=bad)
    with pytest.raises(ValueError, match="scale"):
        merge_mols([atom], scale=bad)
    with pytest.raises(ValueError, match="threshold"):
        is_overlap(atom, threshold=bad)
    with pytest.raises(ValueError, match="threshold"):
        merge_mols([atom], overlap_threshold=bad)


def test_invalid_random_seeds_rejected_consistently():
    with pytest.raises(TypeError, match="random_state"):
        get_random_vector(random_state=False)
    with pytest.raises(TypeError, match="random_state"):
        fibonacci_sphere(samples=3, random_state=np.bool_(True))
