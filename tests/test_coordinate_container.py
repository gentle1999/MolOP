import numpy as np
import pytest
from pydantic import ValidationError

from molop.io.base_models.DataClasses import (
    AtomInInternalCoords,
    CoordinateContainer,
    InternalCoords,
)
from molop.unit import atom_ureg


def test_coordinate_container_supports_basic_sequence_operations() -> None:
    container = CoordinateContainer(items=[1, 2])

    container.append(3)
    container.extend([4])

    assert len(container) == 4
    assert container[0] == 1
    assert container[1:3] == [2, 3]


def test_coordinate_container_uses_items_as_the_only_model_field() -> None:
    container = CoordinateContainer(items=[1, 2])

    assert container.items == [1, 2]
    assert container.atoms == [1, 2]
    assert container.model_dump() == {"items": [1, 2]}

    with pytest.raises(ValidationError):
        CoordinateContainer(atoms=[1, 2])


def test_coordinate_container_filters_real_atoms_by_convention() -> None:
    container = CoordinateContainer(
        items=[
            AtomInInternalCoords(symbol="H"),
            AtomInInternalCoords(symbol="X", is_dummy=True),
            AtomInInternalCoords(symbol="He", is_ghost=True),
        ]
    )

    assert container.get_symbols() == ["H"]
    assert [atom.symbol for atom in container.real_atoms()] == ["H"]


def test_internal_coords_still_round_trips_cartesian_coords() -> None:
    coords = np.array([[0.0, 0.0, 0.0], [0.7, 0.0, 0.0], [0.0, 1.0, 0.0]]) * atom_ureg.angstrom
    internal = InternalCoords.from_cartesian_coords(["H", "H", "O"], coords)

    assert len(internal) == 3
    assert internal.get_symbols() == ["H", "H", "O"]
    assert tuple(internal.to_cartesian_coords().shape) == (3, 3)


@pytest.mark.parametrize("height", [-1.0, 1.0])
def test_internal_coordinates_preserve_distances_and_handedness(height: float) -> None:
    xyz = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, height], [-1, 0, 2]])
    internal = InternalCoords.from_cartesian_coords(["C"] * len(xyz), xyz * atom_ureg.angstrom)
    assert internal[3].dihedral.m_as("degree") == pytest.approx(45 * height)
    restored = internal.to_cartesian_coords().m_as("angstrom")
    np.testing.assert_allclose(
        np.linalg.norm(restored[:, None] - restored, axis=2),
        np.linalg.norm(xyz[:, None] - xyz, axis=2),
        atol=1e-12,
    )
    assert np.linalg.det(restored[1:4] - restored[0]) == pytest.approx(
        np.linalg.det(xyz[1:4] - xyz[0])
    )


def test_short_internal_coordinates_filter_nonphysical_centers() -> None:
    internal = InternalCoords(items=[AtomInInternalCoords(symbol="X", is_dummy=True)])
    assert internal.to_cartesian_coords().shape == (0, 3)
    internal.append(AtomInInternalCoords(symbol="H", distance=1 * atom_ureg.angstrom))
    assert internal.get_symbols() == ["H"]
    assert internal.to_cartesian_coords().m.tolist() == [[1, 0, 0]]


@pytest.mark.parametrize("direction", [-1, 1])
def test_internal_coordinates_keep_torsion_across_a_linear_segment(direction):
    xyz = np.array(
        [[0, 0, 0], [0, 1, 0], [1, 1, 0], [2, 1, 0], [2, 1, direction], [3, 2, 1]],
        dtype=float,
    )
    # An arbitrary orientation and offset expose rounding in the linear triple.
    rotation, _ = np.linalg.qr(np.random.default_rng(51).normal(size=(3, 3)))
    xyz = xyz @ rotation + [13.8, 20.3, -5.5]
    internal = InternalCoords.from_cartesian_coords(["C"] * len(xyz), xyz * atom_ureg.angstrom)
    restored = internal.to_cartesian_coords().m_as("angstrom")
    np.testing.assert_allclose(
        np.linalg.norm(restored[:, None] - restored, axis=2),
        np.linalg.norm(xyz[:, None] - xyz, axis=2),
        atol=1e-10,
        rtol=0,
    )
    assert np.linalg.det(restored[[1, 2, 4]] - restored[0]) == pytest.approx(
        np.linalg.det(xyz[[1, 2, 4]] - xyz[0])
    )


@pytest.mark.parametrize("shape", [(3,), (3, 2), (3, 4), (3, 3, 1)])
def test_internal_coordinates_require_xyz_vectors(shape):
    with pytest.raises(ValueError, match="shape"):
        InternalCoords.from_cartesian_coords(["H"] * 3, np.ones(shape) * atom_ureg.angstrom)


@pytest.mark.parametrize("dtype", [np.int8, np.uint8, np.float32])
def test_internal_coordinates_promote_before_subtraction_and_cross_products(dtype):
    xyz = np.array([[0, 3, 62], [55, 82, 9], [0, 41, 1], [94, 2, 17], [5, 3, 42]], dtype=dtype)
    expected = xyz.astype(float)
    internal = InternalCoords.from_cartesian_coords(["C"] * len(xyz), xyz * atom_ureg.angstrom)
    restored = internal.to_cartesian_coords().m_as("angstrom")
    np.testing.assert_allclose(
        np.linalg.norm(restored[:, None] - restored, axis=2),
        np.linalg.norm(expected[:, None] - expected, axis=2),
        atol=1e-11,
        rtol=0,
    )
    assert np.linalg.det(restored[1:4] - restored[0]) == pytest.approx(
        np.linalg.det(expected[1:4] - expected[0]), rel=1e-11
    )


def test_internal_coords_keep_a_small_first_bend_and_prefer_stable_references():
    xyz = np.array([[0, 0, 0], [1, 0, 0], [2, 5e-9, 0], [3, 1, 0], [4, 2, 1e-9], [5, 3, 1]])
    internal = InternalCoords.from_cartesian_coords(["C"] * len(xyz), xyz * atom_ureg.angstrom)
    assert internal[5].dihedral_to_index < 2
    restored = internal.to_cartesian_coords().m_as("angstrom")
    np.testing.assert_allclose(
        np.linalg.norm(restored[:, None] - restored, axis=2),
        np.linalg.norm(xyz[:, None] - xyz, axis=2),
        atol=1e-12,
        rtol=0,
    )


@pytest.mark.parametrize(
    "field,value",
    [
        ("distance_to_index", True),
        ("angle_to_index", 1.0),
        ("dihedral_to_index", -1),
        ("zmat_format", 2),
        ("zmat_format", False),
    ],
)
def test_z_matrix_row_rejects_invalid_indices_and_layouts(field, value):
    with pytest.raises(ValidationError):
        AtomInInternalCoords(symbol="C", **{field: value})


@pytest.mark.parametrize(
    "field,value",
    [
        ("distance_to_index", 3),
        ("angle_to_index", 2),
        ("dihedral_to_index", 1),
        ("distance", 0 * atom_ureg.angstrom),
        ("distance", np.inf * atom_ureg.angstrom),
        ("angle", 181 * atom_ureg.degree),
        ("angle", np.nan * atom_ureg.degree),
        ("dihedral", np.inf * atom_ureg.degree),
    ],
)
def test_z_matrix_conversion_validates_edited_rows(field, value):
    xyz = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [1, 1, 1]])
    internal = InternalCoords.from_cartesian_coords(["C"] * 4, xyz * atom_ureg.angstrom)
    setattr(internal[3], field, value)
    with pytest.raises(ValueError, match="Z-matrix"):
        internal.to_cartesian_coords()
