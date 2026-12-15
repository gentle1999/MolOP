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
