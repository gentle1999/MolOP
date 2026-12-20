import numpy as np
import pytest
from pydantic import BaseModel

from molop.io.base_models.DataClasses import Energies
from molop.unit import atom_ureg
from molop.utils.functions import (
    fill_symmetric_matrix,
    find_rigid_transform,
    invert_transform_coords,
    invert_transform_displacements,
    is_metal,
    merge_models,
    transform_coords,
    transform_displacements,
    verify_transform_reversibility,
)


def test_is_metal():
    assert is_metal(3)  # Li is metal (atomic number 3)
    assert not is_metal(1)  # H is not metal
    assert not is_metal(6)  # C is not metal
    assert is_metal(26)  # Fe is metal


def test_fill_symmetric_matrix():
    # 1D array representing lower triangular part of 3x3 matrix
    # indices: (0,0), (1,0), (1,1), (2,0), (2,1), (2,2)
    one_d = np.array([1, 2, 3, 4, 5, 6])
    expected = np.array([[1, 2, 4], [2, 3, 5], [4, 5, 6]])
    result = fill_symmetric_matrix(one_d)
    np.testing.assert_array_equal(result, expected)

    with pytest.raises(AssertionError):
        fill_symmetric_matrix(np.array([1, 2, 3, 4]))  # Invalid length

    with pytest.raises(AssertionError):
        fill_symmetric_matrix(one_d.reshape(3, 2))
    assert fill_symmetric_matrix(np.array([])).shape == (0, 0)
    packed = np.arange(55, dtype=np.float32)[::-1]
    result = fill_symmetric_matrix(packed)
    assert result.dtype == packed.dtype
    np.testing.assert_array_equal(result.T, result)
    np.testing.assert_array_equal(result[np.tril_indices(10)], packed)


def test_rigid_transform():
    # Create a random set of points
    P = np.random.rand(10, 3)

    # Define a known rotation and translation
    theta = np.radians(30)
    c, s = np.cos(theta), np.sin(theta)
    R_true = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
    t_true = np.array([1.0, 2.0, 3.0])

    # Transform P to get Q
    Q = (R_true @ P.T).T + t_true

    # Find transform
    T_calc = find_rigid_transform(P, Q)

    # Check rotation part
    np.testing.assert_allclose(T_calc[:3, :3], R_true, atol=1e-5)
    # Check translation part
    np.testing.assert_allclose(T_calc[:3, 3], t_true, atol=1e-5)


def test_verify_transform_reversibility():
    P = np.random.rand(10, 3)
    # Trivial case: P -> P (identity transform)
    assert verify_transform_reversibility(P, P)

    # Case with shift
    Q = P + np.array([1, 0, 0])
    assert verify_transform_reversibility(P, Q)


def test_rigid_verification_checks_the_destination_geometry():
    points = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float)
    assert not verify_transform_reversibility(points, 2 * points)
    assert not verify_transform_reversibility(points, points * [-1, 1, 1])
    assert verify_transform_reversibility(points[:2], points[:2] + 1)
    assert verify_transform_reversibility(points[:1], points[:1] + 1)


@pytest.mark.parametrize("points", [np.zeros(3), np.zeros((0, 3)), np.array([[np.nan, 0, 0]])])
def test_invalid_point_sets_fail_before_rigid_fit(points):
    with pytest.raises(ValueError):
        find_rigid_transform(points, points)
    assert not verify_transform_reversibility(points, points)


def test_transform_coords():
    coords = np.array([[1.0, 0.0, 0.0]])
    T = np.eye(4)
    T[:3, 3] = np.array([1.0, 2.0, 3.0])  # Translate

    transformed = transform_coords(coords, T)
    expected = np.array([[2.0, 2.0, 3.0]])
    np.testing.assert_allclose(transformed, expected)


def test_invert_transform_coords():
    coords = np.array([[2.0, 2.0, 3.0]])
    T = np.eye(4)
    T[:3, 3] = np.array([1.0, 2.0, 3.0])

    inverted = invert_transform_coords(coords, T)
    expected = np.array([[1.0, 0.0, 0.0]])
    np.testing.assert_allclose(inverted, expected)


def test_displacement_transforms_ignore_translation():
    displacements = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    T = np.eye(4)
    T[:3, :3] = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    T[:3, 3] = np.array([10.0, 20.0, 30.0])

    transformed = transform_displacements(displacements, T)
    inverted = invert_transform_displacements(transformed, T)

    np.testing.assert_allclose(transformed, [[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]])
    np.testing.assert_allclose(inverted, displacements)


class MockModel(BaseModel):
    a: int = 1
    b: str = "test"


def test_merge_models():
    m1 = MockModel(a=1, b="original")
    m2 = MockModel(a=2, b="new")

    # Default: do not force update (m1 keeps its values if set, but here they are set)
    # Actually merge_models logic:
    # for key, value in model_2...: if key not in field_dict: field_dict[key] = value
    # field_dict comes from m1.
    # So if m1 has 'a', it keeps 'a'.

    merged = merge_models(m1, m2, force_update=False)
    assert merged.a == 1
    assert merged.b == "original"

    merged_force = merge_models(m1, m2, force_update=True)
    assert merged_force.a == 2
    assert merged_force.b == "new"


def test_merge_models_excludes_computed_fields_from_validation_payload():
    reference = Energies(reference_energy=-100.0 * atom_ureg.hartree)
    correlated = Energies(mp2_energy=-101.0 * atom_ureg.hartree)

    merged = merge_models(reference, correlated)

    assert merged.reference_energy.to("hartree").magnitude == pytest.approx(-100.0)
    assert merged.mp2_energy.to("hartree").magnitude == pytest.approx(-101.0)
    assert merged.total_energy.to("hartree").magnitude == pytest.approx(-101.0)


def test_integral_transforms_do_not_wrap_in_either_direction():
    points = np.array([[90, 81, 96], [5, 1, 8]], dtype=np.uint8)
    t = np.eye(4, dtype=np.uint8)
    t[0, -1] = 200
    np.testing.assert_array_equal(transform_coords(points, t)[:, 0], [290, 205])
    np.testing.assert_array_equal(invert_transform_coords(points, t)[:, 0], [-110, -195])
    rot = np.diag([-1, -1, 1]).astype(np.int8)
    vectors = np.array([[-128, 127, -126]], dtype=np.int8)
    for transform in (transform_displacements, invert_transform_displacements):
        np.testing.assert_array_equal(transform(vectors, rot), [[128, -127, -126]])


@pytest.mark.parametrize(
    "fn",
    [
        transform_coords,
        invert_transform_coords,
        transform_displacements,
        invert_transform_displacements,
    ],
)
def test_coordinate_transforms_reject_non_real_vectors_and_invalid_matrices(fn):
    x = np.eye(3)
    t = np.eye(4)
    for bad in (x + 0j, x > 0, x[:, :1], x + np.inf):
        with pytest.raises(ValueError):
            fn(bad, t)
    for bad in (t + 0j, t > 0, t[:2], t + np.nan):
        with pytest.raises(ValueError):
            fn(x, bad)


@pytest.mark.parametrize("invalid", [np.inf, np.nan, -1, False])
def test_rigid_fit_rejects_invalid_tolerances(invalid):
    xyz = np.eye(3)
    with pytest.raises(ValueError, match="tolerance"):
        find_rigid_transform(xyz, xyz, tolerance=invalid)
    assert not verify_transform_reversibility(xyz, 2 * xyz, reconstruction_error_tolerance=invalid)


def test_rigid_fit_uses_double_precision_for_single_precision_coordinates():
    points = np.array([[30, 60, 84], [44, 8, 33], [7, 14, 23], [1, 2, 3]], dtype=np.float32)
    rotated = points[:, [1, 2, 0]] + np.float32(123)
    matrix = find_rigid_transform(points, rotated)
    np.testing.assert_allclose(transform_coords(points, matrix), rotated, rtol=0, atol=1e-12)
    assert verify_transform_reversibility(points, rotated, reconstruction_error_tolerance=1e-12)


def test_model_merge_preserves_sparse_numeric_arrays_for_further_computation():
    from molop.io.base_models.DataClasses import NMR
    from molop.io.base_models.ParseContainers import ModelParseResult

    values = np.array([[np.nan, 2.0], [2.0, np.nan]]) * atom_ureg.Hz
    first = NMR(spin_spin_coupling_j=values)
    other = NMR(gauge="GIAO")
    merged = merge_models(first, other)
    result = ModelParseResult({"nmr": first})
    result.merge_payload_field("nmr", {"gauge": "GIAO"})
    reconstructed = NMR.model_validate(result.model_data()["nmr"])
    for obj in (merged, reconstructed):
        assert obj.gauge == "GIAO"
        assert not np.ma.isMaskedArray(obj.spin_spin_coupling_j.magnitude)
        np.testing.assert_equal(obj.spin_spin_coupling_j.magnitude, values.magnitude)
    with pytest.raises(TypeError, match="same type"):
        merge_models(first, Energies())
