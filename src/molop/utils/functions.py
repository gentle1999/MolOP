from math import isfinite, isqrt
from numbers import Real
from typing import Any, TypeVar

import numpy as np
from pydantic import BaseModel


def integer_index(value: object, *, message: str) -> int:
    """Accept NumPy integer indices without interpreting booleans as positions."""
    if isinstance(value, bool) or not isinstance(value, (int, np.integer)):
        raise TypeError(message)
    return int(value)


def is_metal(number: int):
    return number not in (
        1,
        2,
        5,
        6,
        7,
        8,
        9,
        10,
        14,
        15,
        16,
        17,
        18,
        33,
        34,
        35,
        36,
        52,
        53,
        54,
        85,
        86,
        118,
    )


def fill_symmetric_matrix(one_d_array: np.ndarray) -> np.ndarray:
    """Unpack a lower triangle in row order, retaining the input dtype."""
    n = (isqrt(1 + 8 * one_d_array.size) - 1) // 2
    if one_d_array.ndim != 1 or n * (n + 1) // 2 != one_d_array.size:
        raise AssertionError("Array length is not a valid triangular number")
    matrix = np.empty((n, n), dtype=one_d_array.dtype)
    # A pair of triangular index arrays can be larger than the entire Hessian.
    start = 0
    for row in range(n):
        end = start + row + 1
        matrix[row, : row + 1] = matrix[: row + 1, row] = one_d_array[start:end]
        start = end
    return matrix


def _real_coordinates(values: np.ndarray) -> np.ndarray:
    array = np.asarray(values)
    if array.shape[-1:] != (3,) or array.dtype.kind not in "iuf":
        raise ValueError("Expected real Cartesian vectors with a final dimension of 3")
    array = np.asarray(array, dtype=float)
    if not np.isfinite(array).all():
        raise ValueError("Cartesian vectors must be finite")
    return array


def _transform_matrix(matrix: np.ndarray, *, displacements: bool = False) -> np.ndarray:
    array = np.asarray(matrix)
    if array.shape not in ((3, 4), (4, 4)) and not (displacements and array.shape == (3, 3)):
        raise ValueError("Expected a Cartesian transformation matrix")
    if array.dtype.kind not in "iuf" or not np.isfinite(array).all():
        raise ValueError("Transformation matrix entries must be finite and real")
    return np.asarray(array, dtype=float)


def _valid_tolerance(value: float) -> bool:
    return (
        isinstance(value, Real) and not isinstance(value, bool) and isfinite(value) and value >= 0
    )


def find_rigid_transform(P: np.ndarray, Q: np.ndarray, tolerance: float = 1e-6) -> np.ndarray:
    """
    Using Kabsch algorithm to calculate the rigid transform matrix from point set P to Q.
    Includes robust checks for matrix orthogonality and reversibility.

    Parameters:
        P (np.ndarray): Source point set (N, 3).
        Q (np.ndarray): Target point set (N, 3).
        tolerance (float): Numerical tolerance for orthogonality checks.

    Returns:
        T (np.ndarray): A 4x4 homogeneous transformation matrix.

    Raises:
        ValueError: If inputs are invalid or resulting matrix violates rigid body assumptions.
    """
    if not _valid_tolerance(tolerance):
        raise ValueError("tolerance must be finite and non-negative")
    P = _real_coordinates(P)
    Q = _real_coordinates(Q)
    if P.shape != Q.shape:
        raise ValueError(f"Shape mismatch: P={P.shape}, Q={Q.shape}")
    if P.ndim != 2 or P.shape[1] != 3 or not len(P):
        raise ValueError("Input point sets must be non-empty Nx3 matrices")
    centroid_P = np.mean(P, axis=0)
    centroid_Q = np.mean(Q, axis=0)
    P_centered = P - centroid_P
    Q_centered = Q - centroid_Q

    with np.errstate(over="ignore", invalid="ignore"):
        H = P_centered.T @ Q_centered
    if not np.isfinite(H).all():
        raise ValueError("Point sets exceed the finite range of the covariance matrix")
    U, S, Vt = np.linalg.svd(H)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:
        Vt[2, :] *= -1
        R = Vt.T @ U.T
    det_r = np.linalg.det(R)
    if not np.isclose(det_r, 1.0, atol=tolerance, rtol=0):
        raise ValueError(f"Computed rotation matrix implies scaling/reflection. Det: {det_r}")
    ortho_check = R @ R.T
    if not np.allclose(ortho_check, np.eye(3), atol=tolerance, rtol=0):
        raise ValueError("Computed matrix is not orthogonal; inversion will fail.")
    t = centroid_Q - R @ centroid_P
    T = np.eye(4)
    T[:3, :3] = R
    T[:3, 3] = t
    return T


def verify_transform_reversibility(
    P: np.ndarray,
    Q: np.ndarray,
    tolerance: float = 1e-6,
    reconstruction_error_tolerance: float = 1e-5,
) -> bool:
    """
    Verify that the rigid transformation from P to Q can be reversed accurately.

    Parameters:
        P (np.ndarray): Source point set (N, 3).
        Q (np.ndarray): Target point set (N, 3).
        tolerance (float): Numerical tolerance for orthogonality checks.
        reconstruction_error_tolerance (float): Tolerance for reconstruction error.

    Returns:
        bool: True if the transformation is reversible within the specified tolerances, False otherwise.
    """
    if not _valid_tolerance(reconstruction_error_tolerance):
        return False
    try:
        T = find_rigid_transform(P, Q, tolerance)
    except ValueError:
        return False
    # A least-squares rotation inverts itself even when the two geometries
    # are unrelated. Test the actual target in both directions.
    forward_error = np.max(np.abs(transform_coords(P, T) - Q))
    inverse_error = np.max(np.abs(invert_transform_coords(Q, T) - P))
    return bool(max(forward_error, inverse_error) < reconstruction_error_tolerance)


def transform_coords(coords: np.ndarray, T: np.ndarray) -> np.ndarray:
    """
    transform the coordinates using the given transformation matrix.

    Parameters:
        coords (np.ndarray): the coordinates to be transformed, a numpy array with shape (N, 3).
        T (np.ndarray): the 4x4 homogeneous transformation matrix.

    Returns:
        transformed_coords (np.ndarray): the transformed coordinates, a numpy array with shape (N, 3).
    """
    T = _transform_matrix(T)
    return np.dot(_real_coordinates(coords), T[:3, :3].T) + T[:3, 3]


def invert_transform_coords(orientation_coords: np.ndarray, T: np.ndarray) -> np.ndarray:
    T = _transform_matrix(T)
    return np.dot(_real_coordinates(orientation_coords) - T[:3, 3], T[:3, :3])


def transform_displacements(displacements: np.ndarray, T: np.ndarray) -> np.ndarray:
    """Transform displacement vectors using only the rotational part of ``T``."""

    return np.dot(
        _real_coordinates(displacements), _transform_matrix(T, displacements=True)[:3, :3].T
    )


def invert_transform_displacements(displacements: np.ndarray, T: np.ndarray) -> np.ndarray:
    """Apply the inverse rotation of ``T`` to displacement vectors.

    Unlike coordinate points, displacement vectors have no origin and must not
    receive the translational component of a homogeneous rigid transform.
    """

    return np.dot(
        _real_coordinates(displacements), _transform_matrix(T, displacements=True)[:3, :3]
    )


T = TypeVar("T", bound=BaseModel)


def _dump_model_for_merge(model: BaseModel) -> dict[str, Any]:
    return model.model_dump(
        round_trip=True,
        exclude_unset=True,
        exclude_none=True,
        exclude_computed_fields=True,
    )


def merge_models(model_1: T, model_2: T, force_update: bool = False) -> T:
    if type(model_1) is not type(model_2):
        raise TypeError(f"Models must be of the same type, got {type(model_1)} and {type(model_2)}")
    field_dict = _dump_model_for_merge(model_1)
    update_dict = _dump_model_for_merge(model_2)
    if force_update:
        field_dict.update(update_dict)
    else:
        for key, value in update_dict.items():
            if key not in field_dict:
                field_dict[key] = value
    return model_1.__class__.model_validate(field_dict)
