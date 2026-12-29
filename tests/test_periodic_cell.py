from __future__ import annotations

import json
import pickle
from itertools import product
from typing import Any

import numpy as np
import pytest
from pydantic import ValidationError
from pydantic_core import PydanticSerializationError

from molop.io.base_models.data_classes.periodic_cell import PeriodicCell
from molop.unit import atom_ureg


SKEW = np.array([[2.0, 0.0, 0.0], [1.0, 2.0, 0.0], [-1.0, 0.0, -3.0]])


def test_periodic_cell_metric_angles_and_reciprocal_rows():
    cell = PeriodicCell(vectors=(SKEW / 10) * atom_ureg.nanometer)
    assert cell.pbc == (True, True, True)
    np.testing.assert_allclose(cell.vectors.m_as("angstrom"), SKEW)
    np.testing.assert_allclose(cell.lengths.m_as("angstrom"), [2, np.sqrt(5), np.sqrt(10)])
    np.testing.assert_allclose(
        np.cos(cell.angles.m_as("radian")), [-1 / np.sqrt(50), -1 / np.sqrt(10), 1 / np.sqrt(5)]
    )
    assert cell.volume.m_as("angstrom**3") == pytest.approx(12)
    reciprocal = cell.reciprocal_vectors.m_as("1/angstrom")
    np.testing.assert_allclose(SKEW @ reciprocal.T, 2 * np.pi * np.eye(3), atol=1e-14)


def test_periodic_cell_owns_vectors_and_revalidates_existing_instances():
    raw = SKEW.copy()
    source = atom_ureg.Quantity(raw, "angstrom")
    cell = PeriodicCell(vectors=source)
    raw[:] = 0
    source.magnitude[:] = 0
    np.testing.assert_array_equal(cell.vectors.magnitude, SKEW)
    clone = PeriodicCell.model_validate(cell)
    assert clone is not cell and clone == cell
    clone.vectors.magnitude[0, 0] = 4
    assert clone.volume.m_as("angstrom**3") == pytest.approx(24)
    assert cell.volume.m_as("angstrom**3") == pytest.approx(12)
    clone.vectors.magnitude[1] = 0
    with pytest.raises(ValidationError, match="independent"):
        PeriodicCell.model_validate(clone)


@pytest.mark.parametrize("deep", [False, True])
def test_periodic_cell_copy_validates_updates_and_owns_storage(deep):
    cell = PeriodicCell(vectors=SKEW)
    clone = cell.model_copy(deep=deep)
    assert clone == cell and not np.shares_memory(clone.vectors.m, cell.vectors.m)
    assert set(clone.model_dump(exclude_unset=True)) == {"vectors"}
    changed = cell.model_copy(update={"pbc": [True, False, False]}, deep=deep)
    changed.vectors.m[0] *= 2
    assert changed.pbc == (True, False, False) and cell.pbc == (True, True, True)
    assert set(changed.model_dump(exclude_unset=True)) == {"vectors", "pbc"}
    np.testing.assert_array_equal(cell.vectors.m, SKEW)
    replaced = cell.model_copy(update={"vectors": np.eye(3) * atom_ureg.nm}, deep=deep)
    np.testing.assert_allclose(replaced.vectors.m_as("angstrom"), np.eye(3) * 10)
    for update in ({"pbc": (1, False, False)}, {"vectors": np.zeros((3, 3))}, {"extra": 1}):
        with pytest.raises(ValidationError):
            cell.model_copy(update=update, deep=deep)


def test_periodic_cell_revalidates_mutable_vectors_before_serializing():
    cell = PeriodicCell(vectors=SKEW)
    for mode in ("validation", "serialization"):
        schema = PeriodicCell.model_json_schema(mode=mode)
        assert set(schema["properties"]) == {"vectors", "pbc"}
        assert schema["required"] == ["vectors"]
        assert schema["properties"]["vectors"]["items"]["type"] == "array"
    clone = pickle.loads(pickle.dumps(cell))
    assert clone == cell and not np.shares_memory(clone.vectors.m, cell.vectors.m)
    cell.vectors.m[0] = 0
    for dump in (cell.model_dump, cell.model_dump_json):
        with pytest.raises(PydanticSerializationError, match="independent"):
            dump(round_trip=True)
    with pytest.raises(ValidationError, match="independent"):
        pickle.dumps(cell)
    with pytest.raises(ValidationError, match="independent"):
        cell.model_copy()


def test_periodic_cell_quantities_on_individual_rows_keep_their_units():
    rows = [SKEW[0] * atom_ureg.angstrom, SKEW[1] * atom_ureg.nm / 10, SKEW[2]]
    cell = PeriodicCell(vectors=rows)
    np.testing.assert_allclose(cell.vectors.magnitude, SKEW)
    np.testing.assert_allclose(cell.to_fractional(rows), np.eye(3), atol=1e-14)
    with pytest.raises(ValidationError, match="angstrom"):
        PeriodicCell(vectors=[*rows[:2], SKEW[2] * atom_ureg.second])


@pytest.mark.parametrize("pbc", [None, (True, False, True)])
def test_periodic_cell_python_and_json_round_trips_after_unit_change(pbc):
    cell = PeriodicCell(vectors=SKEW.tolist(), pbc=pbc)
    cell.vectors.ito("bohr")
    payload = cell.model_dump(round_trip=True)
    assert payload["vectors"].units == atom_ureg.bohr
    encoded = cell.model_dump_json(round_trip=True)
    np.testing.assert_allclose(json.loads(encoded)["vectors"], SKEW)
    np.testing.assert_allclose(cell.lengths.m_as("angstrom"), np.linalg.norm(SKEW, axis=1))
    for restored in (
        PeriodicCell.model_validate(payload),
        PeriodicCell.model_validate_json(encoded),
    ):
        assert restored.pbc == pbc
        np.testing.assert_allclose(restored.vectors.m_as("angstrom"), SKEW)
        np.testing.assert_allclose(restored.to_cartesian(np.eye(3)).m_as("angstrom"), SKEW)


@pytest.mark.parametrize(
    "invalid",
    [
        np.eye(2),
        np.ones((1, 3, 3)),
        np.ones((2, 3)),
        np.ones(3),
        np.zeros((3, 3)),
        [[1, 0, 0], [0, 1, 1], [1, 1, 1]],
        np.diag([np.nan, 1, 1]),
        np.diag([1, 1, np.inf]),
        1e120 * np.eye(3),
        1e-120 * np.eye(3),
        np.eye(3, dtype=complex),
        np.eye(3, dtype=bool),
        [[True, 0, 0], [0, 1, 0], [0, 0, 1]],
        np.ma.array(np.eye(3), mask=np.eye(3, dtype=bool)),
        np.eye(3) * atom_ureg.hartree,
    ],
)
def test_periodic_cell_rejects_invalid_vectors(invalid: Any):
    with pytest.raises(ValidationError):
        PeriodicCell(vectors=invalid)


@pytest.mark.parametrize("bad", [True, "TTF", (True, False), (1, 0, 1), [True, "false", False]])
def test_periodic_cell_requires_explicit_boolean_flags(bad: Any):
    with pytest.raises(ValidationError, match="pbc"):
        PeriodicCell(vectors=SKEW, pbc=bad)


def test_periodic_cell_unknown_periodicity_allows_only_geometry_operations():
    cell = PeriodicCell(vectors=SKEW, pbc=None)
    np.testing.assert_allclose(cell.to_fractional(SKEW), np.eye(3), atol=1e-14)
    np.testing.assert_allclose(cell.to_cartesian(np.eye(3)).magnitude, SKEW)
    for method in (
        cell.wrap,
        cell.wrap_with_shift,
        cell.minimum_image,
        cell.minimum_image_with_shift,
    ):
        with pytest.raises(ValueError, match="pbc"):
            method([0, 0, 0])


@pytest.mark.parametrize("shape", [(3,), (4, 3), (2, 3, 4, 3), (0, 3), (2, 0, 3)])
def test_periodic_cell_transforms_batch_dimensions_and_units(shape):
    cell = PeriodicCell(vectors=SKEW)
    frac = np.random.default_rng(42366).uniform(-2, 2, shape)
    coords = cell.to_cartesian(frac * atom_ureg.dimensionless)
    assert coords.shape == shape
    np.testing.assert_allclose(coords.m_as("angstrom"), frac @ SKEW)
    np.testing.assert_allclose(cell.to_fractional(coords.to("bohr")), frac, atol=1e-14)
    for method in (cell.wrap_with_shift, cell.minimum_image_with_shift):
        image, shift = method(coords.to("nanometer"))
        assert shift.shape == image.shape == shape and shift.dtype == np.int64
        np.testing.assert_allclose(
            image.m_as("angstrom"), coords.magnitude + shift @ SKEW, atol=1e-14
        )


@pytest.mark.parametrize("invalid", [[0, 1], [[0], [1], [2]], 0, [1, np.inf, 0], [0, 0, 1j]])
def test_periodic_cell_rejects_malformed_input_rows(invalid):
    cell = PeriodicCell(vectors=SKEW)
    for method in (cell.wrap, cell.to_fractional, cell.to_cartesian, cell.minimum_image):
        with pytest.raises(ValueError):
            method(invalid)


def test_periodic_cell_distinguishes_cartesian_lengths_from_fractional_values():
    cell = PeriodicCell(vectors=SKEW)
    with pytest.raises(ValueError, match="dimensionless"):
        cell.to_cartesian(np.ones(3) * atom_ureg.angstrom)
    for method in (cell.to_fractional, cell.minimum_image, cell.wrap):
        with pytest.raises(ValueError, match="angstrom"):
            method(np.ones(3) * atom_ureg.second)


def test_periodic_cell_wrap_applies_only_enabled_lattice_shifts():
    cell = PeriodicCell(vectors=SKEW, pbc=np.array([True, False, True]))
    frac = np.array([[-1.05, 2.25, 1.001], [1.0, -0.1, -2.0], [0.5, 0.1, 0.7]])
    coords = frac @ SKEW
    wrapped, shifts = cell.wrap_with_shift(coords)
    np.testing.assert_array_equal(shifts, [[2, 0, -1], [-1, 0, 2], [0, 0, 0]])
    np.testing.assert_allclose(cell.to_fractional(wrapped), frac + shifts, atol=1e-14)
    np.testing.assert_allclose(cell.wrap(wrapped).magnitude, wrapped.magnitude)
    np.testing.assert_allclose(coords, frac @ SKEW)


def test_periodic_cell_wrap_distinguishes_points_near_a_face():
    cell = PeriodicCell(vectors=np.eye(3))
    delta = np.array([-1e-13, 1 - 1e-13, 1.0])
    wrapped, shifts = cell.wrap_with_shift(delta)
    np.testing.assert_array_equal(shifts, [1, 0, -1])
    np.testing.assert_array_equal(wrapped.magnitude, [1 - 1e-13, 1 - 1e-13, 0.0])


@pytest.mark.parametrize("pbc", [(True, True, True), (False, True, True)])
def test_periodic_cell_skew_face_wrap_is_idempotent_and_preserves_nearby_points(pbc):
    vectors = np.array([[4.0, -1, -5], [2, 2, -1], [-3, -3, 1]])
    cell = PeriodicCell(vectors=vectors, pbc=pbc)
    frac = np.array([[-3, 2, 0], [-3, 2 - 1e-13, -1e-13], [0.25, 2, 0.75]])
    coords = frac @ vectors
    wrapped, shifts = cell.wrap_with_shift(coords)
    np.testing.assert_array_equal(shifts, -np.floor(frac) * np.array(pbc))
    np.testing.assert_allclose(wrapped.m, coords + shifts @ vectors, atol=1e-14)
    np.testing.assert_array_equal(cell.wrap(wrapped).m, wrapped.m)
    np.testing.assert_array_equal(cell.wrap(coords[0]).m, wrapped.m[0])


def test_periodic_cell_wrap_preserves_large_resolvable_fraction():
    cell = PeriodicCell(vectors=np.eye(3))
    wrapped, shifts = cell.wrap_with_shift([1e15 + 0.75, -1e15 - 0.25, 0.0])
    np.testing.assert_array_equal(shifts, [-(10**15), 10**15 + 1, 0])
    np.testing.assert_array_equal(wrapped.m, [0.75, 0.75, 0.0])


def test_periodic_cell_nonperiodic_operations_return_independent_arrays():
    cell = PeriodicCell(vectors=SKEW, pbc=(False, False, False))
    coords = np.array([10.0, -0.8, 4.5])
    for operation in (cell.wrap_with_shift, cell.minimum_image_with_shift):
        preserved, shifts = operation(coords)
        np.testing.assert_array_equal(preserved.magnitude, coords)
        np.testing.assert_array_equal(shifts, np.zeros(3))
        assert not np.shares_memory(preserved.magnitude, coords)


def test_periodic_cell_rejects_unrepresentable_cartesian_positions_and_image_labels():
    cell = PeriodicCell(vectors=[[1, 0, 0], [100, 0.2, 0], [0, 0, 2]])
    with pytest.raises(ValueError, match="Cartesian"):
        cell.to_cartesian([0, 1e308, 0])
    for operation in (cell.wrap, cell.minimum_image):
        # The displacement fits in the short basis but its image in the
        # original basis needs more than 2**63 copies of the first vector.
        with pytest.raises(ValueError, match="64-bit"):
            operation([0, 1e17, 0])


def test_periodic_cell_image_can_require_distant_shifts_in_a_skew_cell():
    cell = PeriodicCell(vectors=[[1, 0, 0], [1, 0.001, 0], [1, 1, 1]])
    delta = np.array([0.49, 0.28, 0.8])
    image, shift = cell.minimum_image_with_shift(delta)
    np.testing.assert_array_equal(shift, [-719, 720, -1])
    np.testing.assert_allclose(image.m_as("angstrom"), [0.49, 0, -0.2], atol=1e-14)
    np.testing.assert_allclose(cell.minimum_image(delta).magnitude, image.magnitude)


def test_periodic_cell_single_periodic_direction_uses_cartesian_projection():
    cell = PeriodicCell(vectors=SKEW, pbc=(True, False, False))
    # Only 0.4 fractional a, but the projection along a includes the b component.
    delta = np.array([0.4, 0.5, 0.0]) @ SKEW
    image, shift = cell.minimum_image_with_shift(delta)
    np.testing.assert_array_equal(shift, [-1, 0, 0])
    np.testing.assert_allclose(image.magnitude, [-0.7, 1.0, 0.0])


@pytest.mark.parametrize("pbc", list(product((False, True), repeat=3)))
def test_periodic_cell_shortest_image_matches_independent_enumeration(pbc):
    vectors = np.array([[2.3, -0.2, 0.8], [1.1, 2.0, -0.4], [0.7, 0.9, 1.8]])
    cell = PeriodicCell(vectors=vectors, pbc=pbc)
    rng = np.random.default_rng(4483)
    delta = rng.uniform(-2, 2, (24, 3))
    image, shifts = cell.minimum_image_with_shift(delta)
    np.testing.assert_array_equal(shifts[:, ~np.asarray(pbc)], 0)
    np.testing.assert_allclose(image.magnitude, delta + shifts @ vectors)
    # All candidates shorter than the unshifted point lie within this
    # radius, since ||s @ vectors|| <= 2 ||delta|| for each such shift.
    radius = int(
        np.ceil(
            2 * np.linalg.norm(delta, axis=1).max() * np.linalg.norm(np.linalg.inv(vectors), ord=2)
        )
    )
    choices = [range(-radius, radius + 1) if flag else (0,) for flag in pbc]
    translations = np.asarray(list(product(*choices))) @ vectors
    expected = np.linalg.norm(delta[:, None, :] + translations, axis=-1).min(axis=1)
    np.testing.assert_allclose(np.linalg.norm(image.magnitude, axis=1), expected, atol=1e-13)


def test_periodic_cell_from_lengths_and_angles_keeps_the_metric_and_boundary_flags():
    original = PeriodicCell(vectors=SKEW, pbc=(True, False, True))
    cell = PeriodicCell.from_parameters(
        lengths=original.lengths.to("nanometer"),
        angles=original.angles.to("radian"),
        pbc=original.pbc,
    )
    assert cell.pbc == original.pbc
    assert np.linalg.det(cell.vectors.m) > 0
    np.testing.assert_allclose(cell.vectors.m @ cell.vectors.m.T, SKEW @ SKEW.T, atol=1e-14)
    np.testing.assert_allclose(cell.angles.m, original.angles.m)
    np.testing.assert_allclose(cell.lengths.m, original.lengths.m)
    np.testing.assert_array_equal(cell.vectors.m[[0, 0, 1], [1, 2, 2]], 0.0)
    box = PeriodicCell.from_parameters(lengths=[3, 4, 5], pbc=None)
    np.testing.assert_array_equal(box.vectors.m, np.diag([3, 4, 5]))
    assert box.pbc is None


@pytest.mark.parametrize(
    "params",
    [
        {"lengths": [1, 0, 2]},
        {"lengths": [[1, 2, 3]]},
        {"lengths": [1, 2]},
        {"lengths": np.ones(3) * atom_ureg.second},
        {"angles": [30, 30, 60]},
        {"angles": [0, 90, 90]},
        {"angles": [120, 120, 120]},
        {"angles": [90, 90, 180]},
        {"angles": [[90, 90, 90]]},
        {"angles": np.ones(3) * atom_ureg.angstrom},
    ],
)
def test_periodic_cell_rejects_impossible_metric_parameters(params):
    with pytest.raises(ValueError):
        PeriodicCell.from_parameters(**{"lengths": [1, 1, 1], **params})
