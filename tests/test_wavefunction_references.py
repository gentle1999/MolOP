"""Large writer inputs remain borrowed, including views in non-native storage order."""

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from _helpers_export import Frame

from molop import AutoFileParser, AutoMemoryParser
from molop.io.logic.wavefunction import (
    _cube_renderer,
    _molden_renderer,
    _orbitals,
    _positions,
    sampling,
)
from molop.unit import atom_ureg


WATER = Path(__file__).parent / "test_files/pyscf/water.molden"


@pytest.fixture
def finite_blocks(monkeypatch):
    """Watch the temporary masks created by validation, including NumPy calls inside models."""
    sizes = []
    isfinite = np.isfinite

    def checked(values, *args, **kwargs):
        if isinstance(values, np.ndarray):
            sizes.append(values.size)
        return isfinite(values, *args, **kwargs)

    monkeypatch.setattr(np, "isfinite", checked)
    return sizes


def _capture(monkeypatch, owner, name):
    original = getattr(owner, name)
    results = []

    def wrapped(*args, **kwargs):
        result = original(*args, **kwargs)
        results.append(result)
        return result

    monkeypatch.setattr(owner, name, wrapped)
    return results


@pytest.mark.parametrize(
    "target,options",
    [
        ("molden", {"occupied_only": True}),
        ("wfn", {"occupied_only": True}),
        ("cube", {"field": "electron_density"}),
        ("cube", {"field": "spin_density"}),
        ("cube", {"field": "orbital", "orbitals": [8, 0, 6]}),
    ],
)
def test_preflight_defers_sparse_mo_gathers(monkeypatch, finite_blocks, target, options):
    source = AutoFileParser(WATER)[0]
    wf = source.wavefunction
    count = 65538
    storage = np.ones((wf.n_functions, 2 * count), dtype=np.float32)
    coefficients = storage[:, 1::2].T[::-1, ::-1]
    occupations = np.tile([0.0, 2.0], count // 2)[::-1]
    coefficients.flags.writeable = occupations.flags.writeable = False
    frame = Frame(
        atoms=source.atoms,
        coords=source.coords,
        wavefunction=SimpleNamespace(
            basis=wf.basis,
            nuclear_charges=wf.nuclear_charges,
            coefficients=coefficients,
            occupations=occupations,
            energies=np.zeros(count) * atom_ureg.hartree,
        ),
    )
    if target == "cube":
        captured = _capture(monkeypatch, sampling, "field_input")
    else:
        captured = _capture(monkeypatch, _orbitals, "_prepare")

    check = frame.check_export(target, **options)
    assert check.ok and check.value is None
    (data,) = captured
    assert np.shares_memory(data.coefficients, coefficients)
    assert np.shares_memory(data.basis.exponents, wf.basis.exponents.m)
    assert np.shares_memory(data.basis.weights, wf.basis.contraction_coefficients)
    if options.get("field") != "orbital":
        assert np.shares_memory(data.occupations, occupations)
    if target != "cube":
        assert np.shares_memory(data.energies, frame.wavefunction.energies.m)
        assert np.shares_memory(data.charges, wf.nuclear_charges)
    assert max(finite_blocks) <= 65536
    storage[-1, -1] = np.inf
    invalid = frame.check_export(target, **options)
    assert not invalid.ok and "coefficients must be finite" in invalid.failure.message


@pytest.mark.parametrize("channels", [1, 3])
def test_grid_preflight_borrows_volume_and_checks_the_last_block(
    monkeypatch, finite_blocks, channels
):
    storage = np.ones((channels, 128, 65, 32))
    values = storage.transpose(1, 3, 2, 0)[::-1, ::2, :, ::-1]
    values.flags.writeable = False
    grid = {
        "origin": np.zeros(3),
        "axes": np.eye(3),
        "kind": "electron_density",
        "values": atom_ureg.Quantity(values, "bohr**-3"),
    }
    frame = Frame(atoms=[6], coords=[[0, 0, 0]])
    captured = _capture(monkeypatch, _cube_renderer, "_Cube")
    check = frame.check_export("cube", grid=grid)
    assert check.ok and check.value is None
    (data,) = captured
    assert np.shares_memory(data.values, values)
    assert data.values.ndim == (3 if channels == 1 else 4)
    assert max(finite_blocks) <= 65536
    storage[-1, -1, -1, -2] = np.nan
    invalid = frame.check_export("cube", grid=grid)
    assert not invalid.ok and "must be finite" in invalid.failure.message


def test_cube_strided_rows_keep_z_then_channel_order_and_refresh_after_edits():
    frame = Frame(atoms=[6], coords=[[0, 0, 0]])
    values = np.arange(72.0).reshape(3, 4, 6).transpose(1, 2, 0)[::-1, :, ::-1]
    values = values.reshape(2, 2, 6, 3)
    grid = {
        "origin": np.zeros(3),
        "axes": np.eye(3),
        "values": values,
        "kind": "orbital",
        "channel_ids": (7, 2, 8),
    }
    check = frame.check_export("cube", grid=grid)
    assert check.ok and not values.flags.c_contiguous
    text = frame.format_transform(check)
    restored = AutoMemoryParser(text)[0].grid
    np.testing.assert_array_equal(restored.values, values)
    assert restored.channel_ids == (7, 2, 8)
    assert frame.format_transform(check) == text
    values[:] = 0
    refreshed = frame.format_transform(check)
    assert refreshed != text
    assert refreshed == frame.format_transform("cube", grid=grid)


def test_modes_borrow_readonly_rows_and_check_target_unit_overflow(monkeypatch, finite_blocks):
    n = 22000
    storage = np.ones((3, n))
    values = storage.T[::-1]
    values.flags.writeable = False
    frame = Frame(
        atoms=[6] * n,
        coords=np.zeros((n, 3)),
        vibrations=SimpleNamespace(
            frequencies=np.array([220.0]) * atom_ureg.cm_1,
            vibration_modes=[atom_ureg.Quantity(values, "angstrom")],
        ),
    )
    captured = _capture(monkeypatch, _molden_renderer, "_prepare_modes")
    check = frame.check_export("molden")
    assert check.ok and check.value is None
    (data,) = captured
    assert np.shares_memory(data.displacements[0], values)
    assert max(finite_blocks) <= 65536
    storage[-1, -1] = np.finfo(float).max
    invalid = frame.check_export("molden")
    assert not invalid.ok and "finite in bohr" in invalid.failure.message


@pytest.mark.parametrize("target", ["molden", "wfn"])
def test_sparse_selection_preserves_row_metadata_and_ignores_excluded_limits(target):
    frame = AutoFileParser(WATER)[0]
    wf = frame.wavefunction
    selected = [0, 2, 5]
    wf.occupations = np.array([0.0, 1.0, 0.0, 0.0, 2.0, 0.0, 1.0])[::-1]
    wf.energies = np.array([-1.2, 1e10, -0.3, 0.1, 0.3, 0.4, 1.0]) * atom_ureg.hartree
    wf.symmetries = ["A", "[MO]", "B", "C", "D", "E", "F"]
    wf.spins = ["alpha", "beta", "alpha_beta", "alpha", "beta", "beta", "beta"]
    wf.spin_resolved = True
    assert not frame.check_export(target).ok
    check = frame.check_export(target, occupied_only=True)
    assert check.ok
    text = frame.format_transform(check)
    assert text == frame.format_transform(target, occupied_only=True)
    copy = AutoMemoryParser(text)[0].wavefunction
    if target == "wfn":
        np.testing.assert_allclose(copy.energies.m, wf.energies.m[selected])
        np.testing.assert_array_equal(copy.occupations, wf.occupations[selected])
        assert copy.spins == ["alpha", "alpha_beta", "beta"]
    else:
        # A shared spatial orbital appears once in each spin channel.
        np.testing.assert_allclose(copy.energies.m, wf.energies.m[[0, 2, 2, 5]])
        assert copy.symmetries == ["A", "B", "B", "E"]
        assert copy.spins == ["alpha", "alpha", "beta", "beta"]


@pytest.mark.parametrize(
    "target,options",
    [
        ("molden", {"structure_only": True}),
        ("molden", {}),
        ("wfn", {}),
        ("cube", {"field": "orbital", "orbitals": [3, 1], "spacing": 2}),
        (
            "cube",
            {"grid": {"origin": np.zeros(3), "axes": np.eye(3), "values": np.ones((1, 1, 1))}},
        ),
    ],
)
def test_non_angstrom_coordinates_stay_borrowed_with_float64_output_precision(
    monkeypatch, target, options
):
    source = AutoFileParser(WATER)[0]
    raw = (np.arange(9, dtype=np.float32) / np.float32(9.0)).reshape(3, 3).T[::-1]
    raw.flags.writeable = False
    coords = atom_ureg.Quantity(raw, "bohr")
    frame = Frame(atoms=source.atoms, coords=coords, wavefunction=source.wavefunction)
    reference = Frame(
        atoms=source.atoms,
        coords=coords.m_as("angstrom").astype(float),
        wavefunction=source.wavefunction,
    )
    expected = reference.format_transform(target, **options)
    if options.get("structure_only"):
        captured = _capture(monkeypatch, _molden_renderer, "_geometry")
    elif target == "cube":
        captured = _capture(monkeypatch, _cube_renderer, "_Cube")
    else:
        captured = _capture(monkeypatch, _orbitals, "_prepare")
    check = frame.check_export(target, **options)
    assert check.ok
    (data,) = captured
    if options.get("structure_only"):
        positions = data.xyz
    elif target == "cube":
        positions = data.coordinates
        assert np.shares_memory(data.charges, source.wavefunction.nuclear_charges)
    else:
        positions = data.centers.source
    assert np.shares_memory(positions.m, raw)
    assert frame.format_transform(check) == expected


def test_basis_reuses_valid_components_but_validates_edited_fields():
    source = AutoFileParser(WATER)[0]
    wf = source.wavefunction
    checked = _orbitals.validated_wavefunction(wf, mode=_molden_renderer.MOLDEN_ORBITALS)
    assert all(a is b for a, b in zip(checked.basis.functions, wf.basis.functions, strict=True))
    wf.basis.functions[-1].primitive_start = -1
    invalid = source.check_export("wfn")
    assert not invalid.ok and "primitive_start" in invalid.failure.message


def test_shell_precision_updates_sampling_bounds_but_keeps_the_original_cube_header(monkeypatch):
    wf = AutoFileParser(WATER)[0].wavefunction
    # Three shells share the first atom. The final atom has no shell and
    # sets the y minimum. Both x extrema move inward on applying the basis.
    xyz = np.array([[0, 0, 0], [1, 0, 1], [2, 0, 0], [1, -1, 0]]) * atom_ureg.angstrom
    original = xyz.m_as("bohr")
    shells = original[[0, 0, 0, 1, 2]]
    shells[:, 0] += [-1e-6, 2e-6, 3e-6, 0.0, -2e-6]
    shells.flags.writeable = False
    wf.basis.shell_coordinates = atom_ureg.Quantity(shells, "bohr")
    wf.nuclear_charges = np.array([8.0, 1.0, 1.0, 2.0])
    frame = Frame(atoms=[8, 1, 1, 2], coords=xyz, wavefunction=wf)
    # Split the repeated center across blocks as well as the fallback atom.
    monkeypatch.setattr(_positions, "_BLOCK_ROWS", 2)
    captured = _capture(monkeypatch, _cube_renderer, "_Cube")
    check = frame.check_export("cube", field="electron_density", padding=0, spacing=0.6)
    assert check.ok
    centers = captured[0].values.data.centers
    assert np.shares_memory(centers.source.m, xyz.m)
    assert np.shares_memory(centers.shells.coordinates, shells)
    expected = original.copy()
    expected[:3] = shells[[2, 3, 4]]
    np.testing.assert_array_equal(centers.bounds, [expected.min(axis=0), expected.max(axis=0)])
    np.testing.assert_array_equal(centers.coordinates(), expected)
    np.testing.assert_array_equal(centers.coordinates(original), expected)
    np.testing.assert_array_equal(original, xyz.m_as("bohr"))
    restored = AutoMemoryParser(frame.format_transform(check))[0]
    np.testing.assert_allclose(restored.grid.origin.m, expected.min(axis=0), atol=1e-15)
    np.testing.assert_allclose(restored.coords.m_as("bohr"), original, atol=1e-15)


def test_non_atomic_grid_units_are_checked_without_retaining_a_converted_volume(monkeypatch):
    values = np.arange(48, dtype=np.float32).reshape(3, 4, 4).T[::-1]
    values.flags.writeable = False
    grid = {
        "origin": np.zeros(3),
        "axes": np.eye(3),
        "kind": "electron_density",
        "values": atom_ureg.Quantity(values, "angstrom**-3"),
    }
    frame = Frame(atoms=[6], coords=[[0, 0, 0]])
    captured = _capture(monkeypatch, _cube_renderer, "_Cube")
    conversions = _capture(monkeypatch, _cube_renderer, "atomic_grid_values")
    check = frame.check_export("cube", grid=grid)
    assert check.ok and np.shares_memory(captured[0].values.m, values)
    assert [data.size for data in conversions] == [2]
    text = frame.format_transform(check)
    assert [data.size for data in conversions] == [2, values.size]
    np.testing.assert_array_equal(
        AutoMemoryParser(text)[0].grid.values, grid["values"].m_as("bohr**-3")
    )

    grid["values"] = atom_ureg.Quantity(np.ones((1, 1, 1)), "kelvin")
    assert "Incompatible units" in frame.check_export("cube", grid=grid).failure.message
    grid["values"] = atom_ureg.Quantity(np.full((1, 1, 1), np.finfo(float).max), "pm**-3")
    invalid = frame.check_export("cube", grid=grid)
    assert not invalid.ok and "finite" in invalid.failure.message
