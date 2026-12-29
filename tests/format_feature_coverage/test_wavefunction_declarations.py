"""Exercise each Gaussian writer with the nested attributes it actually advertises."""

from functools import cache
from types import SimpleNamespace

import numpy as np
import pytest

from molop import AutoFileParser, AutoMemoryParser
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_registry import get_writer_requirements, write, write_frame
from molop.unit import atom_ureg

from .conversion_matrix import DATA, _File, _Frame


_CASES = (
    ("molden", "geometry", {"structure_only": True}),
    ("molden", "modes", {}),
    ("molden", "orbitals", {}),
    ("wfn", "orbitals", {}),
    ("cube", "grid", {}),
    ("cube", "orbital", {"field": "orbital", "orbitals": 0, "spacing": 2, "padding": 0}),
    ("cube", "density", {"field": "electron_density", "spacing": 2, "padding": 0}),
    ("cube", "spin", {"field": "spin_density", "spacing": 2, "padding": 0}),
)
_MODES = pytest.mark.parametrize(
    "target,mode,options", _CASES, ids=[f"{fmt}-{mode}" for fmt, mode, _ in _CASES]
)


@cache
def _source(path):
    return AutoFileParser(DATA / path)[0]


def _minimal(mode, *, ion=False):
    if mode == "modes":
        native = _source("orca/H2O_hess_orca.hess")
    else:
        native = _source("wavefunction/ion.fchk" if ion else "wavefunction/water.molden")
    frame = _Frame(atom_symbols=native.atom_symbols, coords=native.coords)
    if mode == "modes":
        frame.vibrations = SimpleNamespace(
            frequencies=native.vibrations.frequencies,
            vibration_modes=native.vibrations.vibration_modes,
        )
    elif mode == "grid":
        frame.grid = SimpleNamespace(origin=[0, 0, 0], axes=np.eye(3), values=np.ones((2, 1, 1)))
    elif mode != "geometry":
        wf = native.wavefunction
        frame.wavefunction = SimpleNamespace(
            basis=wf.basis, coefficients=wf.coefficients, nuclear_charges=wf.nuclear_charges
        )
        if mode != "orbital":
            frame.wavefunction.occupations = wf.occupations
    return frame


def _attrs(frame):
    values = dict(vars(frame))
    for record in ("wavefunction", "vibrations", "energies"):
        if record in values:
            values.update({f"{record}.{k}": v for k, v in vars(values.pop(record)).items()})
    return values


def _declaration(target, mode):
    return next(m for m in get_writer_requirements(target) if m.name == mode)


def _roundtrip(target, mode, frame, **options):
    file = _File(frames=[frame])
    text = write_frame(target, frame, **options)
    assert write(target, file, **options) == text
    for source in (frame, file):
        check = source.check_export(target, **options)
        assert check.ok and check.value is None
        result = source.format_transform(target, return_report=True, **options)
        assert result.ok and result.value == text and result.warnings == check.warnings
        assert result.writer_modes == check.writer_modes == (mode,)
    parsed = AutoMemoryParser(text)
    assert parsed.source_format == target and len(parsed) == 1
    return parsed[0]


def _remove(frame, path):
    name, _, attr = path.rpartition(".")
    delattr(getattr(frame, name) if name else frame, attr)


@_MODES
def test_exact_minimum_and_each_required_path(target, mode, options):
    declaration = _declaration(target, mode)
    frame = _minimal(mode)
    data = _attrs(frame)
    assert not declaration.missing_args(options)
    assert not declaration.missing_fields(data, options)
    restored = _roundtrip(target, mode, frame, **options)
    assert restored.atom_symbols == frame.atom_symbols
    np.testing.assert_allclose(
        restored.coords.m_as("angstrom"), frame.coords.m_as("angstrom"), atol=1e-8
    )
    if mode == "geometry":
        assert restored.wavefunction is None
    elif mode == "modes":
        np.testing.assert_allclose(
            restored.vibrations.frequencies.m, frame.vibrations.frequencies.m
        )
        for actual, expected in zip(
            restored.vibrations.vibration_modes, frame.vibrations.vibration_modes, strict=True
        ):
            np.testing.assert_allclose(actual.m, expected.m)
    elif mode == "orbitals":
        assert restored.energies is None and restored.wavefunction.energies is None
        assert restored.wavefunction.spin_assignment == "unknown"
        np.testing.assert_array_equal(
            restored.wavefunction.occupations, frame.wavefunction.occupations
        )
    elif mode == "grid":
        np.testing.assert_array_equal(restored.grid.values, frame.grid.values)
    else:
        assert restored.grid.kind == options["field"]
        if mode == "orbital":
            assert restored.grid.channel_ids == (1,)
        if mode == "spin":
            assert not restored.grid.values.any()

    for path in data:
        reduced = _minimal(mode)
        _remove(reduced, path)
        missing = declaration.missing_fields(_attrs(reduced), options)
        assert missing == (("atoms" if path == "atom_symbols" else path),)
        with pytest.raises(MissingExportData) as error:
            write_frame(target, reduced, **options)
        assert reduced.check_export(target, **options).missing == error.value.fields == missing


@_MODES
def test_each_optional_field_can_be_removed_from_a_complete_record(target, mode, options):
    native = _source("wavefunction/water.molden")
    optional = {"charge": 0, "multiplicity": 1}
    if mode == "grid":
        optional.update({"comments": [], "wavefunction.nuclear_charges": native.atoms})
    elif mode == "modes":
        vib = _source("orca/H2O_hess_orca.hess").vibrations
        for name in (
            "axis_order",
            "atom_order",
            "normalization",
            "mass_weighting",
            "source_mode_indices",
        ):
            optional[f"vibrations.{name}"] = getattr(vib, name)
        optional.update(
            {
                "vibrations.orientation": "source",
                "vibrations.IR_intensities": np.ones(len(vib)) * atom_ureg.km / atom_ureg.mol,
                "vibrations.raman_activities": np.array([]) * atom_ureg.angstrom**4 / atom_ureg.amu,
            }
        )
    elif mode != "geometry":
        for name in (
            "orientation",
            "ao_center_indices",
            "spins",
            "spin_resolved",
            "energies",
            "orbital_kind",
            "symmetries",
        ):
            optional[f"wavefunction.{name}"] = getattr(native.wavefunction, name)
        optional["energies.total_energy"] = -75.0 * atom_ureg.hartree
        optional["wavefunction.virial_ratio"] = 2.0

    fields = [p for group in _declaration(target, mode).optional for p in group.attributes]
    assert fields and set(fields) <= optional.keys()
    for omitted in fields:
        frame = _minimal(mode)
        for path in fields:
            if path == omitted:
                continue
            name, _, attr = path.rpartition(".")
            if name and not hasattr(frame, name):
                setattr(frame, name, SimpleNamespace())
            setattr(getattr(frame, name) if name else frame, attr, optional[path])
        assert omitted not in _attrs(frame)
        assert frame.check_export(target, **options).ok, omitted
        assert write_frame(target, frame, **options).strip()


@pytest.mark.parametrize("target,mode,options", _CASES[1:])
def test_oriented_coordinates_only_use_the_matching_axis_system(target, mode, options):
    frame = _minimal(mode)
    record = getattr(frame, {"modes": "vibrations", "grid": "grid"}.get(mode, "wavefunction"))
    record.orientation = "standard"
    original = frame.coords
    assert frame.check_export(target, **options).missing == ("standard_coords",)
    frame.standard_coords = original
    del frame.coords
    restored = AutoMemoryParser(write_frame(target, frame, **options))[0]
    np.testing.assert_allclose(
        restored.coords.m_as("angstrom"), original.m_as("angstrom"), atol=1e-8
    )
    for orientation in ("input", "source"):
        record.orientation = orientation
        assert frame.check_export(target, **options).missing == ("coords",)
    frame.coords = original
    frame.standard_coords = original + atom_ureg.angstrom * 3
    restored = AutoMemoryParser(write_frame(target, frame, **options))[0]
    np.testing.assert_allclose(
        restored.coords.m_as("angstrom"), original.m_as("angstrom"), atol=1e-8
    )


def test_geometry_trajectory_preserves_each_known_state_field():
    charged = _minimal("geometry")
    charged.charge = -1
    radical = _minimal("geometry")
    radical.multiplicity = 2
    file = _File(frames=[charged, radical])
    text = write("molden", file, frame="all", structure_only=True)
    assert "q=-1" in text and "mult=2" in text and "charge " not in text
    first, second = AutoMemoryParser(text)
    assert (first.charge, second.multiplicity) == (-1, 2)


def test_grid_override_fills_missing_data_and_reports_replacing_existing_values():
    frame = _minimal("grid")
    grid = frame.grid
    del frame.grid
    declaration = _declaration("cube", "grid")
    assert declaration.missing_fields(_attrs(frame)) == ("grid",)
    assert declaration.missing_fields(_attrs(frame), {"grid": grid}) == ()
    restored = _roundtrip("cube", "grid", frame, grid=grid)
    np.testing.assert_array_equal(restored.grid.values, grid.values)
    frame.grid = grid
    other = SimpleNamespace(**{**vars(grid), "values": grid.values * -2})
    for supplied in (grid, other):
        result = frame.format_transform("cube", grid=supplied, return_report=True)
        assert result.ok and result.warnings == frame.check_export("cube", grid=supplied).warnings
        losses = [w.fields for w in result.warnings if w.code == "information_loss"]
        assert any("grid" in loss for loss in losses) == (supplied is other)
        restored = AutoMemoryParser(result.value)[0]
        np.testing.assert_array_equal(restored.grid.values, supplied.values)
        assert frame.grid is grid


def test_explicit_reuse_of_stored_cube_includes_original_title():
    source = _source("pyscf/water_cube.cube")
    rendered = write_frame("cube", source)
    assert "PySCF Version" in rendered
    assert write_frame("cube", source, grid=source.grid) == rendered
    assert "PySCF Version" not in write_frame("cube", source, grid=source.grid.model_copy())


def test_grid_optional_attributes_and_nonexistent_wavefunction_charges():
    frame = _minimal("grid")
    frame.grid.kind = frame.grid.orientation = None
    frame.wavefunction = SimpleNamespace(nuclear_charges=None)
    restored = _roundtrip("cube", "grid", frame)
    assert restored.grid.nuclear_charges == (8.0, 1.0, 1.0)
    frame.wavefunction.nuclear_charges = (6, 1, 1)
    restored = _roundtrip("cube", "grid", frame, grid=vars(frame.grid))
    assert restored.grid.nuclear_charges == (6.0, 1.0, 1.0)
    frame.wavefunction.nuclear_charges = (6, 1)
    with pytest.raises(ValueError, match="charges"):
        write_frame("cube", frame)


@pytest.mark.parametrize("missing", ["origin", "axes", "values"])
def test_grid_missing_component_is_reported_separately_from_invalid_samples(missing):
    frame = _minimal("grid")
    setattr(frame.grid, missing, None)
    assert frame.check_export("cube").missing == ("grid." + missing,)
    supplied = _minimal("grid").grid
    supplied.values = np.full((1, 1, 1), np.nan)
    result = frame.check_export("cube", grid=supplied)
    assert not result.ok and not result.missing and "finite" in result.failure.message


@pytest.mark.parametrize("target", ["molden", "wfn"])
def test_explicit_spin_channels_need_no_separate_flag(target):
    source = _source("wavefunction/ion.fchk")
    frame = _minimal("orbitals", ion=True)
    frame.wavefunction.spins = source.wavefunction.spins
    restored = _roundtrip(target, "orbitals", frame)
    assert restored.wavefunction.spin_resolved
    assert restored.wavefunction.spins == source.wavefunction.spins
    np.testing.assert_array_equal(restored.wavefunction.occupations, frame.wavefunction.occupations)
    frame.wavefunction.spin_resolved = False
    assert (
        AutoMemoryParser(write_frame(target, frame))[0].wavefunction.spins
        == source.wavefunction.spins
    )


@pytest.mark.parametrize("target", ["molden", "wfn", "cube"])
def test_unknown_orbital_orientation_does_not_guess_between_two_geometries(target):
    frame = _minimal("orbitals")
    frame.wavefunction.orientation = "unknown"
    frame.standard_coords = frame.coords + 1 * atom_ureg.angstrom
    options = {"field": "electron_density"} if target == "cube" else {}
    assert frame.check_export(target, **options).missing == ("wavefunction.orientation",)


@pytest.mark.parametrize("target", ["molden", "wfn"])
def test_unassigned_spin_rows_never_become_shared_or_labeled_levels(target):
    source = _source("wavefunction/ion.fchk")
    frame = _minimal("orbitals", ion=True)
    frame.charge, frame.multiplicity = 1, 2
    frame.wavefunction.energies = source.wavefunction.energies
    frame.wavefunction.spin_resolved = True
    text = write_frame(target, frame)
    assert "no-spin" in text and "$MOSPIN" not in text
    assert any(
        warning.code == "information_loss" and "wavefunction.spin_resolved" in warning.fields
        for warning in frame.check_export(target).warnings
    )
    restored = _roundtrip(target, "orbitals", frame)
    wf = restored.wavefunction
    assert (restored.charge, restored.multiplicity) == (1, 2)
    assert not wf.spin_resolved and wf.spin_assignment == "unknown"
    assert wf.spins == ["unknown"] * wf.n_orbitals
    assert restored.molecular_orbitals is None
    np.testing.assert_allclose(wf.energies.m, frame.wavefunction.energies.m, atol=5.1e-7)
    np.testing.assert_array_equal(wf.occupations, frame.wavefunction.occupations)
    if target == "wfn":
        del frame.wavefunction.energies
        assert len(write_frame(target, frame).splitlines()[0]) <= 80
    frame.wavefunction.occupations = np.full(wf.n_orbitals, 2.0)
    with pytest.raises(ValueError, match="above one"):
        write_frame(target, frame)


def test_open_shell_density_uses_labels_only_when_needed():
    source = _source("wavefunction/ion.fchk")
    frame = _minimal("density", ion=True)
    frame.wavefunction.spin_resolved = True
    opts = {"spacing": 2, "padding": 0}
    sampled = _roundtrip("cube", "density", frame, field="electron_density", **opts)
    assert frame.check_export("cube", field="spin_density", **opts).missing == (
        "wavefunction.spins",
    )
    del frame.wavefunction.spin_resolved
    frame.wavefunction.spins = source.wavefunction.spins
    spin = _roundtrip("cube", "spin", frame, field="spin_density", **opts)
    assert np.any(spin.grid.values)
    total = _roundtrip("cube", "density", frame, field="electron_density", **opts)
    np.testing.assert_array_equal(total.grid.values, sampled.grid.values)


@pytest.mark.parametrize("target", ["molden", "wfn"])
def test_nonexported_matrices_are_not_needed_to_validate_an_expansion(target):
    class Expansion(SimpleNamespace):
        @property
        def density_matrices(self):
            raise AssertionError("This writer should not read density matrices")

    frame = _minimal("orbitals")
    frame.wavefunction = Expansion(**vars(frame.wavefunction))
    assert write_frame(target, frame)
    assert frame.check_export(target).ok
    frame.wavefunction.energies = np.empty(0) * atom_ureg.hartree
    with pytest.raises(ValueError, match="Orbital energies"):
        write_frame(target, frame)
