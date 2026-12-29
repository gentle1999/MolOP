"""QM preflight borrows large numeric inputs in their native layout and units."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from _helpers_export import Frame

from molop import AutoFileParser, AutoMemoryParser
from molop.unit import atom_ureg


JOB = {"method": "HF", "basis_set": "sto-3g"}
GEOMETRIES = [
    ("gjf", JOB),
    ("orcainp", JOB),
    ("qcheminp", JOB),
    ("psi4inp", JOB),
    ("fakeg", {}),
    ("cp2kinp", {"structure_only": True}),
    ("poscar", {"coordinate_mode": "cartesian"}),
    ("xdatcar", {"coordinate_mode": "cartesian"}),
]


@pytest.mark.parametrize("target,options", GEOMETRIES)
def test_preflight_keeps_negative_strides_and_nondefault_units(target, options):
    values = np.array([[1, 2, 3], [1, 2, 5]], dtype=np.float32)[:, ::-1]
    frame = Frame(
        atoms=(1, 1),
        coords=atom_ureg.Quantity(values, "bohr"),
        charge=0,
        multiplicity=1,
        cell=10 * np.eye(3),
    )
    checked = frame.check_export(target, **options)
    assert checked.ok
    # Changing an element distinguishes a borrowed view from a converted snapshot.
    values[0, 0] = 6
    rendered = frame.format_transform(checked)
    assert "3.1750" in rendered  # 6 bohr in angstroms
    assert rendered == frame.format_transform(target, **options)


@pytest.mark.parametrize("target,options", GEOMETRIES)
def test_low_precision_lengths_use_the_same_angstrom_conversion_as_before(target, options):
    values = np.array([[1.21, 2.33, 3.97], [1.42, 3.12, 5.78]], dtype=np.float32)[:, ::-1]
    points = atom_ureg.Quantity(values, "bohr")
    common = {"atoms": [1, 1], "charge": 0, "multiplicity": 1, "cell": np.eye(3) * 10}
    frame = Frame(coords=points, **common)
    normalized = Frame(coords=np.asarray(points.m_as("angstrom"), dtype=float), **common)
    expected = normalized.format_transform(target, **options)
    assert frame.format_transform(frame.check_export(target, **options)) == expected
    assert frame.format_transform(target, **options) == expected


@pytest.mark.parametrize("target,options", [*GEOMETRIES, ("incar", {}), ("kpoints", {})])
def test_check_bounds_finite_masks_and_visits_the_last_strided_value(monkeypatch, target, options):
    count = 65_537
    values = np.ones((count, 6), dtype=np.float64)[:, ::2]
    frame = Frame(
        atoms=(2,) * count,
        coords=values,
        charge=0,
        multiplicity=1,
        cell=10 * np.eye(3),
        incar={"MAGMOM": values[:, -1]},
        kpoints={"points": values, "weights": values[:, -1]},
    )
    finite = np.isfinite
    sizes = []

    def record(array, *args, **kwargs):
        sizes.append(np.size(array))
        return finite(array, *args, **kwargs)

    monkeypatch.setattr(np, "isfinite", record)
    assert frame.check_export(target, **options).ok
    values[-1, -1] = np.inf
    rejected = frame.check_export(target, **options)
    assert rejected.failure and "finite" in rejected.failure.message.lower()
    assert max(sizes) <= 65_536


@pytest.mark.parametrize("target", ["gjf", "orcainp", "psi4inp", "qcheminp"])
def test_edited_native_geometry_borrows_coordinates_without_altering_source_records(target):
    seed = AutoMemoryParser("2\nhydrogen\nH 0 0 0\nH 0 0 0.74\n")[0]
    frame = AutoMemoryParser(seed.format_transform(target, **JOB), parser_detection=target)[0]
    native = getattr(
        frame,
        {"gjf": "molecule_specifications", "orcainp": "geometry"}.get(target, "input_geometry"),
    )
    original = native.model_dump()
    frame.coords.m[0, 0] = 0.2
    checked = frame.check_export(target)
    assert checked.ok
    frame.coords.m[0, 0] = 0.345
    rendered = frame.format_transform(checked)
    assert rendered == frame.format_transform(target)
    restored = AutoMemoryParser(rendered, parser_detection=target)[0]
    np.testing.assert_allclose(restored.coords.m, frame.coords.m)
    assert native.model_dump() == original


def test_qchem_fsm_borrows_both_endpoints():
    source = Path(__file__).parent / "test_files" / "qcheminp" / "umbrella.inp"
    frame = AutoFileParser(source)[0]
    options = {"rem": {"input_bohr": True}}
    checked = frame.check_export("qcheminp", **options)
    assert checked.ok
    frame.coords.m[0, 0] = 0.25
    frame.product_coords.m[0, 0] = 1.75
    rendered = frame.format_transform(checked)
    assert rendered == frame.format_transform("qcheminp", **options)
    restored = AutoMemoryParser(rendered)[0]
    assert restored.product_coords.m[0, 0] == pytest.approx(1.75)
    assert restored.coords.m[0, 0] == pytest.approx(0.25)
    frame.product_coords.m[-1, -1] = np.nan
    assert not frame.check_export("qcheminp", **options).ok


def test_vasp_bundle_keeps_site_flags_and_control_arrays_by_reference():
    flags = np.ones((2, 3), dtype=bool)
    moments = np.zeros(2)
    table = np.ones((2, 4))
    frame = Frame(
        atoms=[1, 1],
        coords=np.zeros((2, 3)),
        cell=10 * np.eye(3),
        selective_dynamics=flags,
        incar={"MAGMOM": moments},
        kpoints={"points": table[:, :3], "weights": table[:, 3]},
    )
    checked = frame.check_export("vaspinp")
    assert checked.ok
    flags[1, 1] = False
    moments[1] = -2.5
    table[1] = [0.5, 0, 0, 3]
    rendered = frame.format_transform(checked, return_report=True).value
    assert "T F T" in rendered["POSCAR"]
    assert "-2.5" in rendered["INCAR"]
    assert "0.5 0 0 3" in rendered["KPOINTS"]
    assert rendered == frame.format_transform("vaspinp", return_report=True).value


def test_raw_control_files_stream_rows_and_preserve_line_endings():
    class Text(str):
        def splitlines(self, *args, **kwargs):
            raise AssertionError("Raw VASP preflight must not materialize a full line table")

    text = "title\r\n4\rR\n" + "0 0 0 1 ! point\r\n" * 4
    tail = "Tetrahedra\n2 0.25\n1 1 2 3 4\n1 2 3 4 1"
    frame = Frame(
        kpoints=Text(text + tail),
        incar=Text("SYSTEM = Example\r\nMAGMOM = 1 2 3 4\r\n"),
    )
    for target in ("incar", "kpoints"):
        checked = frame.check_export(target)
        assert checked.ok
        assert frame.format_transform(checked) is getattr(frame, target)
    for count in (1, 3):
        invalid = text + tail.replace("2 0.25", f"{count} 0.25")
        assert not frame.check_export("kpoints", kpoints=invalid).ok


def test_native_gjf_connectivity_uses_isolated_inference_data():
    source = AutoMemoryParser("# HF\n\nH2\n\n0 1\nH\nH 1 0.74\n\n")[0]
    xyz = source.coords.m.copy()
    options = {"add_gjf_connectivity": True, "coords_type": "cartesian"}
    checked = source.check_export("gjf", **options)
    assert checked.ok and source.topology_reconstruction_status is None
    assert "\n1 2 1.0\n" in source.format_transform(checked)
    assert source.topology_reconstruction_status is None
    assert source.atoms == [1, 1] and not source.bonds
    np.testing.assert_array_equal(source.coords.m, xyz)


def test_fakeg_standard_only_checks_and_borrows_the_orientation():
    points = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 0.74]])
    frame = Frame(atoms=[1, 1], standard_coords=points, charge=0, multiplicity=1)
    checked = frame.check_export("fakeg")
    assert checked.ok
    points[1, 2] = 0.79
    assert "0.790000" in frame.format_transform(checked)
    points[1, 2] = np.nan
    assert not frame.check_export("fakeg").ok


@pytest.mark.parametrize("target", ["psi4inp", "qcheminp"])
def test_native_geometry_pickled_before_projection_support(target):
    seed = AutoMemoryParser("2\nhydrogen\nH 0 0 0\nH 0 0 0.74\n")[0]
    frame = AutoMemoryParser(seed.format_transform(target, **JOB), parser_detection=target)[0]
    expected = frame.format_transform(target)
    geometry = frame.input_geometry
    state = geometry.__getstate__()
    state["__pydantic_private__"] = None
    geometry.__setstate__(state)
    assert frame.format_transform(target) == expected
    frame.coords.m[1, 2] = 0.79
    assert "0.7900" in frame.format_transform(target)
