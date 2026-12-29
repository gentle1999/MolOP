"""VASP geometry writers preserve physical coordinates and trajectory segments."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from molop import AutoBytesParser, AutoFileParser, AutoTextParser, PeriodicCell, PeriodicStructure
from molop.io.codec_registry import (
    get_writer_option_specs,
    get_writer_output_extension,
    writer_requires_graph,
)
from molop.unit import atom_ureg


ROOT = Path(__file__).parent / "test_files" / "vasp_structure"
LATTICE = "1.0\n2 0 0\n.5 3 0\n0 -.25 4\n"
SPECIES = "C O\n1 1\n"
HEADER = "slab\n" + LATTICE + SPECIES
POSITIONS = "1.25 -0.5 .1\n0 0 1\n"
TRAJECTORY = HEADER + "Direct configuration= 0\n" + POSITIONS


def _same_geometry(frame, expected):
    assert list(frame.atoms) == list(expected.atoms)
    cell = expected.cell.vectors if isinstance(expected, PeriodicStructure) else expected.cell
    np.testing.assert_allclose(
        frame.cell.m_as("angstrom"), cell.m_as("angstrom"), rtol=1e-13, atol=1e-14
    )
    np.testing.assert_allclose(
        frame.coords.m_as("angstrom"), expected.coords.m_as("angstrom"), rtol=1e-13, atol=1e-14
    )


@pytest.mark.parametrize("target", ["poscar", "xdatcar"])
def test_vasp_writer_discovery_and_option_signatures(target):
    assert get_writer_output_extension(target) == target
    for domain in ("file", "frame"):
        assert not writer_requires_graph(target, domain=domain)
    options = {spec.name: spec for spec in get_writer_option_specs(target)}
    assert options["coordinate_mode"].value_candidates == ("direct", "cartesian")
    assert {"title", "cell"} <= options.keys()
    if target == "xdatcar":
        assert options["include_selective_dynamics"].supports_no
    else:
        assert "include_selective_dynamics" not in options


@pytest.mark.parametrize("filename", ["POSCAR", "CONTCAR"])
@pytest.mark.parametrize("mode", [None, "direct", "cartesian"])
def test_poscar_writer_preserves_cartesian_geometry_and_direct_axis_flags(filename, mode):
    source = AutoFileParser(ROOT / filename)
    frame = source[0]
    text = source.format_transform("poscar", coordinate_mode=mode)
    assert text == frame.format_transform("poscar", coordinate_mode=mode)
    assert text.splitlines()[0] == frame.comments.first_text(kind="title")
    assert float(text.splitlines()[1]) == 1.0
    assert len(text.splitlines()) == 8 + int(frame.selective_dynamics is not None) + len(
        frame.atoms
    )
    restored = AutoTextParser(text)[0]
    assert restored.coordinate_mode == (mode or frame.coordinate_mode)
    assert restored.selective_dynamics == frame.selective_dynamics
    assert frame.topology_reconstruction_status is None
    _same_geometry(restored, frame)


@pytest.mark.parametrize("target", ["poscar", "xdatcar"])
@pytest.mark.parametrize(
    "title", ["", "\ufeffcrystal", "Welcome to Q-Chem", "converged SCF energy = -74.9633190700913"]
)
def test_vasp_titles_survive_auto_detection_and_bom_handling(target, title):
    frame = AutoFileParser(ROOT / "POSCAR")[0]
    rendered = frame.format_transform(target, title=title, coordinate_mode="cartesian")
    for result in (AutoTextParser(rendered), AutoBytesParser(rendered.encode("utf-8-sig"))):
        assert result.source_format == target
        assert result[0].comments.first_text(kind="title") == title
        _same_geometry(result[0], frame)


@pytest.mark.parametrize("extent", [1e-309, 1e-110, 1e110])
def test_negative_volume_scaling_avoids_overflow_and_underflow_before_writing(extent):
    basis = np.array([[1.0, 0, 0], [0.5, 1, 0], [-0.5, 0.25, 1]])
    positions = np.array([[0.25, 1.5, -1.25], [0.5, -2.5, 0]])
    vectors = "".join(" ".join(map(str, row)) + "\n" for row in basis * extent)
    coords = "".join(" ".join(map(str, row)) + " T F T\n" for row in positions * extent)
    raw = "scaled\n-8\n" + vectors + SPECIES + "Selective dynamics\nCartesian\n" + coords
    frame = AutoTextParser(raw)[0]
    np.testing.assert_allclose(frame.cell.m, 2 * basis)
    np.testing.assert_allclose(frame.coords.m, 2 * positions)
    for mode in ("direct", "cartesian"):
        restored = AutoTextParser(frame.format_transform("poscar", coordinate_mode=mode))[0]
        _same_geometry(restored, frame)
        assert restored.selective_dynamics == [(True, False, True)] * 2


def test_xdatcar_negative_volume_factor_can_be_smaller_than_the_float_range():
    text = (
        "tiny cell\n-1e-300\n1e308 0 0\n1e308 1e308 0\n0 1e308 1e308\n"
        "Si\n1\nCartesian configuration= 4\n1e308 1e308 0\n"
    )
    frame = AutoTextParser(text)[0]
    np.testing.assert_allclose(frame.coords.m, [[1e-100, 1e-100, 0]], atol=0)
    rendered = frame.format_transform("xdatcar", coordinate_mode="direct")
    restored = AutoTextParser(rendered)[0]
    np.testing.assert_allclose(restored.coords.m, frame.coords.m, rtol=1e-14, atol=0)
    np.testing.assert_array_equal(restored.cell.m, frame.cell.m)


def test_xdatcar_anisotropic_scaling_and_mode_change_share_the_same_skew_cell():
    source = (
        "scaled\n2 3 4\n1 0 0\n.5 1 0\n0 .5 2\nH\n1\n"
        "Direct configuration= 1\n1.25 -.5 .75\nCartesian configuration= 2\n1 -.125 1.5\n"
    )
    model = AutoTextParser(source)
    for mode in ("direct", "cartesian"):
        result = AutoTextParser(
            model.format_transform("xdatcar", frame="all", coordinate_mode=mode)
        )
        assert len(result) == 2
        for frame in result:
            np.testing.assert_allclose(frame.cell.m, [[2, 0, 0], [1, 3, 0], [0, 1.5, 8]])
            np.testing.assert_allclose(frame.coords.m, [[2, -0.375, 6]])
            assert frame.coordinate_mode == mode


@pytest.mark.parametrize("target", ["poscar", "xdatcar"])
def test_vasp_structure_keeps_noncontiguous_species_units_and_unwrapped_images(target):
    structure = PeriodicStructure.from_fractional(
        atoms=["C", "O", "C", "C", "Si"],
        cell=PeriodicCell(vectors=[[3.125, 0, 0], [-1.25, 2, 0], [1e-14, 0, 2.5]]),
        fractional_coords=[[2, 0, 0], [1, -2.5, 1], [-0.1, 0, 0], [1.2, 1.2, 1.2], [0, 0, 0]],
    )
    structure.coords.ito("bohr")
    structure.cell.vectors.ito("nm")
    text = structure.format_transform(target, title="碳氧硅")
    assert text.splitlines()[0] == "碳氧硅"
    assert text.splitlines()[5:7] == ["C O C Si", "1 1 2 1"]
    assert structure.coords.units == atom_ureg.bohr
    assert structure.cell.vectors.units == atom_ureg.nm
    restored = AutoBytesParser(text.encode())[0]
    _same_geometry(restored, structure)
    assert restored.cell.m[2, 0] == pytest.approx(1e-14, abs=1e-28)
    assert restored.configuration_index == (1 if target == "xdatcar" else None)


@pytest.mark.parametrize("target", ["poscar", "xdatcar"])
@pytest.mark.parametrize("mode", ["direct", "cartesian"])
def test_vasp_cell_override_keeps_cartesian_positions_and_source_unchanged(target, mode):
    frame = AutoTextParser(TRAJECTORY)[0]
    original = frame.cell.m.copy()
    replacement = np.array([[1.2, 0, 0], [-0.1, 0.9, 0], [2.4, 0.1, 1.5]])
    for cell in (replacement, replacement * atom_ureg.angstrom, PeriodicCell(vectors=replacement)):
        text = frame.format_transform(target, cell=cell, coordinate_mode=mode)
        result = AutoTextParser(text)[0]
        np.testing.assert_array_equal(result.cell.m, replacement)
        np.testing.assert_allclose(result.coords.m, frame.coords.m, atol=1e-14)
        np.testing.assert_array_equal(frame.cell.m, original)


def test_xdatcar_retains_origin_configuration_number_under_selection_and_splitting():
    model = AutoBytesParser((ROOT / "XDATCAR").read_bytes())
    assert model.format_transform("xdatcar") == model[-1].format_transform("xdatcar")
    ids = [-1, 0, 0, 1]
    combined = model.format_transform("xdatcar", frame=ids)
    assert combined.count("Two-site trajectory") == 1
    assert combined.count("Direct configuration=") == len(ids)
    assert [step.configuration_index for step in AutoTextParser(combined)] == [9, 3, 3, 6]
    split = model.format_transform("xdatcar", frame=ids, embed_in_one_file=False)
    assert split == [model[index].format_transform("xdatcar") for index in ids]
    one = AutoFileParser(ROOT / "XDATCAR", only_last_frame=True)
    assert AutoTextParser(one.format_transform("xdatcar"))[0].configuration_index == 9


def test_xdatcar_without_configuration_numbers_uses_original_source_indices():
    source = AutoTextParser("1\nfirst\nC 0 0 0\n1\nsecond\nC 1 0 0\n1\nlast\nC 3 0 0")
    result = source.format_transform("xdatcar", frame=[2, 0], cell=np.eye(3))
    assert [step.configuration_index for step in AutoTextParser(result)] == [3, 1]
    single = source[1].format_transform("xdatcar", cell=np.eye(3))
    assert AutoTextParser(single)[0].configuration_index == 2


@pytest.mark.parametrize("index", [-1, True, 0.25])
def test_xdatcar_checks_edited_configuration_numbers_only_for_selected_frames(index):
    model = AutoBytesParser((ROOT / "XDATCAR").read_bytes())
    model[1].configuration_index = index
    check = model.check_export("xdatcar", frame="all")
    assert not check.ok and "configuration_index" in check.failure.message
    valid = model.format_transform("xdatcar", frame=[2, 0])
    assert [step.configuration_index for step in AutoTextParser(valid)] == [9, 3]


def test_xdatcar_repeats_header_only_on_cell_title_or_flag_section_change():
    changed = HEADER.replace("2 0 0", "2.0000000000000004 0 0")
    trajectory = (
        TRAJECTORY
        + "Cartesian configuration= 5\n"
        + POSITIONS
        + changed
        + "Direct configuration= 11\n"
        + POSITIONS
        + changed.replace("slab", "restart")
        + "Selective dynamics\nDirect configuration= 12\n"
        + "1.25 -0.5 .1 T F T\n0 0 1 T T T\n"
        + "Direct configuration= 13\n1.25 -0.5 .1 F F T\n0 0 1 T T F\n"
        + changed.replace("slab", "restart")
        + "Direct configuration= 14\n"
        + POSITIONS
    )
    source = AutoTextParser(trajectory)
    output = source.format_transform("xdatcar", frame="all")
    assert output.count("slab\n") == 2
    assert output.count("restart\n") == 2
    assert output.count("Selective dynamics\n") == 1
    result = AutoTextParser(output)
    assert [step.configuration_index for step in result] == [0, 5, 11, 12, 13, 14]
    assert result[0].cell.m[0, 0] != result[2].cell.m[0, 0]
    for frame, original in zip(result, source, strict=True):
        _same_geometry(frame, original)
        assert frame.coordinate_mode == original.coordinate_mode
        assert frame.comments.texts == original.comments.texts
        assert frame.selective_dynamics == original.selective_dynamics

    single_header = source.format_transform(
        "xdatcar",
        frame="all",
        title="one cell",
        cell=np.eye(3),
        coordinate_mode="direct",
        include_selective_dynamics=False,
    )
    assert single_header.count("one cell\n") == 1
    assert "Selective dynamics" not in single_header
    for frame, original in zip(AutoTextParser(single_header), source, strict=True):
        np.testing.assert_array_equal(frame.cell.m, np.eye(3))
        np.testing.assert_allclose(frame.coords.m, original.coords.m)


def test_xdatcar_empty_initial_and_repeated_titles_survive_segment_selection():
    raw = "".join(
        TRAJECTORY.replace("slab", title).replace("= 0", f"= {index}")
        for index, title in enumerate(("", "1.0", "", "restart"))
    )
    ordered = AutoTextParser(raw)
    text = ordered.format_transform("xdatcar", frame=[2, 1, 0])
    assert text.startswith("\n1.0\n")
    result = AutoBytesParser(text.encode("utf-8-sig"), capture_source_evidence=True)
    assert [step.comments.first_text(kind="title") for step in result] == ["", "1.0", ""]
    assert [step.configuration_index for step in result] == [2, 1, 0]
    last = AutoTextParser(text, only_last_frame=True)[0]
    assert last.configuration_index == 0 and not last.comments.texts
    _same_geometry(last, ordered[0])


def test_xdatcar_defaults_to_direct_and_limits_flags_to_the_optional_extension():
    restart = AutoFileParser(ROOT / "CONTCAR")
    assert "Direct configuration= 1" in restart.format_transform("xdatcar")
    source = AutoFileParser(ROOT / "POSCAR")[0]
    ordinary = source.format_transform("xdatcar")
    assert "Selective dynamics" not in ordinary
    assert all(len(row.split()) == 3 for row in ordinary.splitlines()[8:])
    extended = source.format_transform(
        "xdatcar", coordinate_mode="cartesian", include_selective_dynamics=True
    )
    assert "Selective dynamics\nCartesian configuration= 1" in extended
    frame = AutoTextParser(extended)[0]
    assert frame.selective_dynamics == source.selective_dynamics
    assert frame.format_transform("xdatcar") == extended
    assert "Selective dynamics" not in frame.format_transform(
        "xdatcar", include_selective_dynamics=False
    )
    _same_geometry(frame, source)
    for selected, include, omitted in (
        (source, None, True),
        (source, True, False),
        (frame, None, False),
        (frame, False, True),
    ):
        preview = selected.check_export("xdatcar", include_selective_dynamics=include)
        assert preview.ok
        lost = {key for item in preview.warnings for key in item.fields}
        assert ("selective_dynamics" in lost) == omitted


def test_incompatible_trajectory_can_be_split_and_check_export_does_not_write(tmp_path):
    model = AutoTextParser(TRAJECTORY + TRAJECTORY.replace("C O", "O C"))
    for target in ("poscar", "xdatcar"):
        path = tmp_path / "run"
        check = model.check_export(target, frame="all", file_path=path)
        assert not check.ok and check.failure.code == "writer_error"
        assert "embed_in_one_file=False" in check.failure.message
        assert not list(tmp_path.glob(f"*.{target}"))
        options = {"frame": [1, 0], "embed_in_one_file": False, "file_path": path}
        preview = model.check_export(target, **options)
        assert preview.ok and not list(tmp_path.glob(f"*.{target}"))
        result = model.format_transform(target, write_to_disk=True, return_report=True, **options)
        assert result.ok and result.output_paths == preview.output_paths
        for index in [1, 0]:
            restored = AutoFileParser(tmp_path / f"run{index:03d}.{target}")
            _same_geometry(restored[0], model[index])


@pytest.mark.parametrize("target", ["poscar", "xdatcar"])
def test_vasp_preflight_rejects_bad_options_and_coordinates(target):
    model = AutoTextParser(TRAJECTORY)
    assert model.check_export(target, frame=[]).missing == ("frames",)
    assert model.check_export(target, frame=1).failure.code == "invalid_frame"
    for bad in (
        {"coordinate_mode": "k"},
        {"coordinate_mode": 1},
        {"title": "inject\nDirect"},
        {"title": "line\r"},
        {"title": "split\u2028block"},
        {"title": 1},
        {"cell": np.zeros((3, 3))},
        {"unknown_option": 1},
        {"include_selective_dynamics": "false"},
    ):
        assert not model.check_export(target, **bad).ok
    assert AutoTextParser(model.format_transform(target, title=""))[0].comments.texts == []
    # A plain NumPy view can bypass the frame's checked assignment hook.
    np.asarray(model[0].coords.m)[1, 1] = np.nan
    assert not model.check_export(target).ok


@pytest.mark.parametrize("title", ["Direct configuration= 1", "cartesian CONFIGURATION= 4"])
def test_xdatcar_title_cannot_be_misread_as_a_step(title):
    frame = AutoTextParser(TRAJECTORY)[0]
    with pytest.raises(ValueError, match="title"):
        frame.format_transform("xdatcar", title=title)


@pytest.mark.parametrize(
    ("vectors", "coords"),
    [
        ([[1, 0, 0], [1, 1e-12, 0], [0, 0, 1]], [[0.1, 1.0, 0.0]]),
        (np.eye(3) * 1e100, [[1e-300, 0, 0]]),
    ],
)
def test_direct_export_reports_lost_precision_and_cartesian_remains_available(vectors, coords):
    structure = PeriodicStructure(atoms=["Si"], cell=PeriodicCell(vectors=vectors), coords=coords)
    with pytest.raises(ValueError, match="cartesian"):
        structure.format_transform("poscar", coordinate_mode="direct")
    rendered = structure.format_transform("poscar", coordinate_mode="cartesian")
    restored = AutoTextParser(rendered)[0]
    np.testing.assert_array_equal(restored.coords.m, coords)
    np.testing.assert_array_equal(restored.cell.m, vectors)
