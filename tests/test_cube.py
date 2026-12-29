"""Cube data layout, geometry, provenance and writer validation."""

from pathlib import Path
from shutil import copyfile

import numpy as np
import pytest
from click.testing import CliRunner

from molop import AutoFileParser, AutoMemoryParser, AutoParser, ScalarGrid
from molop.cli.app import app
from molop.io.codec_exceptions import ParseError
from molop.unit import atom_ureg


FILES = Path(__file__).parent / "test_files"
CUBE = """MolOP
Electron density
 1 0 0 -1
 2 1 0 0
 1 0.1 2 0
 2 0 0 3
 8 6.0 1 0 0
 1.75D+00 2.0
 3.0 -4.0
"""


def test_multiwfn_grid():
    file = AutoFileParser(FILES / "add_7_density1.cub")
    grid = file[0].grid
    assert file.detected_format_id == "cube"
    assert grid.shape == (173, 105, 98)
    assert len(file[0].atoms) == 20
    assert grid.kind == "unknown" and grid.unit is None
    assert grid.n_channels == 1 and grid.channel_ids is None
    assert grid.values[0, 0, 0] == 3.63676e-17
    assert grid.values[-1, -1, -1] == 2.93837e-20
    assert grid.values.sum() == pytest.approx(15690.38476823158, rel=1e-12)


@pytest.mark.parametrize(
    ("label", "kind", "unit"),
    [
        ("Electron density", "electron_density", "bohr**-3"),
        ("Total SCF Density", "electron_density", "bohr**-3"),
        ("Spin Density", "spin_density", "bohr**-3"),
        ("Molecular Orbital", "orbital", "bohr**-1.5"),
        ("Orbital value in real space", "orbital", "bohr**-1.5"),
        ("Electrostatic potential", "electrostatic_potential", "hartree / elementary_charge"),
    ],
)
def test_cube_units_skew_axes_and_effective_charges(label, kind, unit):
    raw = CUBE.replace("Electron density", label).replace("\n", "\r\n").encode()
    file = AutoMemoryParser(raw, capture_source_evidence=True)
    frame = file[0]
    grid = frame.grid
    assert isinstance(grid, ScalarGrid) and grid.kind == kind
    assert grid.unit == atom_ureg.Unit(unit)
    assert grid.shape == grid.values.shape == (2, 1, 2)
    np.testing.assert_array_equal(grid.values.ravel(), [1.75, 2, 3, -4])
    assert grid.axes[1, 0].m_as("bohr") == 0.1
    assert grid.origin[2].m_as("bohr") == -1
    assert grid.nuclear_charges == (6.0,)
    assert frame.atoms == [8] and frame.coords[0, 0].m_as("bohr") == 1
    assert file.calculation.sources_for("grid.values")[0].kind == "cube"
    assert frame.parse_presence["grid"] == "parsed"
    assert file.artifact_size_bytes == len(raw)
    assert frame.wavefunction is None and frame.topology_reconstruction_status is None
    assert frame.check_export("cube").ok
    assert "grid" in frame.check_export("xyz").warnings[0].fields
    restored = AutoMemoryParser(file.format_transform("cube"))[0].grid
    assert restored == grid
    assert frame.topology_reconstruction_status is None


def test_strided_cube_records_restart_at_each_xy_pair_and_keep_float_precision():
    values = np.linspace(-1, 1, 2 * 2 * 517 * 3).reshape(2, 2, 517, 3)[:, :, ::-1, :]
    values[0, 0, 0] = [-0.0, 1e-300, 1e100]
    grid = ScalarGrid(origin=np.zeros(3), axes=np.eye(3), values=values)
    text = AutoMemoryParser(CUBE)[0].format_transform("cube", grid=grid)
    expected = [
        " ".join(f"{v: .16E}" for v in row[i : i + 6])
        for row in values.reshape(4, -1)
        for i in range(0, len(row), 6)
    ]
    assert text.splitlines()[7:] == expected
    np.testing.assert_array_equal(AutoMemoryParser(text)[0].grid.values, values)


def test_cube_channel_layout_and_permuted_loops():
    text = """Molecular orbital values
OUTER LOOP: Z, MIDDLE LOOP: X, INNER LOOP: Y
 -1 0 0 0 1
 2 1 0 0
 1 0 1 0
 2 0 0 1
 1 1 0 0 0
 2 12
 7
 1 -1 3 -3
 2 -2 4 -4
"""
    frame = AutoMemoryParser(text)[0]
    grid = frame.grid
    assert grid.shape == (2, 1, 2) and grid.n_channels == 2
    assert grid.channel_ids == (12, 7)
    np.testing.assert_array_equal(grid.values[:, 0, :, 0], [[1, 2], [3, 4]])
    np.testing.assert_array_equal(grid.values[..., 0], -grid.values[..., 1])
    written = frame.format_transform("cube")
    assert written.splitlines()[2].split()[0] == "-1"
    assert written.splitlines()[7].split() == ["2", "12", "7"]
    assert AutoMemoryParser(written)[0].grid == grid
    unlabelled = text.replace("-1 0 0 0 1", "1 0 0 0 2").replace(" 2 12\n 7\n", "")
    other = AutoMemoryParser(unlabelled)[0]
    assert other.grid.channel_ids is None
    np.testing.assert_array_equal(other.grid.values, grid.values)
    rendered = other.format_transform("cube")
    assert rendered.splitlines()[2].split()[::4] == ["1", "2"]
    assert AutoMemoryParser(rendered)[0].grid == other.grid


def test_negative_counts_and_structure_only():
    legacy = CUBE.replace("\n 2 ", "\n -2 ").replace("\n 1 0.1 ", "\n -1 0.1 ")
    frame = AutoMemoryParser(legacy)[0]
    np.testing.assert_allclose(
        frame.grid.axes.m_as("angstrom"), [[1, 0, 0], [0.1, 2, 0], [0, 0, 3]]
    )
    assert frame.coords[0, 0].m_as("angstrom") == 1
    result = AutoMemoryParser(frame.format_transform("cube"))[0]
    np.testing.assert_allclose(result.coords.m_as("angstrom"), [[1, 0, 0]])
    assert result.grid == frame.grid
    partial = AutoMemoryParser(legacy.split(" 1.75")[0], only_extract_structure=True)[0]
    assert partial.grid is None and partial.atoms == [8]
    assert partial.check_export("cube").missing == ("grid",)


def test_loop_order_in_first_cube_comment_is_applied_once():
    loops = "OUTER LOOP: Z, MIDDLE LOOP: X, INNER LOOP: Y"
    raw = CUBE.replace("MolOP", loops)
    frame = AutoMemoryParser(raw)[0]
    np.testing.assert_equal(frame.grid.values.ravel(), [1.75, 3.0, 2.0, -4.0])
    text = frame.format_transform("cube")
    assert "OUTER LOOP: X" in text.splitlines()[0]
    assert AutoMemoryParser(text)[0].grid == frame.grid
    with pytest.raises(ParseError, match="Conflicting"):
        AutoMemoryParser(
            raw.replace("Electron density", text.splitlines()[0]), parser_detection="cube"
        )


def test_no_atoms_and_nonstandard_order_on_a_field_label():
    text = CUBE.replace(" 1 0 0 -1", " 0 0 0 -1").replace(" 8 6.0 1 0 0\n", "")
    text = text.replace("density", "density, OUTER LOOP: Z, MIDDLE LOOP: X, INNER LOOP: Y")
    frame = AutoMemoryParser(text)[0]
    assert frame.atoms == [] and frame.coords.shape == (0, 3)
    assert frame.grid.kind == "electron_density"
    np.testing.assert_array_equal(frame.grid.values.ravel(), [1.75, 3.0, 2.0, -4.0])
    rendered = frame.format_transform("cube")
    assert "Electron density, OUTER LOOP: X" in rendered
    assert AutoMemoryParser(rendered)[0].grid == frame.grid
    with_ids = frame.grid.model_copy(update={"channel_ids": (1,)})
    assert "nonzero atom count" in frame.check_export("cube", grid=with_ids).failure.message
    derived = AutoMemoryParser(text.replace("Electron", "Laplacian of electron"))[0].grid
    assert derived.kind == "unknown" and derived.unit is None


def test_grid_converts_lengths_and_values_and_rejects_incompatible_units():
    lengths = {"origin": np.ones(3) * atom_ureg.angstrom, "axes": np.eye(3) * atom_ureg.angstrom}
    density = np.ones((1, 2, 3, 1)) * atom_ureg.angstrom**-3
    grid = ScalarGrid(**lengths, values=density, kind="electron_density")
    assert grid.values.shape == (1, 2, 3)
    np.testing.assert_allclose(grid.values, density.m_as("bohr**-3")[..., 0])
    np.testing.assert_allclose(grid.origin.m_as("angstrom"), 1)
    np.testing.assert_allclose(grid.axes.m_as("angstrom"), np.eye(3))
    with pytest.raises(ValueError, match="grid kind"):
        ScalarGrid(**lengths, values=density)
    with pytest.raises(ValueError, match="Incompatible units"):
        ScalarGrid(**lengths, values=density, kind="orbital")
    with pytest.raises(ValueError, match="length units"):
        ScalarGrid(origin=np.ones(3) * atom_ureg.eV, axes=np.eye(3), values=density.magnitude)
    with pytest.raises(ValueError, match="masked"):
        ScalarGrid(**lengths, values=np.ma.masked_all((1, 1, 1)))


def test_external_grid_does_not_invent_an_empty_atom_table(tmp_path):
    grid = ScalarGrid(origin=[0, 0, 0], axes=np.eye(3), values=np.ones((1, 1, 1)))
    log = copyfile(FILES / "xtbaux/ptb/stdout.out", tmp_path / "water.out")
    copyfile(FILES / "xtbaux/ptb/xtbout.json", tmp_path / "xtbout.json")
    partial = AutoFileParser(log, sidecars=True)
    assert not partial[0].atoms and partial[0].source_atom_count == 3
    assert partial.check_export("cube", grid=grid).missing == ("coords",)
    external = AutoMemoryParser("! HF STO-3G SP\n* xyzfile 0 1 water.xyz\n")
    assert external[0].check_export("cube", grid=grid).missing == ("coords",)
    water = AutoFileParser(FILES / "xtbout/water_raman_ptb_6_7_1.xyz")
    water.format_transform(
        "cube", grid=grid, file_path=log.with_suffix(".cube"), write_to_disk=True
    )
    restored = AutoFileParser(log, sidecars=True)
    assert restored[0].atoms == [8, 1, 1]
    assert restored[0].grid.values.item() == 1
    assert restored.check_export("cube").ok


@pytest.mark.parametrize("channels", [1, 21])
def test_dataset_identifiers_cover_one_and_multiple_lines(channels):
    values = np.arange(2 * channels).reshape(2, 1, 1, channels)
    grid = ScalarGrid(
        origin=np.zeros(3), axes=np.eye(3), values=values, channel_ids=tuple(range(1, channels + 1))
    )
    frame = AutoMemoryParser(CUBE)[0]
    raw = frame.format_transform("cube", grid=grid)
    assert raw.splitlines()[2].split()[0] == "-1"
    restored = AutoMemoryParser(raw)[0].grid
    assert restored.channel_ids == grid.channel_ids
    np.testing.assert_array_equal(restored.values, grid.values)


@pytest.mark.parametrize(
    ("old", "new"),
    [
        ("-4.0", ""),
        ("-4.0", "-4 5"),
        ("-4.0", "-4 extra"),
        ("-4.0", "NaN"),
        ("-4.0", "INF"),
        (" 1 0 0 -1", " -1 0 0 -1 2"),
        (" 1 0 0 -1", " -1 0 0 -1"),
        (" 1 0 0 -1", " 1 0 0 -1 0"),
        (" 8 6.0 1", " 0_8 6.0 1"),
        (" 2 0 0 3", " -2 0 0 3"),
        (" 2 0 0 3", " 0 0 0 3"),
        (" 1 0.1 2 0", " 1 0.1 0 0"),
        ("Electron density", "OUTER LOOP: X, MIDDLE LOOP: X, INNER LOOP: Y"),
    ],
)
def test_bad_cube_records(old, new):
    with pytest.raises(ParseError):
        AutoMemoryParser(CUBE.replace(old, new), parser_detection="cube")


@pytest.mark.parametrize("payload", ["\n", " ", " 1.0\x00junk", " -1.0x", "1e+"])
def test_missing_or_trailing_data_is_not_a_single_sample(payload):
    raw = CUBE.split(" 1.75")[0].replace("\n 2 ", "\n 1 ") + payload
    with pytest.raises(ParseError):
        AutoMemoryParser(raw, parser_detection="cube")


def test_external_grid_and_export_validation(tmp_path):
    frame = AutoMemoryParser("1\ntitle\nH 0 0 0\n")[0]
    values = np.arange(12.0).reshape(1, 2, 2, 3)
    grid = ScalarGrid(
        origin=np.zeros(3), axes=np.eye(3), values=values, channel_ids=(10, 2, 6), kind="orbital"
    )
    text = frame.format_transform("cube", grid=grid)
    result = AutoMemoryParser(text)[0]
    np.testing.assert_array_equal(result.grid.values, values)
    assert result.grid.kind == "orbital"
    assert result.grid.channel_ids == (10, 2, 6)
    assert not hasattr(frame, "grid")
    assert frame.check_export("cube", grid=grid).ok
    standard = grid.model_copy(update={"orientation": "standard"})
    assert frame.check_export("cube", grid=standard).missing == ("standard_coords",)
    assert not frame.check_export("cube", grid=grid.model_copy(update={"channel_ids": (1,)})).ok
    assert not frame.check_export("cube", grid=grid.model_copy(update={"nuclear_charges": ()})).ok
    values[0, 0, 0, 0] = np.nan
    path = tmp_path / "existing.cube"
    path.write_text("before", encoding="utf-8")
    with pytest.raises(ValueError, match="finite"):
        frame.format_transform("cube", grid=grid, file_path=path, write_to_disk=True)
    assert path.read_text(encoding="utf-8") == "before"
    for wrong in (np.zeros((2, 3)), np.zeros((0, 2, 3)), np.ones((1, 1, 1)) * 1j):
        with pytest.raises(ValueError):
            ScalarGrid(origin=np.zeros(3), axes=np.eye(3), values=wrong)


@pytest.mark.parametrize(
    "name",
    [
        "g16log/water_raman_hf_sto3g.log",
        "wavefunction/ion.out",
        "xtbaux/optimized/stdout.out",
    ],
)
def test_cube_sidecars_with_checked_coordinates(tmp_path, name):
    log = copyfile(FILES / name, tmp_path / ("job" + Path(name).suffix))
    original = AutoFileParser(log)[-1]
    orientation = "input" if name.endswith(".log") else "source"
    if getattr(original, "standard_coords", None) is not None:
        orientation = "standard"
    grid = ScalarGrid(
        origin=np.zeros(3),
        axes=np.eye(3),
        values=np.ones((1, 2, 3)),
        kind="spin_density",
        orientation=orientation,
    )
    raw = original.format_transform("cube", grid=grid)
    path = log.with_suffix(".cube")
    path.write_text(raw, encoding="utf-8")
    file = AutoFileParser(log, sidecars=True)
    assert file[-1].grid.kind == "spin_density"
    assert file[-1].grid.orientation == orientation
    assert [s.kind for s in file.calculation.sources_for("grid.values")] == ["cube"]
    assert all(f.grid is None for f in file.frames[:-1])
    assert AutoMemoryParser(file.format_transform("cube"))[0].grid.kind == "spin_density"
    protected = file.check_export("cube", file_path=path, write_to_disk=True)
    assert protected.failure.code == "output_conflict"
    second = copyfile(path, tmp_path / "different.cub")
    with pytest.raises(ParseError, match="one Cube"):
        AutoFileParser(log, sidecars=[path, second])
    lines = raw.splitlines()
    lines[6] = lines[6].rsplit(maxsplit=1)[0] + " 100"
    second.write_text("\n".join(lines), encoding="utf-8")
    with pytest.raises(ParseError, match="inconsistent coordinates"):
        AutoFileParser(log, sidecars=second)


def test_cube_batch_and_cli(tmp_path):
    source = tmp_path / "density.cub"
    source.write_text(CUBE, encoding="utf-8")
    xyz = tmp_path / "a.xyz"
    xyz.write_text("1\nHe\nHe 0 0 0\n", encoding="utf-8")
    batch = AutoParser([xyz, source], n_jobs=1)
    report = batch.check_export("cube")
    assert len(report.succeeded) == 1 and report.failures[0].missing == ("grid",)
    output = tmp_path / "out"
    cli = CliRunner().invoke(
        app,
        [
            "-q",
            "parse",
            str(source),
            "format-transform",
            "--format",
            "cube",
            "--output-dir",
            str(output),
        ],
    )
    assert cli.exit_code == 0, cli.output
    written = AutoFileParser(output / "density.cube")
    assert written[0].grid == batch[source][0].grid
    args = [
        "-q",
        "parse",
        str(xyz),
        "format-transform",
        "--format",
        "cube",
        "--output-dir",
        str(output),
        "--grid",
    ]
    grid = '{"origin":[0,0,0],"axes":[[1,0,0],[0,1,0],[0,0,1]],"values":[[[1]]]}'
    explicit = CliRunner().invoke(app, [*args, grid])
    assert explicit.exit_code == 0, explicit.output
    assert AutoFileParser(output / "a.cube")[0].grid.values.item() == 1
    invalid = CliRunner().invoke(app, [*args, "{"])
    assert invalid.exit_code != 0 and "Invalid --grid JSON" in invalid.output
