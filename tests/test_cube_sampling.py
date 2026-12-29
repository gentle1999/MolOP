"""End-to-end checks of field selection, grid layout, limits and Cube round trips."""

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from click.testing import CliRunner

from molop import AutoFileParser, AutoMemoryParser, sample_wavefunction
from molop.cli.app import app
from molop.io.codec_registry import write_frame
from molop.unit import atom_ureg


DATA = Path(__file__).parent / "test_files" / "pyscf"
SKEW = {
    "origin": [0.3, 0.4, 0.7],
    "axes": [[0.2, -0.6, -0.4], [-0.5, -0.399, -0.93], [-0.44, -0.7, -0.13]],
    "shape": [2, 2, 2],
}


@pytest.fixture(scope="module")
def water():
    return AutoFileParser(DATA / "water.molden")[0]


@pytest.mark.parametrize("source", ["water.molden", "water.wfn"])
def test_cube_from_wavefunction_matches_independent_pyscf_grid(source):
    file = AutoFileParser(DATA / source)
    frame = file[0]
    assert frame.grid is None and frame.check_export("cube").missing == ("grid",)
    reference = AutoFileParser(DATA / "water_cube.cube")[0].grid
    options = {
        "field": "electron_density",
        "origin": reference.origin,
        "axes": reference.axes,
        "shape": reference.shape,
    }
    report = file.check_export("cube", **options)
    assert report.ok
    assert any(n.code == "sampled_grid" for n in report.warnings)
    outcome = frame.format_transform("cube", return_report=True, **options)
    assert outcome.warnings == report.warnings
    assert file.format_transform("cube", **options) == outcome.value
    restored = AutoMemoryParser(outcome.value)[0]
    assert restored.grid.kind == "electron_density"
    np.testing.assert_allclose(restored.grid.values, reference.values, rtol=6e-6, atol=1e-10)
    np.testing.assert_allclose(restored.coords.m_as("bohr"), frame.coords.m_as("bohr"))
    assert restored.grid.nuclear_charges == tuple(frame.wavefunction.nuclear_charges)
    assert frame.grid is None


def test_skew_grid_and_reordered_signed_channels_without_occupations(water):
    # PySCF 2.15.1 RHF/STO-3G eval_gto @ mo_coeff on the original input.
    # Rows are origin, origin+z, origin+x, origin+y. Columns are MO 6, 0, 4.
    mo = [
        [-0.140446533929038, 0.019370400421236, 0.243903347222766],
        [-0.420913499765291, 0.087191958908378, -0.289013446572204],
        [0.057015645295626, 0.121914635537821, -0.213484693084320],
        [0.120828525676921, 1.154154193340482, 0.002155891012252],
    ]
    wf = water.wavefunction
    frame = SimpleNamespace(
        atom_symbols=water.atom_symbols,
        coords=water.coords.m_as("angstrom"),
        wavefunction=SimpleNamespace(
            basis=wf.basis, coefficients=wf.coefficients, nuclear_charges=wf.nuclear_charges
        ),
    )
    options = dict(field="orbital", orbitals=[6, 0, 4], **SKEW)
    grid = sample_wavefunction(frame, **options)
    assert grid.kind == "orbital" and grid.channel_ids == (7, 1, 5)
    assert grid.values.shape == (2, 2, 2, 3)
    np.testing.assert_allclose(grid.values.reshape(-1, 3)[[0, 1, 4, 2]], mo, atol=2e-12)
    assert AutoMemoryParser(write_frame("cube", frame, **options))[0].grid == grid
    assert AutoMemoryParser(write_frame("cube", frame, grid=grid))[0].grid == grid
    with pytest.raises(ValueError, match="occupations"):
        sample_wavefunction(frame, **SKEW)


def test_spin_density_matches_independent_pyscf_uhf_grid_and_closed_shell(water):
    ion = AutoFileParser(DATA / "water_cation.molden")[0]
    parsed = AutoMemoryParser(ion.format_transform("cube", field="spin_density", **SKEW))[0]
    assert parsed.grid.kind == "spin_density"
    # PySCF UHF/STO-3G contracted with (D_alpha - D_beta).
    expected = [0.077069900442766, 0.110281669819149, 0.076653649576884, 0.008125947403901]
    np.testing.assert_allclose(parsed.grid.values.ravel()[[0, 1, 4, 2]], expected, atol=2e-12)
    np.testing.assert_array_equal(
        sample_wavefunction(water, field="spin_density", **SKEW).values, 0
    )


def test_grid_bounds_units_and_multi_block_sampling(water):
    original = sample_wavefunction(water)
    lo = water.coords.m_as("bohr").min(axis=0) - 5
    hi = water.coords.m_as("bohr").max(axis=0) + 5
    np.testing.assert_allclose(original.origin.m, lo)
    np.testing.assert_allclose(original.axes.m, np.eye(3) / 4)
    last = original.origin.m + (np.array(original.shape) - 1) @ original.axes.m
    assert np.all(last >= hi - 1e-12) and np.all(last < hi + 0.25)
    assert original.values.size > 8192
    origin = original.origin.to("angstrom")
    check = sample_wavefunction(
        water,
        origin=origin,
        axes=original.axes.to("angstrom"),
        shape=original.shape,
        max_values=None,
    )
    np.testing.assert_allclose(original.values, check.values, atol=1e-12)
    origin.m[:] = 0
    np.testing.assert_allclose(check.origin.m, lo)
    alternative = sample_wavefunction(
        water, spacing=(0.25 * atom_ureg.bohr).to("angstrom"), padding=5 * atom_ureg.bohr
    )
    np.testing.assert_allclose(alternative.values, original.values, atol=1e-12)
    no_pad = sample_wavefunction(water, spacing=1, padding=0)
    assert 1 in no_pad.shape


def test_one_mo_override_never_mutates_existing_grid_or_keeps_stale_title(water):
    frame = AutoFileParser(DATA / "water_cube.cube")[0]
    saved = frame.format_transform("cube")
    frame.wavefunction = water.wavefunction
    frame.coords = water.coords
    result = frame.format_transform(
        "cube", field="orbital", orbitals=np.int64(3), return_report=True, **SKEW
    )
    assert result.ok and result.value.startswith("Molecular orbital from MolOP")
    assert any(n.code == "information_loss" and "grid" in n.fields for n in result.warnings)
    grid = AutoMemoryParser(result.value)[0].grid
    assert grid.values.ndim == 3 and grid.channel_ids == (4,)
    assert frame.grid.kind == "electron_density"
    assert saved.splitlines()[:2] == frame.format_transform("cube").splitlines()[:2]


@pytest.mark.parametrize(
    "options,reason",
    [
        ({"spacing": 0}, "positive"),
        ({"spacing": np.nan}, "finite"),
        ({"spacing": 0.05 * atom_ureg.hartree}, "bohr"),
        ({"padding": -0.1}, "nonnegative"),
        ({"axes": np.eye(3)}, "together"),
        ({**SKEW, "padding": 0}, "combined"),
        ({**SKEW, "origin": np.ones((1, 3))}, "origin"),
        ({**SKEW, "axes": np.zeros((3, 3))}, "independent"),
        ({**SKEW, "shape": [0, 2, 1]}, "positive"),
        ({**SKEW, "shape": [True, 1, 1]}, "integers"),
        ({**SKEW, "shape": [0.1, 1, 1]}, "integers"),
        ({"field": "orbital"}, "index"),
        ({"field": "orbital", "orbitals": []}, "index"),
        ({"field": "orbital", "orbitals": -1}, "indices"),
        ({"field": "orbital", "orbitals": True}, "integers"),
        ({"field": "orbital", "orbitals": [1, 1]}, "distinct"),
        ({"field": "orbital", "orbitals": [7]}, "indices"),
        ({"field": "orbital", "orbitals": "3"}, "integers"),
        ({"field": "spin_density", "orbitals": 0}, "orbital"),
        ({"field": "electrostatic_potential"}, "Unsupported"),
        ({**SKEW, "field": "orbital", "orbitals": [0, 1], "max_values": 15}, "16 values"),
        ({"spacing": 1e-5}, "max_values"),
        ({"spacing": 1e-320}, "overflow"),
        ({"max_values": False}, "integer"),
        ({"max_values": 0}, "positive"),
        ({**SKEW, "max_values": None, "shape": [1, 1, 2**63]}, "too large"),
        ({"field": None, "padding": 0}, "Specify field"),
        ({"spcaing": 3}, "Unknown Cube"),
        ({"grid": {}}, "either"),
    ],
)
def test_invalid_sampling_options_leave_files_untouched(water, options, reason, tmp_path):
    target = tmp_path / "saved.cube"
    target.write_text("saved")
    kwargs = {"field": "electron_density", "file_path": target, "write_to_disk": True, **options}
    report = water.check_export("cube", **kwargs)
    assert not report.ok and reason in report.failure.message
    with pytest.raises((ValueError, TypeError), match=reason):
        water.format_transform("cube", **kwargs)
    assert target.read_text() == "saved"


def test_sampling_cli(tmp_path, water):
    args = [
        "-q",
        "parse",
        str(DATA / "water.molden"),
        "format-transform",
        "--format",
        "cube",
        "--output-dir",
        str(tmp_path),
        "--field",
        "orbital",
        "--orbitals",
        "[4,1]",
        "--origin",
        "[0,0,0]",
        "--axes",
        "[[1,0,0],[0,1,0],[0.1,0,1]]",
        "--shape",
        "[1,2,3]",
    ]
    result = CliRunner().invoke(app, args)
    assert result.exit_code == 0, (result.output, result.exception)
    grid = AutoFileParser(tmp_path / "water.cube")[0].grid
    expected = sample_wavefunction(
        water,
        field="orbital",
        orbitals=[4, 1],
        origin=[0, 0, 0],
        axes=[[1, 0, 0], [0, 1, 0], [0.1, 0, 1]],
        shape=[1, 2, 3],
    )
    assert grid.channel_ids == (5, 2) and grid == expected
