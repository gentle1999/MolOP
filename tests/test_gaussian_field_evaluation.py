"""Independent checks of molecular Gaussian fields in atomic units."""

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from molop import AutoFileParser, AutoMemoryParser
from molop.io.codec_exceptions import MissingExportData
from molop.io.logic.wavefunction import _evaluate
from molop.io.logic.wavefunction._evaluate import prepare_field
from molop.unit import atom_ureg


DATA = Path(__file__).parent / "test_files"
POINTS = np.array([[0, 0, 0], [1, 2, -1], [-0.5, 0, 1], [0, 0.5, 0]], dtype=float)


def _hydrogen():
    """One s and three p functions, without a calculation model or orbital energies."""
    functions = [
        SimpleNamespace(
            center_index=0,
            shell_index=sum(xyz),
            primitive_start=sum(xyz),
            primitive_count=1,
            angular_momentum=sum(xyz),
            cartesian_powers=xyz,
        )
        for xyz in [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    ]
    basis = SimpleNamespace(
        exponents=np.array([0.5, 0.25]) * atom_ureg.bohr**-2,
        contraction_coefficients=np.ones(2),
        functions=functions,
        normalization="normalized_primitives",
    )
    wf = SimpleNamespace(basis=basis, coefficients=np.eye(4), nuclear_charges=np.ones(1))
    return SimpleNamespace(atom_symbols=["H"], coords=[[0, 0, 0]], wavefunction=wf)


def _analytic_sp():
    r2 = np.sum(POINTS**2, axis=1)
    s = np.pi**-0.75 * np.exp(-r2 / 2)
    p = (2 * np.pi) ** -0.75 * np.exp(-r2 / 4)
    return np.column_stack((s, p[:, None] * POINTS))


def test_orbitals_keep_order_axes_and_sign_without_occupations_or_wfn_width_limits():
    frame = _hydrogen()
    # A center too large for WFN's F12.8 columns is valid for point evaluation.
    center = np.array([[10000.0, -1.5, 3.0]])
    frame.standard_coords = center * atom_ureg.bohr
    frame.wavefunction.orientation = "standard"
    field = prepare_field(frame, field="orbital", orbitals=(3, np.int64(1), 2, 0))
    assert field.orientation == "standard" and field.nuclear_charges == (1.0,)
    np.testing.assert_allclose(field.centers, center)
    np.testing.assert_allclose(
        field.evaluate(POINTS + field.centers), _analytic_sp()[:, [3, 1, 2, 0]], atol=1e-15
    )
    assert field.evaluate(np.empty((0, 3))).shape == (0, 4)
    with pytest.raises(MissingExportData, match="occupations"):
        prepare_field(frame, field="electron_density")


def test_fractional_occupations_weight_squared_mos_and_spin_uses_signed_channels(monkeypatch):
    frame = _hydrogen()
    wf = frame.wavefunction
    wf.coefficients[0, :2] = 1 / np.sqrt(2)
    wf.occupations = np.array([0.75, 0.25, 0, 0])
    wf.spins = ["alpha", "beta", "alpha", "beta"]
    wf.spin_resolved = True
    s, x = _analytic_sp()[:, :2].T
    alpha = 0.75 * (s + x) ** 2 / 2
    beta = 0.25 * x**2
    density = prepare_field(frame, field="electron_density")
    spin = prepare_field(frame, field="spin_density")
    np.testing.assert_allclose(density.evaluate(POINTS), alpha + beta)
    np.testing.assert_allclose(spin.evaluate(POINTS), alpha - beta)
    # Force several independent point batches, including the last partial one.
    monkeypatch.setattr(_evaluate, "_WORK_BYTES", 512)
    np.testing.assert_allclose(density.evaluate(POINTS), alpha + beta)
    np.testing.assert_allclose(spin.evaluate(POINTS), alpha - beta)


def test_single_spin_channel_requires_explicit_assignment_and_rejects_mixed_labels():
    frame = _hydrogen()
    frame.multiplicity = 2
    wf = frame.wavefunction
    wf.occupations = np.array([1, 0, 0, 0])
    wf.spins = ["alpha"] * 4
    with pytest.raises(MissingExportData, match="Spin density"):
        prepare_field(frame, field="spin_density")
    wf.spin_resolved = True
    density = _analytic_sp()[:, 0] ** 2
    np.testing.assert_allclose(prepare_field(frame, field="spin_density").evaluate(POINTS), density)
    wf.spins = ["beta"] * 4
    np.testing.assert_allclose(
        prepare_field(frame, field="spin_density").evaluate(POINTS), -density
    )
    wf.spins[0] = "alpha_beta"
    with pytest.raises(MissingExportData, match="Spin density"):
        prepare_field(frame, field="spin_density")


@pytest.mark.parametrize("name", ["water.molden", "water.wfn"])
def test_water_grid_reproduces_independent_pyscf_cubegen_density(name):
    grid = AutoFileParser(DATA / "pyscf/water_cube.cube")[0].grid
    frame = AutoFileParser(DATA / "wavefunction" / name)[0]
    points = grid.origin.m + np.indices(grid.shape).reshape(3, -1).T @ grid.axes.m
    density = prepare_field(frame, field="electron_density")
    # The reference stores six decimals for positions and six significant
    # figures for each density, even in its very low density tail.
    np.testing.assert_allclose(density.evaluate(points), grid.values.ravel(), rtol=8e-6, atol=0)
    spin = prepare_field(frame, field="spin_density")
    np.testing.assert_array_equal(spin.evaluate(points), np.zeros(len(points)))


@pytest.mark.parametrize(
    "left,right,field,tolerance",
    [
        ("wavefunction/ion.fchk", "wavefunction/ion.wfn", "spin_density", 1e-7),
        ("wavefunction/ion.json", "wavefunction/ion.molden.input", "spin_density", 1e-8),
        ("psi4/water_mocart.out", "psi4/water_mocart.fchk", "electron_density", 3e-7),
        ("psi4/water_mopure.out", "psi4/water_mopure.fchk", "electron_density", 3e-7),
    ],
)
def test_native_exports_of_the_same_calculation_agree_at_off_axis_points(
    left, right, field, tolerance
):
    points = np.random.default_rng(912).normal(size=(127, 3))
    a, b = (AutoFileParser(DATA / name)[0] for name in (left, right))
    original = prepare_field(a, field=field).evaluate(points)
    reference = prepare_field(b, field=field).evaluate(points)
    assert np.max(np.abs(reference)) > 0.1
    np.testing.assert_allclose(original, reference, atol=tolerance, rtol=0)


def test_orca_real_f_harmonic_uses_the_native_phase_and_embedded_normalization_once():
    # ORCA's m=+3 function is minus the normalized x(x²-3y²) solid harmonic.
    alpha = 0.75
    radial_norm = (2 * alpha / np.pi) ** 0.75 * (4 * alpha) ** 1.5
    frame = AutoMemoryParser(f"""[Molden Format]
[Title]
Molden file created by orca_2mkl
[Atoms] AU
H 1 1 0 0 0
[GTO]
1 0
f 1 1
{alpha} {radial_norm}
[5D7F]
[MO]
Sym= A
6 1.0
""")[0]
    field = prepare_field(frame, field="orbital", orbitals=(0,))
    x, y, _ = POINTS.T
    expected = -radial_norm * x * (x**2 - 3 * y**2) / np.sqrt(24)
    expected *= np.exp(-alpha * (POINTS**2).sum(axis=1))
    np.testing.assert_allclose(field.evaluate(POINTS), expected[:, None], atol=1e-15)
    assert frame.wavefunction.coefficients[0, 5] == 1


@pytest.mark.parametrize("name", ["rohf.log", "natural.log"])
def test_shared_spatial_occupations_cannot_determine_open_or_fractional_spin(name):
    frame = AutoFileParser(DATA / "wavefunction" / name)[0]
    field = prepare_field(frame, field="electron_density")
    np.testing.assert_allclose(field.centers, frame.standard_coords.m_as("bohr"))
    assert np.all(field.evaluate(POINTS) > 0)
    with pytest.raises(MissingExportData, match="Spin density"):
        prepare_field(frame, field="spin_density")


@pytest.mark.parametrize("orbitals", [(), None, (0, 0), (4,), (-1,), (True,), (1.0,)])
def test_orbital_indices_are_distinct_nonnegative_global_integers(orbitals):
    with pytest.raises((ValueError, TypeError), match="[Oo]rbital"):
        prepare_field(_hydrogen(), field="orbital", orbitals=orbitals)


def test_sampling_requires_known_conventions_and_matching_centers():
    frame = _hydrogen()
    wf = frame.wavefunction
    wf.occupations = np.array([1, 0, 0, 0])
    wf.basis.normalization = "source"
    with pytest.raises(MissingExportData, match="normalization"):
        prepare_field(frame, field="electron_density")
    wf.basis.normalization = "normalized_primitives"
    wf.basis.functions[0].scale_factor = 0.5
    with pytest.raises(ValueError, match="scale factors"):
        prepare_field(frame, field="electron_density")
    wf.basis.functions[0].scale_factor = 1
    wf.orientation = "unknown"
    with pytest.raises(MissingExportData, match="orientation"):
        prepare_field(frame, field="electron_density")
    wf.orientation = "standard"
    with pytest.raises(MissingExportData, match="standard"):
        prepare_field(frame, field="electron_density")
    wf.orientation = "source"
    wf.basis.shell_coordinates = np.ones((2, 3)) * atom_ureg.bohr
    with pytest.raises(ValueError, match="shell coordinates"):
        prepare_field(frame, field="electron_density")
    wf.basis.shell_coordinates = None
    wf.coefficients[1, 0] = np.nan
    with pytest.raises(ValueError, match="finite"):
        prepare_field(frame, field="electron_density")


def test_invalid_density_and_points_are_rejected():
    frame = _hydrogen()
    wf = frame.wavefunction
    wf.occupations = np.array([2.1, 0, 0, 0])
    with pytest.raises(ValueError, match="occupation"):
        prepare_field(frame, field="electron_density")
    wf.occupations[0] = 1
    with pytest.raises(MissingExportData, match="Spin density"):
        prepare_field(frame, field="spin_density")
    with pytest.raises(ValueError, match="indices"):
        prepare_field(frame, field="electron_density", orbitals=(0,))
    field = prepare_field(frame, field="electron_density")
    for invalid in (
        np.zeros((3, 1)),
        np.array([[np.inf, 0, 0]]),
        np.ma.masked_all((2, 3)),
        POINTS * (1 + 1j),
    ):
        with pytest.raises(ValueError, match="points"):
            field.evaluate(invalid)


def test_nonfinite_density_is_not_returned_when_finite_coefficients_overflow_on_squaring():
    frame = _hydrogen()
    frame.wavefunction.coefficients[0, 0] = 1e200
    frame.wavefunction.occupations = np.array([1, 0, 0, 0])
    field = prepare_field(frame, field="electron_density")
    with pytest.raises(ValueError, match="Non-finite"):
        field.evaluate(POINTS)
