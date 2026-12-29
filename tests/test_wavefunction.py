"""Shared AO/MO invariants and numerical comparisons across independently written files."""

from __future__ import annotations

import json
from hashlib import sha256
from math import factorial, prod
from pathlib import Path

import numpy as np
import pytest
from scipy.special import lpmv

from molop import AutoFileParser, AutoMemoryParser, AutoParser
from molop.io.base_models.DataClasses import GaussianBasis, GaussianBasisFunction, Wavefunction
from molop.io.base_models.source import ParsePresence
from molop.unit import atom_ureg


FILES = Path(__file__).parent / "test_files"
DATA = FILES / "wavefunction"


def _angular_component(function, delta):
    if function.cartesian_powers is not None:
        return np.prod(delta ** np.asarray(function.cartesian_powers), axis=1)
    # Real regular solid harmonics with the PySCF/Molden phase convention.
    degree, order = function.angular_momentum, abs(function.spherical_m)
    radius = np.linalg.norm(delta, axis=1)
    azimuth = np.arctan2(delta[:, 1], delta[:, 0])
    scale = np.sqrt(factorial(degree - order) / factorial(degree + order))
    legendre = (-1) ** order * lpmv(order, degree, delta[:, 2] / radius)
    angular = 1
    if order:
        trig = np.sin if function.spherical_m < 0 else np.cos
        angular = np.sqrt(2) * trig(order * azimuth)
    return scale * legendre * angular * radius**degree


def _sample_orbitals(frame, points):
    """Evaluate real orbitals at points in bohr for the tested normalization conventions."""
    wf = frame.wavefunction
    basis = wf.basis
    coords = frame.standard_coords if wf.orientation == "standard" else frame.coords
    columns = []
    for function in basis.functions:
        radial = function.primitive_slice
        delta = points - coords.m_as("bohr")[function.center_index]
        alpha = basis.exponents.m_as("1/bohr**2")[radial]
        weights = basis.contraction_coefficients[radial]
        if basis.normalization == "normalized_primitives":
            degree = function.angular_momentum
            powers = function.cartesian_powers or (degree, 0, 0)
            odd_factorial = prod(factorial(2 * p) / (2**p * factorial(p)) for p in powers)
            weights = (
                weights
                * (2 * alpha / np.pi) ** 0.75
                * (4 * alpha) ** (degree / 2)
                / np.sqrt(odd_factorial)
            )
        else:
            assert basis.normalization in {
                "included_in_contraction_coefficients",
                "included_in_mo_coefficients",
            }
        gaussian = np.exp(-np.square(delta).sum(axis=1)[:, None] * alpha)
        columns.append((gaussian @ weights) * _angular_component(function, delta))
    return wf.coefficients @ np.asarray(columns)


def test_molden_solid_harmonics_and_wfn_cartesian_d_f_g_agree():
    molden, wfn = (AutoFileParser(DATA / name)[0] for name in ("angular.molden", "angular.wfn"))
    assert molden.wavefunction.coefficients.shape == (3, 21)
    assert wfn.wavefunction.coefficients.shape == (3, 31)
    points = np.random.default_rng(483).normal(size=(120, 3))
    np.testing.assert_allclose(
        _sample_orbitals(molden, points), _sample_orbitals(wfn, points), atol=4e-9, rtol=0
    )


@pytest.mark.parametrize("target", ["molden", "wfn"])
@pytest.mark.parametrize(
    "filename",
    [
        "water.molden",
        "water.wfn",
        "angular.molden",
        "angular.wfn",
        "ion.log",
        "ion.fchk",
        "ion.out",
        "ion.json",
        "ion.molden.input",
        "ion.wfn",
        "natural.log",
        "rohf.log",
        "../xtbaux/open/molden.input",
        "../xtbaux/optimized/molden.input",
    ],
)
def test_wavefunction_writer_roundtrip(filename, target):
    source = AutoFileParser(DATA / filename)
    frame = source[-1]
    wf = frame.wavefunction
    points = np.random.default_rng(742).normal(size=(90, 3))
    reference = _sample_orbitals(frame, points)
    rendered = source.format_transform(target)
    assert frame.format_transform(target) == rendered
    result = AutoMemoryParser(rendered)
    assert result.source_format == target
    parsed = result[0]
    copy = parsed.wavefunction
    assert parsed.atoms == frame.atoms
    assert (parsed.charge, parsed.multiplicity) == (frame.charge, frame.multiplicity)
    assert copy.orbital_kind == wf.orbital_kind
    assert copy.spin_resolved == wf.spin_resolved
    if wf.spin_resolved or wf.spin_assignment == "unknown":
        assert copy.spins == wf.spins
    np.testing.assert_allclose(copy.nuclear_charges, wf.nuclear_charges)
    np.testing.assert_allclose(copy.occupations, wf.occupations, atol=5e-8, rtol=0)
    if wf.energies is None:
        assert copy.energies is parsed.molecular_orbitals is None
    else:
        np.testing.assert_allclose(
            copy.energies.m_as("hartree"), wf.energies.m_as("hartree"), atol=5.1e-7, rtol=0
        )
    if target == "wfn":
        if frame.energies is None:
            assert parsed.energies is None
        else:
            assert parsed.energies.total_energy.m_as("hartree") == pytest.approx(
                frame.energies.total_energy.m_as("hartree"), abs=1e-11
            )
        if wf.virial_ratio is None:
            assert copy.virial_ratio is None
        else:
            assert copy.virial_ratio == pytest.approx(wf.virial_ratio, abs=5.1e-9)
    np.testing.assert_allclose(
        _sample_orbitals(parsed, points), reference, atol=2e-7 if target == "wfn" else 1e-12, rtol=0
    )
    np.testing.assert_array_equal(_sample_orbitals(frame, points), reference)


@pytest.mark.parametrize("target", ["molden", "wfn"])
def test_wavefunction_writer_occupied_gaussian_orbitals(target):
    frame = AutoFileParser(DATA / "ion.fchk")[0]
    # Exercise unit conversions independently of the parser's default units.
    frame.wavefunction.energies = frame.wavefunction.energies.to("eV")
    frame.wavefunction.basis.exponents = frame.wavefunction.basis.exponents.to("angstrom**-2")
    text = frame.format_transform(target, occupied_only=True)
    result = AutoMemoryParser(text)[0]
    reference = AutoFileParser(DATA / "ion.wfn")[0]
    assert result.wavefunction.spins == ["alpha"] * 5 + ["beta"] * 4
    points = np.random.default_rng(318).normal(size=(120, 3))
    np.testing.assert_allclose(
        _sample_orbitals(result, points), _sample_orbitals(reference, points), atol=4e-7, rtol=0
    )
    np.testing.assert_allclose(
        result.wavefunction.energies.m_as("hartree"),
        reference.wavefunction.energies.m_as("hartree"),
        atol=1e-6,
        rtol=0,
    )


@pytest.mark.parametrize("degree", [2, 3, 4, 5])
def test_all_real_solid_harmonics_to_cartesian_primitives(degree):
    label = "spdfgh"[degree]
    width = 2 * degree + 1
    # Keep each component separate, including negative m, so cancellation
    # between components cannot mask a wrong phase or power.
    text = f"""[Molden Format]
made by PySCF
[Atoms] AU
He 1 2 0 0 0
[GTO]
1 0
{label} 2 1
1.4 0.75
0.5 -0.125
[{width}{label.upper()}]
[MO]
"""
    for i in range(width):
        text += f"Ene= 0\nSpin= Alpha\nOccup= 0\n{i + 1} 1\n"
    source = AutoMemoryParser(text)[0]
    target = AutoMemoryParser(source.format_transform("wfn"))[0]
    assert target.wavefunction.coefficients.shape == (width, (degree + 1) * (degree + 2))
    points = np.random.default_rng(329).normal(size=(110, 3))
    np.testing.assert_allclose(
        _sample_orbitals(target, points), _sample_orbitals(source, points), atol=5e-9, rtol=0
    )
    if degree == 5:
        with pytest.raises(ValueError, match="angular momentum"):
            target.format_transform("molden")


@pytest.mark.parametrize("label,degree", [("d", 2), ("f", 3), ("g", 4)])
def test_mixed_shells_use_a_single_cartesian_molden_convention(label, degree):
    from molop.io.logic.wavefunction.parsers._basis import BasisBuilder

    builder = BasisBuilder(high_l_order="lexicographic")
    builder.add(0, label, [[1.4, 0.8], [0.5, -0.1]], pure=True)
    builder.add(0, label, [[0.85, 1.0]])
    basis = builder.build()
    frame = AutoFileParser(DATA / "angular.molden")[0]
    frame.wavefunction = Wavefunction(
        source_format="g16fchk",
        basis=basis,
        nuclear_charges=np.array([2.0]),
        coefficients=np.eye(basis.n_functions),
        occupations=np.zeros(basis.n_functions),
    )
    result = AutoMemoryParser(frame.format_transform("molden"))[0]
    assert result.wavefunction.n_functions == (degree + 1) * (degree + 2)
    assert all(fn.cartesian_powers is not None for fn in result.wavefunction.basis.functions)
    points = np.random.default_rng(435).normal(size=(64, 3))
    np.testing.assert_allclose(
        _sample_orbitals(result, points), _sample_orbitals(frame, points), atol=2e-14, rtol=0
    )


def test_molden_and_wfn_represent_the_same_wavefunction():
    molden, wfn = (AutoFileParser(DATA / name)[0] for name in ("water.molden", "water.wfn"))
    assert molden.atoms == wfn.atoms == [8, 1, 1]
    np.testing.assert_allclose(molden.coords.m, wfn.coords.m, atol=3e-9)
    assert molden.wavefunction.coefficients.shape == (7, 7)
    assert wfn.wavefunction.coefficients.shape == (7, 21)
    assert molden.wavefunction.basis.n_primitives == 15
    assert wfn.wavefunction.basis.n_primitives == 21
    assert molden.wavefunction.basis.functions[2].primitive_slice == slice(6, 9)
    assert molden.wavefunction.basis.functions[4].cartesian_powers == (0, 0, 1)
    assert wfn.wavefunction.basis.functions[7].source_type_code == 3
    assert wfn.wavefunction.basis.functions[7].cartesian_powers == (0, 1, 0)
    np.testing.assert_array_equal(wfn.wavefunction.basis.contraction_coefficients, np.ones(21))
    for frame in (molden, wfn):
        assert frame.wavefunction.electron_count == 10
        assert frame.molecular_orbitals.HOMO_id == 4
        assert frame.molecular_orbitals.LUMO_id == 5
        assert frame.molecular_orbitals[0].alpha_energy.m_as("hartree") == pytest.approx(
            -20.24209782
        )
        np.testing.assert_allclose(
            frame.molecular_orbitals[2].coefficient, frame.wavefunction.coefficients[2]
        )
    pts = np.random.default_rng(26).normal(size=(100, 3))
    np.testing.assert_allclose(
        _sample_orbitals(molden, pts), _sample_orbitals(wfn, pts), atol=3e-9, rtol=0
    )


@pytest.mark.parametrize("filename", ["water.molden", "water.wfn", "ion.molden.input", "ion.wfn"])
def test_wavefunction_public_readers_and_exports(filename):
    path = DATA / filename
    disk = AutoFileParser(path, capture_source_evidence=True)
    raw = path.read_text(encoding="utf-8").replace("\n", "\r\n").encode("utf-8")
    memory = AutoMemoryParser(raw, capture_source_evidence=True)
    fmt = "wfn" if filename.endswith("wfn") else "molden"
    assert disk.source_format == memory.source_format == fmt
    assert memory.artifact_sha256 == sha256(raw).hexdigest()
    assert memory[0].parse_presence["wavefunction"] == ParsePresence.PARSED
    wf = disk[0].wavefunction
    assert wf == memory[0].wavefunction
    assert Wavefunction.model_validate(wf.model_dump(round_trip=True)) == wf
    payload = json.loads(json.dumps(wf.to_unitless_dump_with_unit_keys(), allow_nan=False))
    assert payload["coefficients"] == wf.coefficients.tolist()
    assert len(payload["basis"]["functions"]) == wf.n_functions
    geometry = AutoMemoryParser(
        raw, only_extract_structure=True, total_charge=-1, total_multiplicity=3
    )
    assert geometry[0].wavefunction is geometry[0].molecular_orbitals is None
    assert geometry[0].atoms == disk[0].atoms
    assert (geometry.charge, geometry.multiplicity) == (-1, 3)


def test_wavefunction_batch_and_compound_extensions(tmp_path):
    paths = []
    for name in ("case.MOLDEN.input", "case.molden.inp", "molden", "case.MLD", "case.WFN"):
        path = tmp_path / name
        path.write_bytes(
            (DATA / ("water.wfn" if name.endswith("WFN") else "water.molden")).read_bytes()
        )
        paths.append(path)
    batch = AutoParser(paths, n_jobs=1)
    assert len(batch) == 5
    assert sorted(item.source_format for item in batch) == ["molden"] * 4 + ["wfn"]


def test_wfn_open_shell_and_gaussian_fchk_log_agree():
    log, fchk, wfn = (AutoFileParser(DATA / f"ion.{ext}")[0] for ext in ("log", "fchk", "wfn"))
    a, b, c = (frame.wavefunction for frame in (log, fchk, wfn))
    for frame in (log, fchk, wfn):
        assert (frame.charge, frame.multiplicity) == (1, 2)
        assert frame.wavefunction.spin_resolved
        assert frame.wavefunction.electron_count == 9
        assert frame.molecular_orbitals.HOMO_id == 4
        assert frame.molecular_orbitals.beta_HOMO_id == 3
    assert a.coefficients.shape == b.coefficients.shape == (14, 7)
    assert a.source_indices == list(range(1, 8)) * 2
    np.testing.assert_allclose(a.coefficients, b.coefficients, atol=5.1e-6, rtol=0)
    np.testing.assert_allclose(a.energies.m, b.energies.m, atol=5.1e-6, rtol=0)
    np.testing.assert_allclose(a.basis.exponents.m, b.basis.exponents.m, rtol=2e-8)
    np.testing.assert_allclose(
        a.basis.contraction_coefficients, b.basis.contraction_coefficients, rtol=2e-8
    )
    assert b.occupancy_origin == "electron_counts"
    assert a.occupancy_origin == "observed"
    alpha, beta = (
        a.density_matrices["Alpha Density Matrix"],
        a.density_matrices["Beta Density Matrix"],
    )
    np.testing.assert_allclose(alpha + beta, b.density_matrices["Total SCF Density"], atol=1.1e-5)
    np.testing.assert_allclose(alpha - beta, b.density_matrices["Spin SCF Density"], atol=1.1e-5)
    for channel in np.split(a.coefficients, 2):
        np.testing.assert_allclose(channel @ a.overlap_matrix @ channel.T, np.eye(7), atol=3e-5)
    assert c.coefficients.shape == (9, 21)
    assert c.source_indices == [1, 2, 3, 4, 5, 8, 9, 10, 11]
    assert c.spin_assignment == "orbital_indices"
    assert c.spins == ["alpha"] * 5 + ["beta"] * 4
    assert c.virial_ratio == pytest.approx(2.02196726)
    assert wfn.energies.total_energy.m_as("hartree") == pytest.approx(-74.656702676061)
    assert wfn.molecular_orbitals[4].beta_energy is None
    pts = np.random.default_rng(42).normal(size=(50, 3))
    np.testing.assert_allclose(
        _sample_orbitals(wfn, pts),
        _sample_orbitals(fchk, pts)[b.occupations > 0],
        atol=2e-7,
        rtol=0,
    )


def test_spin_channel_energies_preserve_units_and_missing_levels():
    wf = AutoFileParser(DATA / "ion.wfn")[0].wavefunction
    ev = wf.model_copy(update={"energies": wf.energies.to("eV")})
    orbitals = ev.to_molecular_orbitals()
    np.testing.assert_allclose(orbitals.alpha_energies.m_as("hartree"), wf.energies.m[:5])
    np.testing.assert_allclose(orbitals.beta_energies.m_as("hartree")[:4], wf.energies.m[5:])
    assert orbitals[4].beta_energy is None


def test_orca_unrestricted_mo_order_and_molden_export():
    log = AutoFileParser(DATA / "ion.out")[0]
    molden = AutoFileParser(DATA / "ion.molden.input")[0]
    assert (molden.charge, molden.multiplicity) == (1, 2)
    wf, external = log.wavefunction, molden.wavefunction
    assert wf.coefficients.shape == (14, 7)
    assert wf.ao_center_indices == [0, 0, 0, 0, 0, 1, 2]
    assert wf.ao_labels[2:5] == ["1pz", "1px", "1py"]
    assert wf.basis.functions[2].cartesian_powers == (0, 0, 1)
    assert external.basis.functions[2].cartesian_powers == (1, 0, 0)
    assert external.spin_assignment == "reported"
    assert external.spins == wf.spins == ["alpha"] * 7 + ["beta"] * 7
    np.testing.assert_allclose(
        wf.coefficients[:, [0, 1, 3, 4, 2, 5, 6]], external.coefficients, atol=5.1e-7
    )
    np.testing.assert_allclose(wf.energies.m, external.energies.m, atol=5.1e-6)
    for spin in ("alpha", "beta"):
        selected = np.asarray(wf.spins) == spin
        coeff = wf.coefficients[selected]
        density = (coeff.T * wf.occupations[selected]) @ coeff
        np.testing.assert_allclose(
            density, wf.density_matrices[f"{spin.title()} Density Matrix"], atol=2e-6
        )


def test_orca_six_retains_ao_labels_when_exponents_are_absent():
    files = FILES / "orca/output_files/cclib/basicORCA6.0"
    parsed = AutoFileParser(files / "dvb_td.out")
    wf = parsed[-1].wavefunction
    assert wf.basis is None
    assert wf.coefficients.shape == (60, 60)
    assert len(wf.ao_labels) == wf.n_functions
    assert wf.source_indices == list(range(60))
    np.testing.assert_allclose(
        wf.coefficients @ wf.overlap_matrix @ wf.coefficients.T, np.eye(60), atol=1e-5
    )


def test_fchk_independent_function_count_and_density():
    path = FILES / "g16fchk/naphthalen-2-ol.fchk"
    wf = AutoFileParser(path)[0].wavefunction
    assert wf.coefficients.shape == wf.orthonormal_basis.shape == (288, 290)
    assert wf.basis.n_functions == 290
    assert wf.basis.exponents.units == atom_ureg.Unit("bohr**-2")
    np.testing.assert_allclose(
        (wf.coefficients.T * wf.occupations) @ wf.coefficients,
        wf.density_matrices["Total SCF Density"],
        atol=3e-8,
        rtol=0,
    )
    assert AutoFileParser(path, only_extract_structure=True)[0].wavefunction is None


@pytest.mark.parametrize(
    "flag,width", [("", 35), ("[5D]", 31), ("[5D10F]", 34), ("[7F]", 32), ("[5D7F]\n[9G]", 25)]
)
def test_molden_pure_cartesian_sp_and_sparse_mos(flag, width):
    text = f"""[Molden Format]
[Atoms] Angs
Cl1 1 17 1.25 0 0
[Core]
Cl: 10
[GTO]
1 0
sp 2 1.0
1.0D+01 0.5 0.75
2.0D+00 0.2 0.45
d 1 1
1.0 1
f 1 1
1.0 1
g 1 1
1.0 1
{flag}
[MO]
Sym= B2
Ene= -0.5D+00
Spin= Alpha
Occup= 1.75
{width} 2D-1
1 -1.0
"""
    frame = AutoMemoryParser(text)[0]
    assert frame.atoms == [17]
    assert frame.coords.m[0, 0] == 1.25
    wf = frame.wavefunction
    assert wf.nuclear_charges.tolist() == [7]
    assert wf.coefficients.shape == (1, width)
    np.testing.assert_array_equal(wf.coefficients[0], [-1.0] + [0.0] * (width - 2) + [0.2])
    assert wf.basis.functions[1].primitive_slice == slice(2, 4)
    np.testing.assert_allclose(wf.basis.contraction_coefficients[:4], [0.5, 0.2, 0.75, 0.45])
    if "5D" in flag:
        assert [f.spherical_m for f in wf.basis.functions[4:9]] == [0, 1, -1, 2, -2]
    assert wf.symmetries == ["B2"]
    assert frame.molecular_orbitals.total_occupancies == [1.75]
    assert frame.molecular_orbitals.alpha_occupancies == [None]
    exported = AutoMemoryParser(frame.format_transform("molden"))[0]
    assert exported.atoms == [17]
    assert exported.wavefunction.nuclear_charges.tolist() == [7]
    assert exported.wavefunction.symmetries == ["B2"]
    assert exported.wavefunction.basis.functions[1].primitive_slice == slice(2, 4)
    np.testing.assert_array_equal(exported.wavefunction.coefficients, wf.coefficients)
    primitive = AutoMemoryParser(frame.format_transform("wfn"))[0]
    points = np.random.default_rng(42).normal(size=(30, 3))
    np.testing.assert_allclose(
        _sample_orbitals(primitive, points), _sample_orbitals(exported, points), atol=2e-8
    )


def test_molden_frequencies_and_geometry_trajectory():
    text = """[Molden Format]
[FREQ]
-17.0
[FR-COORD]
H 0 0 0
H 0 0 1.4
[FR-NORM-COORD]
vibration 7
0 0 0.1
0 0 -0.1
[INT]
4.5 1.5
"""
    frame = AutoMemoryParser(text)[0]
    assert frame.wavefunction is None
    assert frame.coords.m_as("bohr")[1, 2] == pytest.approx(1.4)
    vib = frame.vibrations
    assert vib.num_imaginary == 1
    assert vib.source_mode_indices == [7]
    assert vib.raman_activities.m[0] == 1.5
    assert vib.IR_intensities.m[0] == 4.5
    assert vib.vibration_modes[0].m_as("bohr")[1, 2] == pytest.approx(-0.1)
    trajectory = "[Molden Format]\n[GEOMETRIES] XYZ\n1\nfirst\nH 0 0 0\n1\nsecond\nH 1 0 0\n"
    assert len(AutoMemoryParser(trajectory)) == 2
    final = AutoMemoryParser(
        trajectory.replace("\n", "\r\n"), only_last_frame=True, capture_source_evidence=True
    )
    assert final[0].coords.m[0, 0] == 1.0


def test_molden_trajectory_preserves_bracketed_xyz_comments():
    trajectory = "[Molden Format]\n[GEOMETRIES] XYZ\n+1\n[frame 1]\nH 0 0 0\n1\n[Atoms]\nH 1 0 0"
    result = AutoMemoryParser(trajectory, parser_detection="molden")
    assert len(result) == 2
    assert result[1].coords.m[0, 0] == 1.0


def test_wfn_full_width_count_and_second_wavefunction_boundary():
    header = "Title\nGAUSSIAN              7 MOL ORBITALS1000000 PRIMITIVES        1 NUCLEI\n"
    atom = "H1 (CENTRE 1)  0.0 0.0 0.0 CHARGE = 1.0\n"
    assert AutoMemoryParser(header + atom, only_extract_structure=True)[0].atoms == [1]
    text = (DATA / "water.wfn").read_text()
    with pytest.raises(ValueError, match="Multiple WFN"):
        AutoMemoryParser(text + "\n" + text, parser_detection="wfn")


def test_wfn_structure_only_validates_explicit_molop_state():
    source = """MolOP wavefunction q=+1 mult=2
GAUSSIAN 1 MOL ORBITALS 1 PRIMITIVES 1 NUCLEI
H1 (CENTRE 1) 0 0 0 CHARGE = 1
"""
    frame = AutoMemoryParser(source, only_extract_structure=True)[0]
    assert (frame.charge, frame.multiplicity) == (1, 2)
    for state in ("q=+1 q=0", "q=1_0", "q=bad"):
        with pytest.raises(ValueError):
            AutoMemoryParser(
                source.replace("q=+1", state), only_extract_structure=True, parser_detection="wfn"
            )


@pytest.mark.parametrize(
    "key,value",
    [
        ("Idx", False),
        ("Coords", [True, 0.0, 0.0]),
        ("Coords", ["1_0", 0, 0]),
        ("NuclearCharge", True),
        ("Occupancy", False),
        ("MOCoefficients", "1_0"),
    ],
)
def test_orca_json_does_not_coerce_invalid_numeric_fields(key, value):
    source = json.loads((DATA / "ion.json").read_text())
    molecule = source["Molecule"]
    orbital = molecule["MolecularOrbitals"]["MOs"][0]
    if key == "MOCoefficients":
        orbital[key][0] = value
    elif key == "Occupancy":
        orbital[key] = value
    else:
        molecule["Atoms"][0][key] = value
    with pytest.raises(ValueError):
        AutoMemoryParser(json.dumps(source), parser_detection="orcajson")


def test_orca_json_sidecar_probe_handles_late_keys_and_property_summaries(tmp_path):
    path = tmp_path / "ion.out"
    path.write_bytes((DATA / "ion.out").read_bytes())
    companion = path.with_suffix(".json")
    raw = (DATA / "ion.json").read_text()
    prefix = '{"Padding": 0,'.ljust(19996)
    # Place "Molecule" across the default 20,000-character probe boundary.
    companion.write_text(prefix + raw[1:].lstrip())
    sidecars = AutoFileParser(path, sidecars=True)[0].sidecar_sources
    assert [s.kind for s in sidecars] == ["orcajson"]
    companion.write_text(
        json.dumps({"ORCA Header": {}, "Molecule": {"Atoms": [], "Props": "x" * 22000}})
    )
    assert not AutoFileParser(path, sidecars=True)[0].sidecar_sources


def test_wfn_multiwfn_spin_and_touching_fields():
    text = """Tiny
GAUSSIAN 2 MOL ORBITALS 2 PRIMITIVES 1 NUCLEI
H1 (CENTER 1) -12.12345678-14.12345678  0.00000000 CHARGE = 1.0
CENTER ASSIGNMENTS 1 1
TYPE ASSIGNMENTS 1 14
EXPONENTS 0.10000000D+010.25000000D+00
MO 1 OCC NO = 1.0 ORB. ENERGY = -0.4
-0.100000000D+01-0.200000000D+00
MO 2 OCC NO = 0.0 ORB. ENERGY = 0.5
  0.20000000D+00  0.10000000D+01
END DATA
 UHF ENERGY = -0.48123 VIRIAL(-V/T) = 2.10
 $MOSPIN $END

 1 2
"""
    parsed = AutoMemoryParser(text)
    wf = parsed[0].wavefunction
    assert parsed.method == parsed[0].method == "UHF"
    np.testing.assert_allclose(parsed[0].coords.m_as("bohr")[0], [-12.12345678, -14.12345678, 0])
    np.testing.assert_array_equal(wf.basis.exponents.m, [1, 0.25])
    assert wf.virial_ratio == 2.10
    assert wf.spins == ["alpha", "beta"]
    assert wf.spin_assignment == "reported"
    assert wf.basis.functions[1].cartesian_powers == (2, 1, 0)
    assert wf.coefficients[0, 1] == -0.2


def test_wavefunction_consistency_checks():
    wf = AutoFileParser(DATA / "water.molden")[0].wavefunction
    with pytest.raises(ValueError, match="basis functions"):
        Wavefunction.model_validate(
            {**wf.model_dump(round_trip=True), "coefficients": np.zeros((7, 8))}
        )
    with pytest.raises(ValueError, match="finite"):
        Wavefunction.model_validate(
            {**wf.model_dump(round_trip=True), "coefficients": np.full((7, 7), np.inf)}
        )
    with pytest.raises(ValueError, match="exponents"):
        GaussianBasis.model_validate(
            {**wf.basis.model_dump(round_trip=True), "exponents": -wf.basis.exponents}
        )
    with pytest.raises(ValueError, match="powers"):
        GaussianBasisFunction.model_validate(
            {**wf.basis.functions[0].model_dump(), "cartesian_powers": (1, 0, 0)}
        )


@pytest.mark.parametrize(
    "name,original,broken",
    [
        ("water.molden", "   1      0.994", "   8      0.994"),
        ("water.molden", "   1      0.994", "   2      0.994"),
        ("water.molden", "130.70932", "-3.0"),
        ("water.molden", "[GTO]", "[STO]"),
        ("water.molden", "[5d7f]", "[5d7f]\n[6d]"),
        ("water.wfn", "21 PRIMITIVES", "20 PRIMITIVES"),
        ("water.wfn", "CENTRE ASSIGNMENTS    1", "CENTRE ASSIGNMENTS    4"),
        ("water.wfn", "TYPE ASSIGNMENTS      1", "TYPE ASSIGNMENTS      99"),
        ("water.wfn", "END DATA", ""),
    ],
)
def test_malformed_wavefunctions_are_rejected(name, original, broken):
    text = (DATA / name).read_text(encoding="utf-8")
    assert original in text
    invalid = text.replace(original, broken, 1)
    fmt = name.split(".")[-1]
    with pytest.raises(ValueError):
        AutoMemoryParser(invalid, parser_detection=fmt)
    geometry = AutoMemoryParser(invalid, parser_detection=fmt, only_extract_structure=True)
    assert geometry[0].atoms == [8, 1, 1]


def test_gaussian_natural_occupations_reconstruct_mp2_density():
    frame = AutoFileParser(DATA / "natural.log")[0]
    wf = frame.wavefunction
    assert wf.orbital_kind == "natural"
    assert wf.energies is frame.molecular_orbitals is None
    assert wf.electron_count == pytest.approx(10)
    assert wf.occupations[-1] == pytest.approx(0.01259)
    chk = AutoFileParser(DATA / "natural.fchk")[0].wavefunction
    assert chk.virial_ratio == pytest.approx(2.0051080869)
    assert chk.post_scf_norm == pytest.approx(1.00660069375)
    assert set(chk.density_matrices) == {"Total SCF Density", "Total MP2 Density"}
    rho = chk.density_matrices["Total MP2 Density"]
    np.testing.assert_allclose(wf.density_matrices["Density Matrix"], rho, atol=5.1e-6)
    np.testing.assert_allclose(
        (wf.coefficients.T * wf.occupations) @ wf.coefficients, rho, atol=2e-5, rtol=0
    )


def test_gaussian_shared_open_shell_and_orthonormal_basis():
    frame = AutoFileParser(DATA / "rohf.log")[0]
    wf = frame.wavefunction
    assert wf.orbital_kind == "molecular"
    assert wf.occupancy_origin == "electron_counts"
    assert not wf.spin_resolved
    np.testing.assert_array_equal(wf.occupations, [2, 2, 2, 2, 1, 0, 0])
    assert frame.molecular_orbitals.beta_HOMO_id == 3
    assert wf.to_molecular_orbitals().beta_HOMO_id == 3
    for spin, occupied in (("Alpha", 5), ("Beta", 4)):
        occupied_mo = wf.coefficients[:occupied]
        np.testing.assert_allclose(
            occupied_mo.T @ occupied_mo, wf.density_matrices[f"{spin} Density Matrix"], atol=1.2e-5
        )
    chk = AutoFileParser(DATA / "ion.fchk")[0]
    basis = chk.wavefunction.basis
    assert basis.n_shells == 4
    np.testing.assert_allclose(
        basis.shell_coordinates.m_as("bohr"), chk.coords.m_as("bohr")[[0, 0, 1, 2]], atol=1e-8
    )
    overlap = AutoFileParser(DATA / "ion.log")[0].wavefunction.overlap_matrix
    transform = chk.wavefunction.orthonormal_basis
    np.testing.assert_allclose(transform @ overlap @ transform.T, np.eye(7), atol=2e-6)


def test_gaussian_pop_regular_uses_printed_mo_indices():
    f = AutoFileParser(DATA / "subset.log")[0]
    wf = f.wavefunction
    assert wf.basis is None
    assert wf.coefficients.shape == (10, 18)
    assert wf.source_indices == list(range(5, 15))
    assert f.molecular_orbitals.HOMO_id == 8
    assert f.molecular_orbitals[0].coefficient is None
    assert f.molecular_orbitals[14].coefficient is None
    for i in range(4, 14):
        np.testing.assert_array_equal(f.molecular_orbitals[i].coefficient, wf.coefficients[i - 4])
        assert wf.energies[i - 4] == f.molecular_orbitals[i].alpha_energy
    assert wf.coefficients[0, 2] == pytest.approx(0.46718)


def test_gaussian_gfprint_without_mos():
    frame = AutoFileParser(DATA / "gfprint.log")[0]
    wf = frame.wavefunction
    assert wf.coefficients.shape == (0, 19)
    assert wf.energies is wf.occupations is None
    assert wf.basis.n_shells == 8
    assert wf.basis.functions[1].primitive_slice == slice(6, 9)
    assert wf.basis.functions[2].primitive_slice == slice(9, 12)
    assert wf.basis.functions[14].cartesian_powers == (0, 1, 1)
    assert wf.basis.contraction_coefficients[9] == pytest.approx(0.07087426823)
    assert wf.to_molecular_orbitals() is None
    assert frame.molecular_orbitals.HOMO_id == 4


def test_pyscf_wfn_missing_metadata_and_adjacent_center_ids():
    water = AutoFileParser(DATA / "water.wfn")[0]
    assert water.qm_software == "PySCF"
    assert water.energies is water.wavefunction.virial_ratio is None
    centers = "\n".join(f"H{i} (CENTRE {i}) 0 0 {i}.0 CHARGE = 1.0" for i in range(1, 102))
    text = f"""From PySCF
GAUSSIAN 1 MOL ORBITALS 2 PRIMITIVES 101 NUCLEI
{centers}
CENTRE ASSIGNMENTS  100101
TYPE ASSIGNMENTS      1  1
EXPONENTS 1 2
CANMO 1
0.25 0.50
END DATA
ALDET    ENERGY =        0.0000000000   VIRIAL(-V/T)  =   0.00000000
"""
    f = AutoMemoryParser(text)[0]
    assert [func.center_index for func in f.wavefunction.basis.functions] == [99, 100]
    assert f.wavefunction.energies is f.wavefunction.occupations is None
    assert f.molecular_orbitals is f.energies is None


def test_orca_explicit_spin_headings_before_coefficients():
    text = (DATA / "ion.out").read_text(encoding="utf-8")
    marker = "                      0         1         2         3         4         5\n"
    first, alpha, beta = text.split(marker)
    wf = AutoMemoryParser(
        first + " SPIN UP ORBITALS\n" + marker + alpha + " SPIN DOWN ORBITALS\n" + marker + beta
    )[0].wavefunction
    assert wf.spins == ["alpha"] * 7 + ["beta"] * 7
    np.testing.assert_array_equal(
        wf.coefficients, AutoMemoryParser(text)[0].wavefunction.coefficients
    )


def test_molden_sparse_and_dense_orbitals_keep_column_order_across_sections():
    text = """[Molden Format]
[Atoms] Angs
H 1 1 0 0 0
[GTO]
1 0
p 1 1
1 1
[MO]
Sym= First
! This comment contains Occup= and is not a header
Occup = 1
1 0.25
2 -0.5D+00
3 0.75
[MO]
 Sym= Second
 Occup=0
3 1
# Zero omitted
1 0.5
"""
    wf = AutoMemoryParser(text)[0].wavefunction
    assert wf.symmetries == ["First", "Second"]
    np.testing.assert_array_equal(wf.coefficients, [[0.25, -0.5, 0.75], [0.5, 0, 1]])
    for invalid in ("1", "1 nan", "1 1.0 2 2.0", "1 0_5", "1 1\n1 2", "Occup=1"):
        with pytest.raises(ValueError):
            AutoMemoryParser(text.replace("1 0.5", invalid), parser_detection="molden")


@pytest.mark.parametrize("extra", ["", " 1.0 2.0", " nan", " 1_0"])
def test_wfn_rejects_wrong_coefficient_count_before_the_next_mo(extra):
    lines = (DATA / "water.wfn").read_text(encoding="utf-8").splitlines()
    next_mo = next(i for i, line in enumerate(lines) if line.startswith("MO  2 "))
    lines[next_mo - 1] = extra
    with pytest.raises(ValueError, match="coefficient"):
        AutoMemoryParser("\n".join(lines), parser_detection="wfn")
