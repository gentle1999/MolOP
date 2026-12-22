"""ORCA 6 output tables and the text formats used to export orbital and derivative data."""

from __future__ import annotations

import json
from hashlib import sha256
from pathlib import Path
from shutil import copyfile

import numpy as np
import pytest

from molop import AutoFileParser, AutoMemoryParser
from molop.io.codec_exceptions import ParseError
from molop.io.logic.orca.log.frame_parsers._orca_extractors import extract_orca_forces
from molop.unit import atom_ureg


FILES = Path(__file__).parent / "test_files"
ORCA = FILES / "orca"
WF = FILES / "wavefunction"
HESS = ORCA / "H2O_hess_orca.hess"


def test_standalone_engrad_keeps_unknown_program_and_validates_arrays():
    path = FILES / "xtbaux/open/water.engrad"
    disk = AutoFileParser(path, capture_source_evidence=True)
    memory = AutoMemoryParser(path.read_bytes())
    assert disk.source_format == memory.source_format == "engrad"
    assert not disk.qm_software and not disk[0].qm_software
    assert disk[0].force_source_field == "engrad"
    assert disk[0].task_requests[0].task_type == "gradient"
    np.testing.assert_array_equal(disk[0].forces.m, memory[0].forces.m)
    assert disk[0].forces[0, 0].m_as("hartree/bohr") == pytest.approx(-0.02611553047)
    lean = AutoFileParser(path, only_extract_structure=True)[0]
    assert lean.forces is lean.energies is None
    np.testing.assert_array_equal(lean.coords.m, disk[0].coords.m)
    with pytest.raises(ValueError, match="Incomplete engrad"):
        AutoMemoryParser(path.read_text(encoding="utf-8").rstrip().rsplit("\n", 1)[0])


def test_engrad_rejects_shifted_or_invalid_fields_even_when_token_counts_match():
    text = (FILES / "xtbaux/open/water.engrad").read_text(encoding="utf-8")
    source = text.replace("0.026115530470", "2.6115530470D-2").replace("1.8141371", "1.8141371d+0")
    expected = AutoMemoryParser(text)[0]
    frame = AutoMemoryParser(source.replace("\n", "\r\n"))[0]
    np.testing.assert_array_equal(frame.forces.m, expected.forces.m)
    np.testing.assert_array_equal(frame.coords.m, expected.coords.m)
    for bad in ("1_0", "Inf", "nan", "1.0 0.0"):
        with pytest.raises(ValueError):
            AutoMemoryParser(text.replace("0.026115530470", bad))
        with pytest.raises(ValueError):
            AutoMemoryParser(text.replace("1.8141371", bad), only_extract_structure=True)


def test_orca_six_orbital_headers_complete_truncated_virtual_levels():
    files = ORCA / "output_files/cclib/basicORCA6.0"
    frame = AutoFileParser(files / "dvb_td.out")[-1]
    levels = frame.molecular_orbitals
    wf = frame.wavefunction
    assert len(levels) == 60
    assert levels.alpha_symmetries[1] == "1-Ag"
    assert levels.alpha_symmetries[-1] is None
    assert levels.alpha_energies[1].m == pytest.approx(-10.017271, abs=1e-9, rel=0)
    assert wf.energies[1].m == pytest.approx(-10.01727, abs=1e-9, rel=0)
    assert levels.alpha_energies[-1] == wf.energies[-1]
    np.testing.assert_array_equal(levels[-1].coefficient, wf.coefficients[-1])
    short = AutoFileParser(files / "dvb_rocis.out")[-1]
    assert short.wavefunction is None
    assert len(short.molecular_orbitals) == 46
    assert short.molecular_orbitals[-1].beta_energy is None


def test_orca_six_analytic_gradient_and_engrad(tmp_path):
    # AutoCI uses zero-based rows without element symbols.
    header = "-------------------------------\nCARTESIAN GRADIENT (ANALYTIC)\n-------------------------------\n"
    gradient = (
        header + "  0:  0.0  0.0  0.001\n  1:  0.0 -0.002 -0.0005\n  2:  0.0  0.002 -0.0005\n"
    )
    expected = np.array([[0, 0, -0.001], [0, 0.002, 0.0005], [0, -0.002, 0.0005]])
    np.testing.assert_allclose(extract_orca_forces(gradient, 3).m_as("hartree/bohr"), expected)
    assert extract_orca_forces(gradient.replace("  0:", "  2:"), 3) is None
    assert extract_orca_forces(gradient, 4) is None
    log = copyfile(WF / "ion.out", tmp_path / "job.out")
    path = log.with_suffix(".engrad")
    body = """# Number of atoms
3
# Energy, Eh
-74.656702690211
# Gradient
0
0
1D-3
0
-0.002
-0.0005
0
0.002
-0.0005
# Atomic numbers and coordinates in bohr
8 0 0 0
1 0 0 1.8141371
1 1.7563530 0 -0.4542240
"""
    path.write_text(body, encoding="utf-8")
    f = AutoFileParser(log, sidecars=True, capture_source_evidence=True)[0]
    assert f.force_source_field == "ORCA engrad"
    assert f.forces_orientation == "source"
    np.testing.assert_allclose(f.forces.m_as("hartree/bohr"), expected)
    assert f.sidecar_sources[0].kind == "engrad"
    path.write_text(body.replace("-74.656702690211", "-73.0"), encoding="utf-8")
    with pytest.raises(ParseError, match="inconsistent .*energy"):
        AutoFileParser(log, sidecars=True)


def test_orca_hessian_file_and_memory():
    raw = HESS.read_text(encoding="utf-8").replace("\n", "\r\n").encode("utf-8")
    memory = AutoMemoryParser(raw, capture_source_evidence=True)
    disk = AutoFileParser(HESS)
    assert disk.source_format == memory.source_format == "orcahess"
    assert memory.artifact_sha256 == sha256(raw).hexdigest()
    assert disk.qm_software == "ORCA"
    f = memory[0]
    assert f.atoms == [8, 1, 1]
    assert f.energies is None
    assert f.atomic_masses_source == "orca_hess_atoms"
    assert f.thermal_informations.frequency_scale_factor == 1.0
    np.testing.assert_allclose(f.coords.m_as("bohr")[0], [-0.002078698747, 0.686159559227, 0.0])
    assert f.hessian_orientation == "source"
    assert f.hessian.shape == (9, 9)
    np.testing.assert_array_equal(disk[0].hessian.m, f.hessian.m)
    # Preserve the asymmetry of a finite-difference Hessian.
    assert f.hessian[0, 1].m_as("hartree/bohr**2") == pytest.approx(4.3731133406e-3)
    assert f.hessian[1, 0].m_as("hartree/bohr**2") == pytest.approx(4.3734575425e-3)
    v = f.vibrations
    assert v.source_mode_indices == [6, 7, 8]
    np.testing.assert_allclose(v.frequencies.m, [1567.610851, 3467.698182, 3651.462209])
    np.testing.assert_allclose(v.IR_intensities.m_as("km/mol"), [79.8826, 7.2564, 69.0941])
    assert v.vibration_modes[0].m[0, 0] == pytest.approx(1.8848402945e-4)
    lean = AutoFileParser(HESS, only_extract_structure=True)[0]
    assert lean.hessian is lean.vibrations is None
    np.testing.assert_array_equal(lean.coords.m, f.coords.m)
    assert AutoFileParser(FILES / "xtbaux/optimized/hessian").source_format == "xtbaux"


def test_orca_hessian_raman_modes_and_depolarization():
    # ORCA 5.0.4, RHF/STO-3G TightSCF NumFreq with %elprop Polar 1 end.
    path = ORCA / "water_raman_hf_sto3g.hess"
    v = AutoFileParser(path)[0].vibrations
    assert v.source_mode_indices == [6, 7, 8]
    np.testing.assert_allclose(v.frequencies.m, [2049.642280, 4459.952567, 4762.010156])
    np.testing.assert_allclose(
        v.IR_intensities.m_as("km/mol"), [11.18146280, 37.51139499, 20.52086010]
    )
    np.testing.assert_allclose(
        v.raman_activities.m_as("angstrom**4/amu"), [8.2305, 44.2903, 17.7117]
    )
    np.testing.assert_allclose(v.raman_depolarization_ratios.m, [0.7182, 0.1857, 0.75])
    header, rows = path.read_text(encoding="utf-8").split("$raman_spectrum")
    with pytest.raises(ValueError, match="Raman spectrum row 6"):
        AutoMemoryParser(header + "$raman_spectrum" + rows.replace("2049.64", "2048.00"))
    assert AutoFileParser(path, only_extract_structure=True)[0].vibrations is None


def test_orca_hessian_single_atom_and_repeated_spectrum():
    spectrum = "$ir_spectrum\n3\n" + "0.00 0.0 0.0 0.0 0.0 0.0\n" * 3
    text = """$orca_hessian_file
$hessian
3
0 1 2
0 6.3E-12 0 0
1 0 3.9E-12 0
2 0 0 3.8E-12
$atoms
1
Ne 20.17900 0.0 0.0 0.0
$vibrational_frequencies
3
0 0.000000
1 0.000000
2 0.000000
"""
    frame = AutoMemoryParser(text + spectrum * 2 + "$end\n")[0]
    assert frame.atoms == [10]
    assert frame.hessian.shape == (3, 3)
    assert frame.vibrations is None
    with pytest.raises(ValueError, match="Conflicting ORCA"):
        AutoMemoryParser(text + spectrum + spectrum.replace("0.00", "1.00", 1))


def test_orca_matrix_block_indices_width_and_finite_values():
    source = """$orca_hessian_file
$hessian
3
2 0
0 3D0 1
1 6 4
2 9 7
1
0 2
1 5d0
2 8
$atoms
1
Ne 20.179 0 0 0
$end
"""
    matrix = AutoMemoryParser(source)[0].hessian.m_as("hartree/bohr**2")
    np.testing.assert_array_equal(matrix, np.arange(1, 10).reshape(3, 3))

    for damaged in ("1 3 1", "0.0 3 1", "0 3", "0 3 1 2", "0 3 NaN", "0 3 1_2", "0 3 1E999"):
        with pytest.raises(ValueError):
            AutoMemoryParser(source.replace("0 3D0 1", damaged))


def test_orca_frequency_scale_is_metadata_not_a_second_correction(tmp_path):
    raw = HESS.read_text(encoding="utf-8")
    scaled = raw.replace(
        "$frequency_scale_factor\n  1.000000", "$frequency_scale_factor\n  1.035000"
    )
    path = tmp_path / "water.hess"
    path.write_text(scaled, encoding="utf-8")
    frame = AutoFileParser(path)[0]
    assert frame.thermal_informations.frequency_scale_factor == 1.035
    assert frame.vibrations.frequencies.m[0] == pytest.approx(1567.610851)
    log = copyfile(HESS.with_suffix(".out"), tmp_path / "water.out")
    with pytest.raises(ParseError, match="frequency scale factor"):
        AutoFileParser(log, sidecars=True)


def test_orca_modern_hessian_fields_and_invalid_columns():
    raw = HESS.read_text(encoding="utf-8")
    before, ir = raw.split("$ir_spectrum\n9\n")
    rows = ir.splitlines()
    for i in range(9):
        wn, *rest = rows[i].split()
        rows[i] = " ".join([wn, "0.123", *rest])
    before = before.replace(
        "$act_energy\n        0.000000", "$charge\n1\n$multiplicity\n2\n$act_energy\n-75.1"
    )
    text = before + "$ir_spectrum\n9\n" + "\n".join(rows)
    frame = AutoMemoryParser(text)[0]
    assert (frame.charge, frame.multiplicity) == (1, 2)
    assert frame.energies.total_energy.m_as("hartree") == pytest.approx(-75.1)
    assert frame.vibrations.IR_intensities.m[0] == pytest.approx(79.8826)
    with pytest.raises(ValueError, match="column indices"):
        AutoMemoryParser(raw.replace("5                  6", "4                  6", 1))
    with pytest.raises(ValueError, match="IR spectrum"):
        AutoMemoryParser(raw.replace("1567.61      79.8826", "1568.61      79.8826"))
    with pytest.raises(ValueError):
        AutoFileParser(ORCA / "H2O_hess_orca_broken.hess")


def test_orca_json_native_basis_overlap_densities_and_spin():
    path = WF / "ion.json"
    parsed = AutoFileParser(path, capture_source_evidence=True)
    memory = AutoMemoryParser(path.read_bytes())
    assert parsed.source_format == memory.source_format == "orcajson"
    assert parsed.qm_software == "ORCA"
    assert parsed.qm_software_version == "5.0.4"
    assert parsed.artifact_sha256 == sha256(path.read_bytes()).hexdigest()
    assert "_source_records" not in parsed.__dict__
    f = parsed[0]
    assert (f.charge, f.multiplicity) == (1, 2)
    assert f.atoms == [8, 1, 1]
    assert f.method == "UHF"
    wf = f.wavefunction
    assert wf.coefficients.shape == (14, 7)
    assert wf.spins == ["alpha"] * 7 + ["beta"] * 7
    assert wf.source_indices == list(range(7)) * 2
    assert wf.electron_count == 9
    assert wf.ao_center_indices == [0, 0, 0, 0, 0, 1, 2]
    assert len(wf.ao_labels) == wf.basis.n_functions == 7
    assert wf.basis.functions[2].cartesian_powers == (0, 0, 1)
    log = AutoFileParser(WF / "ion.out")[0]
    assert wf.ao_labels == log.wavefunction.ao_labels
    np.testing.assert_array_equal(wf.coefficients, memory[0].wavefunction.coefficients)
    np.testing.assert_allclose(wf.coefficients, log.wavefunction.coefficients, atol=5.1e-7, rtol=0)
    np.testing.assert_allclose(
        wf.overlap_matrix, log.wavefunction.overlap_matrix, atol=5.1e-7, rtol=0
    )
    for matrix in np.split(wf.coefficients, 2):
        np.testing.assert_allclose(matrix @ wf.overlap_matrix @ matrix.T, np.eye(7), atol=1e-11)
    for name, count in [("scfp", 9), ("scfr", 1)]:
        assert np.trace(wf.density_matrices[name] @ wf.overlap_matrix) == pytest.approx(count)
    assert f.molecular_orbitals.HOMO_id == 4
    assert AutoFileParser(path, only_extract_structure=True)[0].wavefunction is None
    without_basis = json.loads(path.read_text(encoding="utf-8"))
    for atom in without_basis["Molecule"]["Atoms"]:
        del atom["BasisFunctions"]
    minimal = AutoMemoryParser(json.dumps(without_basis))[0].wavefunction
    assert minimal.basis is None
    assert minimal.ao_center_indices == wf.ao_center_indices
    assert minimal.ao_labels == wf.ao_labels


def test_orca_six_json_basis_and_population_columns():
    atom = {
        "Idx": 0,
        "ElementNumber": 2,
        "Coords": [1, 0, 0],
        "Basis": [{"Shell": "s", "Exponents": [0.8], "Coefficients": [1.0]}],
        "BasisAuxJ": [{"Shell": "p", "Exponents": [0.5], "Coefficients": [1.0]}],
        "MullikenCharge": 0.0,
        "LoewdinCharge": 0.0,
        "LoewdinSpin": 0.0,
    }
    molecule = {
        "Atoms": [atom],
        "HFTyp": "RHF",
        "Charge": 0,
        "Multiplicity": 1,
        "CoordinateUnits": "Bohrs",
        "MolecularOrbitals": {
            "EnergyUnit": "Eh",
            "OrbitalLabels": ["0He   1s"],
            "MOs": [
                {
                    "MOCoefficients": [1.0],
                    "OrbitalEnergy": -0.8,
                    "Occupancy": 2.0,
                    "OrbitalSymLabel": "A",
                }
            ],
        },
    }
    doc = {"ORCA Header": {"Version": "6.1.0"}, "Molecule": molecule}
    f = AutoMemoryParser(json.dumps(doc))[0]
    assert f.qm_software_version == "6.1.0"
    assert f.coords.units == atom_ureg.angstrom
    assert f.coords[0, 0].m_as("bohr") == pytest.approx(1)
    wf = f.wavefunction
    assert wf.source_format == "orcajson"
    assert wf.spins == ["alpha_beta"]
    assert wf.basis.n_functions == wf.n_functions == 1
    assert wf.symmetries == ["A"]
    assert f.molecular_orbitals[0].total_occupancy == 2
    assert f.charge_spin_populations["mulliken_charges"].values[0] == 0
    assert f.charge_spin_populations["lowdin_spins"].values[0] == 0
    del molecule["MolecularOrbitals"]
    basis_only = AutoMemoryParser(json.dumps(doc))[0]
    assert basis_only.wavefunction.coefficients.shape == (0, 1)
    assert basis_only.molecular_orbitals is None


@pytest.mark.parametrize(
    ("field", "message"),
    [
        ("Idx", "atom index"),
        ("CoordinateUnits", "CoordinateUnits"),
        ("OrbitalLabels", "AO labels"),
        ("MOCoefficients", "shape"),
        ("Occupancy", "occupation"),
        ("OrbitalEnergy", "OrbitalEnergy"),
        ("MOs", "equally sized"),
        ("S-Matrix", "matri"),
    ],
)
def test_orca_json_rejects_inconsistent_axes(field, message):
    doc = json.loads((WF / "ion.json").read_text(encoding="utf-8"))
    mol = doc["Molecule"]
    orbitals = mol["MolecularOrbitals"]
    if field == "Idx":
        mol["Atoms"][0][field] = 1
    elif field == "CoordinateUnits":
        mol[field] = "unknown"
    elif field == "MOs":
        orbitals[field].pop()
    elif field == "OrbitalLabels":
        orbitals[field][-1] = "0C  1s"
    elif field == "MOCoefficients":
        for mo in orbitals["MOs"]:
            mo[field].pop()
    elif field == "S-Matrix":
        mol[field] = [[1.0]]
    elif field == "Occupancy":
        orbitals["MOs"][0][field] = 2
    else:
        del orbitals["MOs"][0][field]
    with pytest.raises(ValueError, match=message):
        AutoMemoryParser(json.dumps(doc))


def test_structure_only_skips_derivative_payloads_but_checks_atom_records():
    engrad = (FILES / "xtbaux/open/water.engrad").read_text(encoding="utf-8")
    bad = engrad.replace("-75.961409123462", "*******").replace("0.026115530470", "*******")
    geometry = AutoMemoryParser(bad, only_extract_structure=True)[0]
    assert geometry.atoms == [8, 1, 1]
    assert geometry.energies is geometry.forces is None
    with pytest.raises(ValueError):
        AutoMemoryParser(bad)
    for malformed in (
        engrad + "0\n",
        engrad.rsplit("1.7563530", 1)[0],
        engrad.replace("         3\n", " 0\n"),
    ):
        for structure_only in (True, False):
            with pytest.raises(ValueError):
                AutoMemoryParser(malformed, only_extract_structure=structure_only)

    hessian = """$orca_hessian_file
$hessian
3
damaged matrix
$atoms
1
Ne 20.179 0 0 0
$charge
0
$multiplicity
1
$end
"""
    geometry = AutoMemoryParser(hessian, only_extract_structure=True)[0]
    assert geometry.atoms == [10]
    assert geometry.atomic_masses.m[0] == pytest.approx(20.179)
    assert geometry.hessian is geometry.vibrations is None
    with pytest.raises(ValueError, match="hessian"):
        AutoMemoryParser(hessian)
    with pytest.raises(ValueError, match="Duplicate"):
        AutoMemoryParser(
            hessian.replace("$end", "$atoms\n1\nNe 20 0 0 0\n$end"), only_extract_structure=True
        )
