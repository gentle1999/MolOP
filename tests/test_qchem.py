"""Q-Chem results share the public disk, memory, batch and conversion APIs."""

from __future__ import annotations

from hashlib import sha256
from pathlib import Path
from shutil import copyfile

import numpy as np
import pytest

from molop import AutoFileParser, AutoMemoryParser, AutoParser
from molop.io.codec_exceptions import ParseError
from molop.unit import atom_ureg


FILES = Path(__file__).parent / "test_files"
DATA = FILES / "qchem"
PCM = DATA / "water_hf_solvent_pcm_cpcm.out"
CHECKPOINT = PCM.with_suffix(".fchk")
MP2 = DATA / "water_mp2.out"


@pytest.mark.parametrize(
    "path,version,state,method,functional,total",
    [
        (MP2, "5.4.1", (0, 1), "MP2", "", -75.00228214),
        (PCM, "6.0.0", (0, 1), "HF", "", -74.9676848576),
        (DATA / "dvb_sp_un.out", "5.4.1", (1, 2), "DFT", "B3LYP", -382.0653088345),
    ],
)
def test_qchem_single_points(path, version, state, method, functional, total):
    raw = path.read_bytes()
    disk = AutoFileParser(path, capture_source_evidence=True)
    for job in (disk, AutoMemoryParser(raw), AutoMemoryParser(raw.decode())):
        assert job.source_format == "qchemout"
        assert len(job) == 1
        frame = job.calculation.results
        assert frame is job[0]
        assert frame.qm_software == job.qm_software == "Q-Chem"
        assert frame.qm_software_version == job.qm_software_version == version
        assert (frame.charge, frame.multiplicity) == state
        assert frame.atoms == disk[0].atoms
        np.testing.assert_equal(frame.coords.m_as("angstrom"), disk[0].coords.m_as("angstrom"))
        assert frame.functional == job.functional == functional
        assert frame.method == job.method == method
        assert frame.basis_set == job.basis_set == "STO-3G"
        assert frame.model_chemistry.method == (functional or method)
        assert frame.task_requests[0].task_type == "sp"
        assert frame.energies.total_energy.m_as("hartree") == pytest.approx(total, abs=1e-10)
        assert frame.status.scf_converged is frame.status.normal_terminated is True
        assert job.status == frame.status
        assert frame.wavefunction is None
    assert disk.detected_format_id == "qchemout"
    assert disk.artifact_sha256 == sha256(raw).hexdigest()
    assert disk[0].frame_role == "single_point"
    assert disk.source_segments[0].scf_status is disk.source_segments[0].termination_status is True


def test_mp2_reference_orbitals_and_populations():
    job = AutoFileParser(MP2, capture_source_evidence=True)
    frame = job[0]
    assert frame.atoms == [8, 1, 1]
    np.testing.assert_allclose(
        frame.coords.m_as("angstrom"),
        [[0, 0, 0.1191593746], [-0.7906491549, 0, -0.4766374983], [0.7906491549, 0, -0.4766374983]],
    )
    assert frame.coordinate_source == "observed"
    assert frame.model_chemistry.spin_treatment == "R"
    assert frame.energies.reference_energy.m_as("hartree") == pytest.approx(
        -74.9643287618, abs=1e-10
    )
    assert frame.energies.mp2_energy == frame.energies.total_energy
    assert frame.energies.observations[-1].source_label == "MP2 total energy"
    assert frame.energies.observations[-1].value == frame.energies.mp2_energy
    assert job.wall_time.m_as("second") == job.cpu_time.m_as("second") == 0.02
    assert job.cpu_time_source == "observed"
    mo = frame.molecular_orbitals
    assert mo.orbital_basis == "shared_spatial"
    assert mo.alpha_symmetries == ["A1", "A1", "B1", "A1", "B2", "A1", "B1"]
    assert mo.total_occupancies == [2, 2, 2, 2, 2, 0, 0]
    assert mo.HOMO_id == mo.beta_HOMO_id == 4
    assert mo.alpha_energies.m_as("hartree")[4] == -0.388
    assert not mo.coefficients
    assert frame.charge_spin_populations["mulliken_charges"].values == [
        -0.339215,
        0.169607,
        0.169607,
    ]
    np.testing.assert_allclose(frame.polarizability.dipole.m_as("debye"), [0, 0, -1.6735])


def test_open_shell_keeps_spin_channels_and_density_separate():
    frame = AutoFileParser(DATA / "dvb_sp_un.out")[0]
    assert frame.model_chemistry.spin_treatment == "U"
    mo = frame.molecular_orbitals
    assert mo.orbital_basis == "spin_resolved"
    assert mo.HOMO_id == 34 and mo.beta_HOMO_id == 33
    assert sum(mo.alpha_occupancies) == 35 and sum(mo.beta_occupancies) == 34
    assert mo.alpha_energies.m_as("hartree")[0] == -10.254
    assert mo.beta_energies.m_as("hartree")[0] == -10.251
    assert frame.total_spin.spin_square == 0.769528701
    pops = frame.charge_spin_populations
    assert pops["mulliken_spins"].values[0] == 0.213689
    assert sum(pops["mulliken_spins"].values) == pytest.approx(1.0, abs=1e-5)
    assert pops["hirshfeld_charges"].values[0] == 0.078165
    assert pops["cm5_charges"].values[0] == 0.067496
    assert all(len(item.values) == 20 for _, item in pops.population_items())


@pytest.mark.parametrize(
    "method,printed,total",
    [
        (
            "CCSD(T)",
            "MP2 energy = -75.00228210\n CCSD total energy = -75.01768352\n"
            " CCSD(T) correlation energy = -0.00007679\n CCSD(T) total energy = -75.01776030",
            -75.01776030,
        ),
        (
            "mp4",
            "EMP2 = -75.002378705\nEMP3 = -75.012879231\nEMP4SDQ = -75.016089019\nEMP4 = -75.016143404",
            -75.016143404,
        ),
        (
            "ri-mp2",
            "RI-MP2 total energy = -7.50022821D+01\n CCSD total energy = -75.01768352",
            -75.0022821,
        ),
        ("ccd", "MP2 energy = -75.00228210\n CCD total energy = -75.01737790", -75.01737790),
    ],
)
def test_requested_correlated_total(method, printed, total):
    text = (
        MP2.read_text()
        .partition("Components of the MP2")[0]
        .replace("method = mp2", "method " + method)
    )
    energies = AutoMemoryParser(text + printed + "\n")[0].energies
    assert energies.total_energy.m_as("hartree") == pytest.approx(total, abs=1e-10)
    assert energies.mp2_energy is not None and energies.reference_energy is not None
    if method == "CCSD(T)":
        assert energies.ccsd_t_energy == energies.total_energy
        assert energies.ccsd_energy.m_as("hartree") == -75.01768352
    assert not energies.observations


def test_optimization_retains_five_steps_and_signed_forces():
    path = DATA / "dvb_gopt.out"
    job = AutoFileParser(path, capture_source_evidence=True, release_file_content=False)
    assert len(job) == 5
    assert [f.frame_role for f in job] == [
        "initial",
        "intermediate",
        "intermediate",
        "intermediate",
        "terminal",
    ]
    assert "".join(f.frame_content for f in job).encode() == path.read_bytes()
    assert job[0].task_requests[0].task_type == "opt"
    np.testing.assert_allclose(
        [f.energies.total_energy.m_as("hartree") for f in job],
        [-382.3003620825, -382.3076865486, -382.3082546102, -382.3082947514, -382.30829551861552],
        atol=1e-11,
        rtol=0,
    )
    assert all(f.status.scf_converged and f.forces.shape == (20, 3) for f in job)
    assert all(f.status.normal_terminated is None for f in job.frames[:-1])
    assert job[-1].status.normal_terminated is True
    assert job[0].force_source_field == "Gradient of SCF Energy"
    np.testing.assert_allclose(job[0].forces.m_as("hartree/bohr")[0], [0.0505528, 0.0086123, 0])
    np.testing.assert_allclose(job[-1].coords.m_as("angstrom")[0], [1.4151037309, 0.2406820315, 0])
    first = job[0].geometry_optimization_status
    assert first.energy_change is None
    assert first.max_force.m_as("hartree/bohr") == 0.041660
    assert first.max_displacement_threshold.m_as("bohr") == 0.0012
    assert [f.is_optimized for f in job] == [False] * 4 + [True]
    assert job.geometry_optimization_status.energy_change_converged
    last = AutoMemoryParser(path.read_bytes(), only_last_frame=True, capture_source_evidence=True)
    assert len(last) == 1 and last.calculation.stages[0].frame_count == 5
    assert last.source_segments[0].captured_frame_indices == [4]
    assert last[0].energies.total_energy == job[-1].energies.total_energy
    assert last[0].functional == "B3LYP"


def test_harmonic_spectrum_and_thermal_corrections():
    job = AutoFileParser(DATA / "water_ir.out")
    frame = job[0]
    assert frame.task_requests[0].task_type == "freq"
    modes = frame.vibrations
    assert modes.source_program == "Q-Chem"
    assert modes.source_mode_indices == [1, 2, 3]
    assert modes.axis_order == ("mode", "atom", "cartesian")
    np.testing.assert_allclose(modes.frequencies.m_as("1/cm"), [1860.10, 3939.13, 4272.66])
    np.testing.assert_allclose(modes.reduced_masses.m_as("amu"), [1.0823, 1.0455, 1.0833])
    np.testing.assert_allclose(
        modes.force_constants.m_as("mdyne/angstrom"), [2.2064, 9.5583, 11.6524]
    )
    np.testing.assert_allclose(modes.IR_intensities.m_as("km/mol"), [5.911, 61.120, 36.761])
    np.testing.assert_allclose(modes.vibration_modes[2].m_as("angstrom")[1], [0.563, 0, 0.424])
    assert len(modes.raman_activities) == 0
    assert job.temperature.m_as("K") == 298.15 and frame.pressure.m_as("atm") == 1
    np.testing.assert_allclose(frame.atomic_masses.m_as("amu"), [15.99491, 1.00783, 1.00783])
    thermal = frame.thermal_informations
    assert thermal.ZPVE.m_as("kcal/mol") == 14.398
    assert thermal.TCH.m_as("kcal/mol") == 16.769
    assert thermal.S.m_as("cal/mol/K") == 45.245
    assert thermal.H_T is None and thermal.G_T is None
    assert thermal.rotational_symmetry_number == 2


def test_raman_excludes_displaced_calculations():
    source = (DATA / "dvb_raman.out").read_text()
    job = AutoMemoryParser(source)
    assert len(job) == 1
    frame = job[0]
    assert frame.energies.total_energy.m_as("hartree") == -382.3003620945
    modes = frame.vibrations
    assert len(modes) == len(modes.vibration_modes) == 54
    assert modes.num_imaginary == 2
    assert modes.frequencies.m_as("1/cm")[0] == -106.88
    assert modes.raman_activities.m_as("angstrom**4/amu")[0] == 2.048
    assert modes.raman_depolarization_ratios.magnitude[0] == 0.750
    partial = source.replace("Raman Intens:", "Unavailable:", 1)
    assert len(AutoMemoryParser(partial)[0].vibrations.raman_activities) == 0


def test_qchem_checkpoint_is_a_wavefunction_snapshot(monkeypatch):
    from molop.io.base_models.FileParser import BaseFileParserDisk

    # Distinguishing records follow the matrix, beyond this probe window.
    monkeypatch.setattr(BaseFileParserDisk, "probe_bytes", 2000)
    assert CHECKPOINT.read_text().index("Pure Switching") > 2000
    disk = AutoFileParser(CHECKPOINT)
    for job in (
        disk,
        AutoMemoryParser(CHECKPOINT.read_text()),
        AutoMemoryParser(CHECKPOINT.read_bytes()),
    ):
        frame = job[0]
        assert job.source_format == "qchemfchk"
        assert job.qm_software == frame.qm_software == "Q-Chem"
        assert job.qm_software_version == frame.method == ""
        assert frame.model_chemistry.spin_treatment == "R"
        assert frame.model_chemistry.method is None
        assert frame.energies is None and frame.status is None
        np.testing.assert_allclose(
            frame.polarizability.dipole.m_as("debye"), [1.37915160, 0, 1.03929179], atol=1e-8
        )
        assert frame.atoms == [8, 1, 1]
        assert frame.coords.m_as("angstrom")[1, 2] == pytest.approx(0.99)
        wf = frame.wavefunction
        assert wf.source_format == "qchemfchk"
        assert wf.basis.n_functions == wf.n_functions == wf.n_orbitals == 7
        assert wf.basis.n_shells == 4
        assert wf.electron_count == 10
        assert wf.coefficients.shape == (7, 7)
        np.testing.assert_allclose(
            wf.coefficients @ wf.overlap_matrix @ wf.coefficients.T, np.eye(7), atol=3e-9, rtol=0
        )
        occupied = wf.coefficients[:5]
        np.testing.assert_allclose(
            2 * occupied.T @ occupied, wf.density_matrices["Total SCF Density"], atol=7e-9, rtol=0
        )
        np.testing.assert_allclose(frame.molecular_orbitals.coefficients, wf.coefficients)
    assert disk.detected_format_id == "qchemfchk"


def test_checkpoint_is_shared_with_the_last_matching_log_frame(tmp_path):
    log = tmp_path / "example.log"
    log.write_text(MP2.read_text() + "\n" + PCM.read_text())
    companion = copyfile(CHECKPOINT, log.with_suffix(".fch"))
    job = AutoFileParser(log, sidecars=True, capture_source_evidence=True)
    view = job.calculation
    assert len(job) == len(view.stages) == 2
    assert not job[0].sidecar_sources and job[0].wavefunction is None
    assert view.results is job[-1]
    last = view.results
    assert job.source_format == "qchemout"
    assert last.qm_software == "Q-Chem" and last.method == "HF"
    assert last.model_chemistry.solvation_model == "C-PCM"
    assert last.solvent.solvent_epsilon == 2.3741
    assert last.energies.total_energy.m_as("hartree") == -74.9676848576
    assert last.wavefunction.coefficients.shape == (7, 7)
    (source,) = view.sources_for("wavefunction.coefficients")
    assert source.kind == "qchemfchk" and source.path == str(companion)
    assert source.sha256 == sha256(companion.read_bytes()).hexdigest()
    assert {
        "atoms",
        "coords",
        "multiplicity",
        "charge",
        "model_chemistry.basis_set",
        "molecular_orbitals.alpha_energies",
    } <= set(source.checked_fields)
    assert [s.kind for s in view.sources_for("energies")] == ["qchemout"]
    assert view.sources_for("wavefunction", frame=0) == ()
    assert (
        AutoFileParser(log, sidecars=companion, only_last_frame=True)[0].wavefunction.n_functions
        == 7
    )
    assert AutoFileParser(log, sidecars=True, only_extract_structure=True)[-1].wavefunction is None
    assert job.wall_time.m_as("second") == pytest.approx(1.24)


@pytest.mark.parametrize(
    "before,after,message",
    [
        ("1.87082886E+00", "2.87082886E+00", "coordinates"),
        (
            "           8           1           1",
            "           1           8           1",
            "atom count or order",
        ),
        ("STO-3G", "6-31G", "basis_set"),
        (
            "Charge                                     I                0",
            "Charge                                     I                2",
            "charge",
        ),
        ("SP        R", "SP        U", "spin_treatment"),
        ("-2.02354562E+01", "-2.03354562E+01", "orbital energies"),
    ],
)
def test_inconsistent_checkpoint_is_rejected(tmp_path, before, after, message):
    companion = tmp_path / "changed.fchk"
    text = CHECKPOINT.read_text()
    assert before in text
    companion.write_text(text.replace(before, after, 1))
    with pytest.raises(ParseError, match=message):
        AutoFileParser(PCM, sidecars=companion)


def test_producer_detection_survives_a_long_prefix_and_preserves_uncertainty(tmp_path):
    gaussian = FILES / "g16fchk" / "water_raman_hf_sto3g.fchk"
    assert AutoFileParser(gaussian).qm_software == "Gaussian"
    text = CHECKPOINT.read_text()
    path = tmp_path / "probe.fck"
    path.write_text(text.replace("Pure Switching", "\n" * 25_000 + "Pure Switching"))
    assert AutoFileParser(path).source_format == "qchemfchk"
    path.write_text(text.partition("Pure Switching")[0])
    for source in (AutoFileParser(path), AutoMemoryParser(path.read_text())):
        assert source.qm_software == source[0].qm_software == ""
        assert source[0].method == "" and source[0].model_chemistry.spin_treatment == "R"
        assert source[0].wavefunction.coefficients.shape == (7, 7)
    with pytest.raises(ParseError, match="Q-Chem"):
        AutoFileParser(PCM, sidecars=gaussian)


@pytest.mark.parametrize("fmt", ["molden", "wfn"])
def test_qchem_checkpoint_reuses_standard_writers(fmt):
    frame = AutoFileParser(PCM, sidecars=True)[0]
    restored = AutoMemoryParser(frame.format_transform(fmt))[0]
    assert restored.atoms == frame.atoms
    np.testing.assert_allclose(
        restored.coords.m_as("angstrom"), frame.coords.m_as("angstrom"), atol=1e-6
    )
    assert restored.wavefunction.electron_count == 10
    np.testing.assert_allclose(
        restored.wavefunction.energies.m_as("hartree"),
        frame.wavefunction.energies.m_as("hartree"),
        atol=1e-6,
    )


@pytest.mark.parametrize("data", [MP2, PCM, CHECKPOINT, DATA / "water_ir.out"])
def test_structure_only_does_not_claim_result_fields(data):
    job = AutoFileParser(
        data,
        only_extract_structure=True,
        total_charge=1,
        total_multiplicity=2,
        capture_source_evidence=True,
        sidecars=True,
    )
    frame = job[0]
    assert job.charge == frame.charge == 1 and job.multiplicity == frame.multiplicity == 2
    assert frame.atoms == [8, 1, 1]
    assert frame.energies is frame.molecular_orbitals is frame.wavefunction is None
    assert frame.vibrations is frame.thermal_informations is frame.status is None
    assert not frame.sidecar_sources


@pytest.mark.parametrize(
    "ending,scf,normal",
    [
        ("Convergence criterion met\n", True, None),
        ("Convergence criterion met\nQ-Chem fatal error occurred in module X\n", True, False),
        ("SCF failed to converge\nQ-Chem fatal error occurred in module X\n", False, False),
        ("SCF failed to converge\n", False, None),
        ("", None, None),
    ],
)
def test_scf_and_termination_are_independent(ending, scf, normal):
    source = MP2.read_text().partition("Convergence criterion met")[0] + ending
    job = AutoMemoryParser(source, capture_source_evidence=True)
    assert job[0].status == job.status
    assert job[0].energies is None
    (segment,) = job.source_segments
    assert job.status.scf_converged is segment.scf_status is scf
    assert job.status.normal_terminated is segment.termination_status is normal


@pytest.mark.parametrize("last_only", [True, False])
def test_trailing_incomplete_job_blocks_companion_and_final_result(tmp_path, last_only):
    log = copyfile(PCM, tmp_path / "water.out")
    copyfile(CHECKPOINT, log.with_suffix(".fchk"))
    trailer = "\nRunning Job 2 of 2 water.in\nWelcome to Q-Chem\nQ-Chem fatal error occurred\n"
    log.write_text(log.read_text() + trailer)
    job = AutoFileParser(
        log, only_last_frame=last_only, sidecars=True, capture_source_evidence=True
    )
    view = job.calculation
    assert [s.frame_count for s in view.stages] == [1, 0]
    assert view.stages[0].results is job[0] and job[0].status.normal_terminated
    assert view.results is None and len(view.sources) == 1
    assert job.status.normal_terminated is False and job.status.scf_converged is None
    assert job.wall_time is None and job[0].wavefunction is None


def test_molecule_read_keeps_charge_and_spin_for_last_only():
    first = (DATA / "dvb_sp_un.out").read_text()
    header, _, body = first.partition("$molecule")
    second = header + "$molecule\nread\n$end\n" + body.partition("$end")[2]
    source = (first + "\n" + second).replace("\n", "\r\n").encode()
    result = AutoMemoryParser(source, only_last_frame=True, capture_source_evidence=True)
    assert len(result) == 1 and result[0].charge == 1 and result[0].multiplicity == 2
    assert result[0].source_span.end_byte == len(source)
    assert result.source_segments[0].segment_index == 1
    assert result[0].model_chemistry.spin_treatment == "U"


@pytest.mark.parametrize(
    "line", ["-1.2 1", "1_0 2", "-1 2.1", "0,,1", "0 1e3", "NaN 1", "readable"]
)
def test_qchem_echo_requires_a_complete_state_record(line):
    source = MP2.read_text().replace("$molecule\n 0 1", f"$molecule\n {line}")
    with pytest.raises(ParseError, match="charge and multiplicity"):
        AutoMemoryParser(source, parser_detection="qchemout")


def test_qchem_state_comments_and_external_read_are_job_local():
    source = MP2.read_text().replace("$molecule\n 0 1", "$molecule\n # molecule\n -1, 02 ! ion")
    second = source.replace("-1, 02 ! ion", "READ other.xyz")
    job = AutoMemoryParser(source + "\n" + second)
    assert [(frame.charge, frame.multiplicity) for frame in job] == [(-1, 2), (0, 1)]
    last = AutoMemoryParser(source + "\n" + second, only_last_frame=True)[0]
    assert (last.charge, last.multiplicity) == (0, 1)


@pytest.mark.parametrize("jobs", [1, 2])
def test_same_suffixes_and_grouped_calculations(tmp_path, jobs):
    paths = [
        copyfile(FILES / "wavefunction/ion.log", tmp_path / "gaussian.log"),
        copyfile(FILES / "wavefunction/ion.out", tmp_path / "orca.out"),
        copyfile(FILES / "xtbaux/optimized/stdout.out", tmp_path / "xtb.out"),
        copyfile(MP2, tmp_path / "water.log"),
        copyfile(PCM, tmp_path / "pcm.out"),
        copyfile(CHECKPOINT, tmp_path / "pcm.fchk"),
    ]
    report = AutoParser(paths, n_jobs=jobs, sidecars=True, return_report=True)
    assert not report.failures
    batch = report.batch
    assert len(batch) == 6 and len(batch.calculations) == 5
    assert [batch[p].source_format for p in paths] == [
        "g16log",
        "orcaout",
        "xtbout",
        "qchemout",
        "qchemout",
        "qchemfchk",
    ]
    assert batch[paths[3]].calculation.results.energies.total_energy.m_as("hartree") == -75.00228214
    assert [s.kind for s in batch[paths[4]].calculation.sources] == ["qchemout", "qchemfchk"]


_MINIMAL = """Welcome to Q-Chem
Q-Chem 6.1.0 for Linux
$REM
 JOB_TYPE force
 EXCHANGE hf
 BASIS STO-3G
$END
$MOLECULE
0, 1
H 0 0 0
H 0 0 1.4
$END
Standard Nuclear Orientation (Bohr)
 I Atom X Y Z
 ---------------------------
 1 H 0.0 0.0 0.0
 2 H 0.0 0.0 1.4D+00
 ---------------------------
 There are 1 alpha and 1 beta electrons
 There are 2 shells and 2 basis functions
 A restricted SCF calculation will be
 Convergence criterion met
 Final Alpha MO Eigenvalues
   1 2
 1 -0.50003 0.40004
 Final Alpha MO Coefficients
   1 2
 1 0.6 -0.8
 2 0.8  0.6
 Final Alpha Density Matrix
   1 2
 1 0.36 0.48
 2 0.48 0.64
 SCF   energy in the final basis set = -1.0
 Total energy in the final basis set = -1.0
 Orbital Energies (a.u.)
 Alpha MOs
 -- Occupied --
 -0.500
 -- Virtual --
 0.400
 ---------------------------
 Gradient of SCF Energy
   1 2
 1 0.01 -0.01
 2 0.0 0.0
 3 0.0 0.0
 Thank you very much for using Q-Chem.
"""


@pytest.mark.parametrize("unrestricted", [True, False])
def test_printed_orbital_matrices_use_mo_rows(unrestricted):
    text = _MINIMAL
    if unrestricted:
        text = text.replace("A restricted", "An unrestricted")
        text = text.replace(
            " SCF   energy",
            """ Final Beta MO Coefficients
   1 2
 1 0.8 0.6
 2 -0.6 0.8
 SCF   energy""",
        )
        text = text.replace(
            " 0.400\n", " 0.400\n Beta MOs\n -- Occupied --\n -0.480\n -- Virtual --\n 0.410\n"
        )
    frame = AutoMemoryParser(text)[0]
    assert frame.task_requests[0].task_type == "gradient"
    assert frame.coords.m_as("bohr")[1, 2] == pytest.approx(1.4)
    assert frame.forces.m_as("hartree/bohr")[0, 0] == -0.01
    wf = frame.wavefunction
    assert wf.source_format == "qchemout" and wf.basis is None
    assert wf.spin_resolved is unrestricted
    np.testing.assert_equal(wf.coefficients[:2], [[0.6, 0.8], [-0.8, 0.6]])
    assert wf.energies.m_as("hartree")[0] == -0.50003
    np.testing.assert_equal(
        wf.density_matrices["Final Alpha Density Matrix"], [[0.36, 0.48], [0.48, 0.64]]
    )
    if unrestricted:
        assert wf.spins == ["alpha", "alpha", "beta", "beta"]
        np.testing.assert_equal(wf.coefficients[2], [0.8, -0.6])
        np.testing.assert_equal(wf.occupations, [1, 0, 1, 0])
    else:
        assert wf.spins == ["alpha_beta", "alpha_beta"]
        np.testing.assert_equal(wf.occupations, [2, 0])
    incomplete = AutoMemoryParser(text.replace(" 2 0.8  0.6", ""))[0]
    assert incomplete.molecular_orbitals.HOMO_id == 0 and incomplete.wavefunction is None


def test_hessian_requires_a_complete_consistent_matrix():
    header = "Hessian of the SCF Energy\n"
    matrix = "1 2 3 4 5 6\n" + "".join(
        f"{i + 1} " + " ".join(map(str, row)) + "\n" for i, row in enumerate(np.eye(6))
    )
    frame = AutoMemoryParser(_MINIMAL + header + matrix)[0]
    np.testing.assert_allclose(frame.hessian.m_as("hartree/bohr**2"), np.eye(6))
    assert frame.hessian_axis_order == ("atom_cartesian", "atom_cartesian")
    assert AutoMemoryParser(_MINIMAL + header + matrix[:-10])[0].hessian is None


def test_only_a_complete_geometry_can_be_used():
    with pytest.raises(ParseError, match="atom order"):
        AutoMemoryParser(_MINIMAL.replace(" 2 H 0.0", " 3 H 0.0"))
    with pytest.raises(ParseError, match="Incomplete"):
        AutoMemoryParser(_MINIMAL.partition(" 2 H 0.0")[0])


def test_libopt3_counts_evaluations_and_keeps_the_summary(tmp_path):
    header, marker, rest = _MINIMAL.partition("Standard Nuclear Orientation")
    header = header.replace("force", "opt").replace("EXCHANGE hf", "METHOD wB97XD")
    table = marker + rest.partition(" There are")[0]
    setup = table.replace("1.4D+00", "1.5")
    energy = " Convergence criterion met\n SCF   energy = -1.1001\n Total energy = -1.1001\n"
    text = header + setup + " STARTING GEOMETRY OPTIMIZER USING LIBOPT3\n" + table + energy
    for step in range(1, 4):
        structure = table.replace("1.4D+00", f"1.4{step}")
        text += structure + energy.replace("1001", f"100{step + 1}")
        text += f" Gradient 3.62e-06 3.00e-04 {str(step == 3).lower()}\n"
    text += " Final energy is -1.10040003\n **  OPTIMIZATION CONVERGED  **\n"
    text += structure + " Thank you very much for using Q-Chem.\n"
    path = tmp_path / "opt.out"
    raw = text.replace("\n", "\r\n").encode()
    path.write_bytes(raw)
    job = AutoFileParser(path, capture_source_evidence=True, release_file_content=False)
    assert len(job) == 4
    assert job[-1].functional == "WB97XD"
    assert "".join(frame.frame_content for frame in job).encode() == raw
    for frame in job:
        span = frame.source_span
        assert frame.frame_content.encode() == raw[span.start_byte : span.end_byte]
    np.testing.assert_allclose([f.coords.m_as("bohr")[1, 2] for f in job], [1.4, 1.41, 1.42, 1.43])
    np.testing.assert_allclose(
        [f.energies.total_energy.m_as("hartree") for f in job],
        [-1.1001, -1.1002, -1.1003, -1.10040003],
        rtol=0,
        atol=1e-10,
    )
    assert job[1].geometry_optimization_status.source_converged["max_force"] is False
    assert job[-1].geometry_optimization_status.source_converged["max_force"] is True
    assert job.status.scf_converged and job.status.normal_terminated
    assert job[-1].is_optimized
    last = AutoMemoryParser(raw, only_last_frame=True, capture_source_evidence=True)
    assert len(last) == 1 and last.calculation.stages[0].frame_count == 4
    assert last[0].energies == job[-1].energies
    assert last.status == job.status


def test_pcm_total_replaces_the_uncorrected_gradient():
    base = _MINIMAL.partition(" Thank you")[0]
    table = (
        "-- total gradient after adding PCM contribution --\n"
        "--------------\nAtom X Y Z\n--------------\n"
        "1 0.001325 -0.002150 -0.006260\n2 -0.001325 0.002150 0.006260\n"
    )
    frame = AutoMemoryParser(base + table, capture_source_evidence=True)[0]
    assert "PCM" in frame.force_source_field
    np.testing.assert_allclose(frame.forces.m_as("hartree/bohr")[0], [-0.001325, 0.00215, 0.00626])
    assert AutoMemoryParser(base + table.partition("2 -0.001325")[0])[0].forces is None


def test_scaled_mp2_and_rounded_scf_summary():
    text = (
        _MINIMAL.partition(" SCF   energy")[0].replace("EXCHANGE hf", "CORRELATION mosmp2")
        + """\
 SCF   energy in the final basis set = -1.0000001234
 Total energy in the final basis set = -1.0000001234
 SCF energy = -1.00000012
 Total MOS-MP2 correlation energy = -0.0020000000
 Total MOS-MP2 energy = -1.0020001234
 Total energy = -1.0 a.u.  Excitation energy = 1.8965 eV.
 Total energy = 123.0 kcal/mol
 Full Analytical Gradient of MP2 Energy (in au.)
 1 2
 1 0.002 -0.002
 2 0.003 -0.003
 3 -0.004 0.004
"""
    )
    frame = AutoMemoryParser(text, capture_source_evidence=True)[0]
    assert frame.energies.total_energy.m_as("hartree") == -1.0020001234
    assert frame.energies.reference_energy.m_as("hartree") == -1.0000001234
    assert [o.method for o in frame.energies.observations] == ["SCF", "SCF", "SCF", "MOSMP2"]
    np.testing.assert_allclose(frame.forces.m_as("hartree/bohr")[0], [-0.002, -0.003, 0.004])


def test_finite_difference_hessian_reproduces_projected_frequencies():
    path = DATA / "HSO2F_TS.out"
    job = AutoFileParser(path, capture_source_evidence=True)
    (frame,) = job
    assert [o.value.m_as("hartree") for o in frame.energies.observations] == [
        -648.7011395848,
        -648.6994515966,
    ]
    hessian = frame.hessian.m_as("hartree/bohr**2")
    assert hessian.shape == (15, 15)
    np.testing.assert_array_equal(hessian, hessian.T)
    assert (hessian[0, 0], hessian[-1, -1]) == (0.6554304, 0.0396358)
    assert frame.hessian_atom_order == frame.hessian_orientation == "source"
    # Remove mass-weighted rigid translations and rotations. Off-stationary
    # structures cannot be checked just by dropping the six smallest eigenvalues.
    masses = np.repeat(frame.atomic_masses.m_as("amu"), 3)
    xyz = frame.coords.m_as("bohr")
    xyz = xyz - np.average(xyz, axis=0, weights=masses[::3])
    translations = np.tile(np.eye(3), len(xyz))
    rotations = np.cross(xyz[None, :, :], np.eye(3)[:, None, :]).reshape(3, -1)
    rigid = np.vstack([translations, rotations]) * np.sqrt(masses)
    modes = np.linalg.qr(rigid.T, mode="complete")[0][:, 6:]
    weighted = hessian / np.sqrt(np.outer(masses, masses))
    eig = np.linalg.eigvalsh(modes.T @ weighted @ modes)
    unit = (1 * atom_ureg.hartree / atom_ureg.bohr**2 / atom_ureg.amu) ** 0.5
    scale = (unit / (2 * np.pi * atom_ureg.speed_of_light)).m_as("1/cm")
    frequencies = np.sign(eig) * np.sqrt(abs(eig)) * scale
    np.testing.assert_allclose(
        frequencies, frame.vibrations.frequencies.m_as("1/cm"), rtol=0, atol=0.01
    )
    assert frame.thermal_informations.entropy_model == "RRHO"
    assert frame.thermal_informations.TCH.m_as("kcal/mol") == 12.933
    assert frame.thermal_informations.S.m_as("cal/mol/K") == 69.607
    assert not frame.thermal_variants
    crlf = AutoMemoryParser(
        path.read_text(encoding="utf-8").replace("\n", "\r\n").encode(), only_last_frame=True
    )
    np.testing.assert_array_equal(crlf[0].hessian.magnitude, hessian)


def test_incomplete_finite_difference_runs_keep_only_reference_data():
    log = (DATA / "HSO2F_TS.out").read_text()
    incomplete = log.partition("Finishing finite difference")[0]
    for source in (
        incomplete,
        log.replace("0.6554304", "*********"),
        log.replace("0.6554304", "1D999"),
    ):
        (frame,) = AutoMemoryParser(source)
        assert frame.hessian is None
        assert frame.energies.total_energy.magnitude == -648.6994515966
    assert AutoMemoryParser(log, only_extract_structure=True)[0].hessian is None


def test_rrho_and_qrrho_results_are_distinct_at_each_temperature():
    # Different totals expose overwrites even when low-frequency corrections
    # would round to zero at the printed precision.
    table = """
 STANDARD THERMODYNAMIC QUANTITIES AT   298.15 K  AND     1.00 ATM
   Translational Enthalpy:        0.889 kcal/mol
   Rotational Enthalpy:           0.889 kcal/mol
   Vibrational Enthalpy:         13.520 kcal/mol
   Translational Entropy:        34.608  cal/mol.K
   Rotational Entropy:           11.849  cal/mol.K
   Vibrational Entropy:           0.008  cal/mol.K
   Total Enthalpy:               15.890 kcal/mol
   Total Entropy:                46.465  cal/mol.K
   Quasi-RRHO corrections using alpha = 4, and omega = 100 cm^-1
   QRRHO-Vib. Enthalpy:          13.519 kcal/mol
   QRRHO-Vib. Entropy:            0.007  cal/mol.K
   QRRHO-Total Enthalpy:         15.889 kcal/mol
   QRRHO-Total Entropy:          46.464  cal/mol.K
"""
    header = _MINIMAL.partition(" Thank you")[0].replace("JOB_TYPE force", "JOB_TYPE freq")
    (frame,) = AutoMemoryParser(header + table + table.replace("298.15", "310.00"))
    rrho = frame.thermal_informations
    assert rrho.entropy_model == "RRHO" and rrho.temperature.m_as("K") == 298.15
    assert rrho.S.m_as("cal/mol/K") == 46.465 and rrho.TCH.m_as("kcal/mol") == 15.89
    assert rrho.rotational_entropy.m_as("cal/mol/K") == 11.849
    assert rrho.vibrational_enthalpy.m_as("kcal/mol") == 13.52
    qrrho, warmer, corrected = frame.thermal_variants
    assert qrrho.entropy_model == corrected.entropy_model == "QRRHO"
    assert warmer.entropy_model == "RRHO" and warmer.temperature.m_as("K") == 310
    assert corrected.temperature == warmer.temperature
    assert qrrho.rotor_reference_frequency.m_as("1/cm") == 100
    assert qrrho.rotor_damping_exponent == 4
    assert qrrho.S.m_as("cal/mol/K") == 46.464 and qrrho.TCH.m_as("kcal/mol") == 15.889
    assert qrrho.vibrational_entropy.m_as("cal/mol/K") == 0.007
    assert (
        qrrho.to_property_bundle().scalar_properties["vibrational_enthalpy"].m_as("kcal/mol")
        == 13.519
    )
    assert qrrho.H_T is rrho.H_T is qrrho.G_T is rrho.G_T is None
    partial = AutoMemoryParser(header + table.partition("QRRHO-Total Entropy")[0])[0]
    assert partial.thermal_variants[0].S is None
    assert partial.thermal_informations.S == rrho.S


_GENERAL_BASIS = """
 Basis set in general basis input format:
 -----------------------
 $basis
 H  0
 S  1 1.0
 1.2  1.0
 ****
 H  0
 S  1 1.0
 1.2  1.0
 ****
 $end
"""

_PRINT_ORBITALS = """
 RESTRICTED (RHF) MOLECULAR ORBITAL COEFFICIENTS
                 1
 eigenvalues:   -0.500
    1 H 1 s     0.60000
    2 H 2 s     0.80000
"""


@pytest.mark.parametrize("fmt", ["molden", "wfn"])
def test_restricted_print_orbitals_retains_atom_order_and_writes_only_observed_mos(fmt):
    source = _MINIMAL.split(" Final Alpha MO Eigenvalues")[0] + _GENERAL_BASIS
    source += " Orbital Energies" + _MINIMAL.split(" Orbital Energies")[1].split(" Gradient")[0]
    frame = AutoMemoryParser(source + _PRINT_ORBITALS)[0]
    wf = frame.wavefunction
    assert wf.basis.n_functions == 2 and wf.ao_center_indices == [0, 1]
    assert wf.n_orbitals == 1 and wf.electron_count == 2
    assert wf.source_indices == [1] and wf.spins == ["alpha_beta"]
    assert frame.molecular_orbitals.coefficients[1] is None
    np.testing.assert_equal(frame.molecular_orbitals.coefficients[0], [0.6, 0.8])
    restored = AutoMemoryParser(frame.format_transform(fmt))[0]
    assert restored.wavefunction.n_orbitals == 1 and restored.wavefunction.electron_count == 2
    unknown_basis = AutoMemoryParser(source.replace("S  1 1.0", "D  1 1.0") + _PRINT_ORBITALS)[0]
    assert unknown_basis.wavefunction.basis is None
    assert unknown_basis.wavefunction.n_orbitals == 1


def test_two_orbital_printouts_require_matching_vectors_to_transfer_ao_labels():
    log = _MINIMAL.partition(" Thank you")[0] + _GENERAL_BASIS
    sign_changed = _PRINT_ORBITALS.replace("0.60000", "-0.60000").replace("0.80000", "-0.80000")
    wf = AutoMemoryParser(log + sign_changed)[0].wavefunction
    assert wf.basis.n_functions == 2 and wf.ao_center_indices == [0, 1]
    assert wf.n_orbitals == 2
    np.testing.assert_equal(wf.coefficients[0], [0.6, 0.8])
    assert wf.energies[0].m_as("hartree") == -0.50003
    mismatched = AutoMemoryParser(log + _PRINT_ORBITALS.replace("0.60000", "0.35000"))[0]
    assert not mismatched.wavefunction.ao_labels and mismatched.wavefunction.basis is None
    assert mismatched.wavefunction.n_orbitals == 2


def test_sm12_populations_are_from_the_final_converged_iteration():
    table = """ Charges (in A.U.) from CM5PAC (Nov. 11, 2011)
 -----------------------------------------------
 Center     Atomic      CM5         Hirshfeld
 Number     Number      Charge      Charge
 -----------------------------------------------
    1          1       -0.054154   -0.023486
    2          1        0.054154    0.023486
 -----------------------------------------------
"""
    before = _MINIMAL.split(" Convergence criterion met")[0] + table.replace("0.054154", "0.051111")
    end = " 6   -1.1234 6.19e-06 Convergence criterion met\n"
    frame = AutoMemoryParser(before + table + end)[0]
    assert frame.charge_spin_populations["cm5_charges"].values == [-0.054154, 0.054154]
    assert frame.charge_spin_populations["hirshfeld_charges"].values == [-0.023486, 0.023486]
    assert AutoMemoryParser(before + table)[0].charge_spin_populations is None
    for change in ["1  8   1.0 2.0", "1  1  1.0 ***", "1 1 0.1 1e555", "2 1 0.1 0.2"]:
        malformed = table.replace("1          1       -0.054154   -0.023486", change)
        assert AutoMemoryParser(before + malformed + end)[0].charge_spin_populations is None


def test_initial_setup_geometry_precedes_the_first_scf():
    header, orientation = _MINIMAL.split("Standard Nuclear Orientation", 1)
    setup = "Standard Nuclear Orientation" + orientation.split(" A restricted SCF")[0]
    job = AutoMemoryParser(
        header + setup + "Starting FSM Calculation\nStandard Nuclear Orientation" + orientation
    )
    assert len(job) == 2 and job[0].energies is None
    assert job.model_chemistry.spin_treatment == "R"
    assert job[1].molecular_orbitals.orbital_basis == "shared_spatial"
    assert job[1].molecular_orbitals.total_occupancies == [2.0, 0.0]


def test_qchem_frame_phases_skip_unrequested_or_absent_tables(monkeypatch):
    from molop.io.logic.qchem.output.frame_parsers import QChemFileFrameParser as parser

    def unexpected(*args, **kwargs):
        pytest.fail("attempted to read an absent property table")

    for decoder in ("thermochemistry", "vibrations", "electronic_states", "optimization"):
        monkeypatch.setattr(parser, decoder, unexpected)
    assert AutoMemoryParser(_MINIMAL)[0].energies.total_energy.m_as("hartree") == -1
    monkeypatch.setattr(parser.QChemSections, "locate", unexpected)
    monkeypatch.setattr(parser, "job_status", unexpected)
    assert AutoMemoryParser(_MINIMAL, only_extract_structure=True)[0].atoms == [1, 1]
    assert AutoMemoryParser(CHECKPOINT.read_bytes())[0].wavefunction is not None


@pytest.mark.parametrize(
    "text,scf,normal",
    [
        ("SCF failed\nConvergence criterion met\nQ-Chem terminated abnormally", True, False),
        (
            "SCF converged\nConvergence criterion not met\nThank you very much for using Q-Chem",
            False,
            True,
        ),
        (
            "Convergence criterion met\nSCF did not converge\nfatal error occurred in Q-Chem",
            False,
            False,
        ),
        ("SCF not converged\nSCF converged\n", True, None),
    ],
)
def test_status_uses_the_last_scf_and_termination_markers_independently(text, scf, normal):
    job = AutoMemoryParser(_MINIMAL.partition(" Convergence criterion met")[0] + text)
    assert job.status == job[0].status
    assert job.status.scf_converged is scf
    assert job.status.normal_terminated is normal


def test_qchem_orientation_blanks_do_not_truncate_atoms_or_reassign_results():
    padded = _MINIMAL.replace(" 2 H 0.0", "  \n 2 H 0.0")
    frame = AutoMemoryParser(padded)[0]
    assert frame.atoms == [1, 1]
    np.testing.assert_allclose(frame.coords.m_as("bohr")[:, 2], [0, 1.4])
    assert frame.forces.shape == (2, 3)
    with pytest.raises(ParseError, match="Incomplete"):
        AutoMemoryParser(padded.partition(" 2 H 0.0")[0])


def test_qchem_nonfinite_convergence_values_are_unavailable():
    source = _MINIMAL + "\n Gradient 1e999 0.01 NO\n Displacement 0.02 1e999 YES\n"
    metrics = AutoMemoryParser(source)[0].geometry_optimization_status
    assert metrics.max_force is None
    assert metrics.max_displacement_threshold is None
    assert metrics.max_force_threshold.m == pytest.approx(0.01)
    assert metrics.max_displacement is not None


def test_qchem_overflowed_timing_is_omitted_independently():
    source = _MINIMAL + "\n Total job time: 1e999s(wall), 2.0s(cpu)\n"
    job = AutoMemoryParser(source)
    assert job[0].wall_time is job.wall_time is None
    assert job[0].cpu_time.m_as("second") == pytest.approx(2)
