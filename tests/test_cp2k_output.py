"""Quickstep output, energy-only evaluations and optional position trajectories."""

from hashlib import sha256
from pathlib import Path

import numpy as np
import pytest

from molop import AutoFileParser, AutoMemoryParser, AutoParser
from molop.io.codec_exceptions import ParseError


ROOT = Path(__file__).parent / "test_files" / "cp2kout"
WATER = ROOT / "water.out"
GEO = ROOT / "geo.out"
TRAJECTORY = ROOT / "geo-pos-1.xyz"


def test_cp2k_quickstep_energy_and_forces():
    raw = WATER.read_bytes()
    for job in (
        AutoFileParser(WATER, capture_source_evidence=True),
        AutoMemoryParser(raw, capture_source_evidence=True),
    ):
        assert job.source_format == "cp2kout"
        assert len(job) == 1
        frame = job.calculation.results
        assert job.qm_software == frame.qm_software == "CP2K"
        assert job.qm_software_version == frame.qm_software_version == "9.1"
        assert (job.project_name, frame.run_type) == ("water", "ENERGY_FORCE")
        assert frame.task_requests[0].task_type == "gradient"
        assert frame.method == "DFT" and frame.functional == "PBE"
        assert frame.basis_set == "DZVP-MOLOPT-SR-GTH"
        assert frame.atoms == [8, 1, 1]
        assert (frame.charge, frame.multiplicity) == (0, 1)
        np.testing.assert_allclose(frame.cell.m_as("angstrom"), np.diag([7, 8, 9]))
        np.testing.assert_allclose(frame.coords.m_as("angstrom")[1], [0, 0.75, -0.47])
        np.testing.assert_allclose(frame.atomic_masses.m_as("amu"), [15.9994, 1.0079, 1.0079])
        assert frame.energies.total_energy.m_as("hartree") == pytest.approx(
            -17.217682470525563, abs=1e-12
        )
        assert frame.energies.observations[0].method == "CP2K"
        np.testing.assert_allclose(
            frame.forces.m_as("hartree/bohr")[0], [-5e-8, -2.5e-7, 0.03394882]
        )
        pops = frame.charge_spin_populations
        np.testing.assert_allclose(pops["mulliken_charges"].values, [-0.218132, 0.109066, 0.109066])
        np.testing.assert_allclose(pops["hirshfeld_charges"].values, [-1.103, 0.557, 0.557])
        assert job.status.scf_converged is job.status.normal_terminated is True
        assert frame.source_block_sha256 == sha256(raw).hexdigest()
        assert frame.status == job.status
        assert "cell" in job.check_export("xyz").warnings[0].fields
        assert AutoMemoryParser(frame.format_transform("xyz"))[0].atoms == frame.atoms


def test_cp2k_missing_positions_never_reuse_initial_geometry():
    job = AutoFileParser(GEO, capture_source_evidence=True)
    assert len(job) == 3
    assert job[0].atoms == [8, 1, 1]
    assert job[1].atoms == job[-1].atoms == []
    assert job[1].forces is None
    assert job[-1].energies.total_energy.m_as("hartree") == pytest.approx(-17.219165918008720)
    assert job[-1].status.normal_terminated is None
    assert not job.check_export("xyz").ok


@pytest.mark.parametrize("last", [False, True])
@pytest.mark.parametrize("selection", [True, "geo-pos-1.xyz"])
def test_cp2k_position_trajectory(last, selection):
    job = AutoFileParser(
        GEO, sidecars=selection, only_last_frame=last, capture_source_evidence=True
    )
    assert len(job) == (1 if last else 3)
    if not last:
        assert not job[0].sidecar_sources
        assert job[1].coords.m[0, 2] == pytest.approx(0.1122000937)
    frame = job[-1]
    assert frame.file_frame_index == 2
    assert frame.atoms == [8, 1, 1]
    assert frame.coordinate_source == "sidecar"
    assert frame.coords.m[0, 2] == pytest.approx(0.13746968)
    assert frame.forces.m_as("hartree/bohr")[0, 2] == pytest.approx(-0.00250608)
    assert frame.sidecar_sources[0].sha256 == sha256(TRAJECTORY.read_bytes()).hexdigest()
    assert frame.energies.total_energy.m_as("hartree") == pytest.approx(
        -17.219165918008720, abs=1e-12
    )
    assert job.check_export("xyz").ok


@pytest.mark.parametrize(
    "old,new",
    [
        ("-17.2190078510", "-18.2190078510"),
        ("i =        2", "i =        3"),
        ("  O ", "  N "),
        ("  H ", "  C "),
    ],
)
def test_inconsistent_trajectory_is_rejected_even_in_last_frame_mode(tmp_path, old, new):
    path = tmp_path / TRAJECTORY.name
    path.write_text(TRAJECTORY.read_text().replace(old, new, 1))
    with pytest.raises(ParseError, match="trajectory"):
        AutoFileParser(GEO, sidecars=path, only_last_frame=True)


@pytest.mark.parametrize(
    "unit,expected",
    [("eV", "eV"), ("a.u.", "hartree"), ("hartree", "hartree"), ("kcalmol", "kcal/mol*particle")],
)
def test_cp2k_print_units_and_status(unit, expected):
    text = f""" CP2K| version string: CP2K version 2025.1
 GLOBAL| Run type ENERGY
 CELL| Periodicity XY
 DFT| Charge -1
 DFT| Multiplicity 2
 MODULE QUICKSTEP: ATOMIC COORDINATES IN bohr

 Atom Kind Element X Y Z Z(eff) Mass
 1 1 O 8 0 0 1.0D+00 6.0 15.999

 *** SCF run NOT converged ***
 ENERGY| Total FORCE_EVAL ( QS ) energy [{unit}]:  -1.2D+01
 [ABORT]"""
    frame = AutoMemoryParser(text)[0]
    assert frame.pbc == (True, True, False)
    assert frame.coords.m_as("bohr")[0, 2] == pytest.approx(1)
    assert (frame.charge, frame.multiplicity) == (-1, 2)
    assert frame.energies.total_energy.m_as(expected) == pytest.approx(-12)
    assert frame.status.normal_terminated is frame.status.scf_converged is False
    structure = AutoMemoryParser(text, only_extract_structure=True, total_charge=1)
    assert structure[0].energies is structure[0].forces is structure[0].atomic_masses is None
    assert structure[0].charge == 1 and structure[0].multiplicity == 2


def test_cp2k_two_runs_with_crlf_and_selection(tmp_path):
    text = WATER.read_text() + GEO.read_text()
    raw = text.replace("\n", "\r\n").encode("utf-8-sig")
    path = tmp_path / "jobs.LOG"
    path.write_bytes(raw)
    job = AutoFileParser(path, capture_source_evidence=True, release_file_content=False)
    assert len(job.source_segments) == 2
    assert len(job) == 4
    assert "".join(f.frame_content for f in job) == raw.decode("utf-8-sig")
    assert job[0].project_name == "water" and job[-1].project_name == "geo"
    assert job.status.normal_terminated is None
    last = AutoMemoryParser(raw, only_last_frame=True, capture_source_evidence=True)[0]
    assert last.file_frame_index == 3 and last.source_span.end_byte == len(raw)
    assert last.source_block_sha256 == job[-1].source_block_sha256
    batch = AutoParser([WATER, path], n_jobs=1)
    assert {file.detected_format_id for file in batch} == {"cp2kout"}
    assert sorted(map(len, batch)) == [1, 4]


@pytest.mark.parametrize("axes", ["XY", "Z", "XYZ", "NONE"])
def test_cp2k_lattice_and_periodicity_share_a_cell(tmp_path, axes):
    text = WATER.read_text().replace(" CELL| Volume", f" CELL| Periodicity {axes}\n CELL| Volume")
    path = tmp_path / "periodic.out"
    path.write_text(text)
    expected = tuple(axis in axes for axis in "XYZ")
    for job in (AutoFileParser(path), AutoMemoryParser(text, only_extract_structure=True)):
        frame = job[0]
        assert frame.periodic_cell.pbc == frame.pbc == expected
        np.testing.assert_allclose(frame.periodic_structure.cell.vectors.m, np.diag([7, 8, 9]))
        restored = AutoMemoryParser(frame.format_transform("cp2kinp", structure_only=True))[0]
        assert restored.pbc == expected
        np.testing.assert_allclose(restored.coords.m, frame.coords.m)
    last = AutoMemoryParser(
        text + "\n ENERGY| Total FORCE_EVAL ( QS ) energy [a.u.]: -18", only_last_frame=True
    )[0]
    assert not last.atoms and last.periodic_cell.pbc == expected
    np.testing.assert_allclose(last.cell.m, np.diag([7, 8, 9]))


def test_cp2k_tab_separated_headings_keep_coordinates_forces_and_energy():
    text = (
        WATER.read_text()
        .replace("ATOMIC COORDINATES IN angstrom", "ATOMIC\tCOORDINATES IN\tangstrom")
        .replace("ATOMIC FORCES in [a.u.]", "ATOMIC\tFORCES in\t[a.u.]")
        .replace("ENERGY| Total FORCE_EVAL", "ENERGY|\tTotal\tFORCE_EVAL")
    )
    actual = AutoMemoryParser(text)[0]
    expected = AutoFileParser(WATER)[0]
    assert actual.atoms == expected.atoms and actual.energies == expected.energies
    np.testing.assert_array_equal(actual.coords.m, expected.coords.m)
    np.testing.assert_array_equal(actual.forces.m, expected.forces.m)


@pytest.mark.parametrize(
    "start,stop", [(" MODULE QUICKSTEP:", "  *** SCF"), (" ATOMIC FORCES in", "  **** ****")]
)
def test_cp2k_does_not_choose_one_of_two_tables_for_one_evaluation(start, stop):
    text = WATER.read_text()
    table = text[text.index(start) : text.index(stop)]
    changed = table.replace("0.750000", "0.710000").replace("0.03394882", "0.03394700")
    assert changed != table
    with pytest.raises(ParseError, match="Multiple CP2K"):
        AutoMemoryParser(text.replace(table, table + changed))


@pytest.mark.parametrize(
    "old,new",
    [
        ("CELL| Volume", "CELL| Periodicity XZX\n CELL| Volume"),
        ("0\n\n FUNCTIONAL|", "1_0\n\n FUNCTIONAL|"),
        ("1\n DFT| Number", "1_1\n DFT| Number"),
        ("3\n                             - Shell", "3.7\n                             - Shell"),
        ("ATOMIC COORDINATES IN angstrom", "ATOMIC COORDINATES IN"),
        ("ATOMIC FORCES in [a.u.]", "ATOMIC FORCES in"),
        ("1   1 O    8", "1   0 O    8"),
        ("1      1      O", "1      2      O"),
        ("6.0000     15.9994", "***     15.9994"),
        ("7.000     0.000", "0.000     0.000"),
        ("Vector c", "Vector x"),
        ("1 O    8", "1 O    1"),
        ("0.100000", "1e999"),
        ("0.03394882", "***"),
        ("energy [a.u.]", "energy [unknown]"),
        ("-17.217682470525563", "1D999"),
        ("3      2      H", "3      2      O"),
    ],
)
def test_invalid_cp2k_values_fail_closed(old, new):
    text = WATER.read_text()
    assert old in text
    with pytest.raises(ParseError):
        AutoMemoryParser(text.replace(old, new, 1), parser_detection="cp2kout")


def test_cp2k_spin_moments_and_net_charges_follow_table_headers():
    # The last two column headings occur in opposite orders for UKS.
    source = """ CP2K| version string: CP2K version 9.1
 DFT| Charge 1
 DFT| Multiplicity 2
 MODULE QUICKSTEP: ATOMIC COORDINATES IN angstrom
 1 1 O 8 0 0 0.1 6.0 15.9994
 2 2 H 1 0 0.75 -0.47 1.0 1.0079
 3 2 H 1 0 -0.75 -0.47 1.0 1.0079

 *** WARNING in qs_scf.F:598 :: SCF run NOT converged ***
 Mulliken Population Analysis

 #  Atom  Element  Kind  Atomic population (alpha,beta) Net charge  Spin moment
 1 O 1 3.276036 2.233294 0.490670 1.042742
 2 H 2 0.360265 0.386122 0.253613 -0.025857
 3 H 2 0.363699 0.380584 0.255717 -0.016886
 # Total charge and spin 4.000000 3.000000 1.000000 1.000000

 Hirshfeld Charges

 #Atom  Element  Kind  Ref Charge     Population       Spin moment  Net charge
 1 O 1 6.000 3.609 2.598 1.012 -0.207
 2 H 2 1.000 0.194 0.202 -0.008 0.604
 3 H 2 1.000 0.195 0.200 -0.004 0.605

 ENERGY| Total FORCE_EVAL ( QS ) energy [a.u.]: -16.845905230683904
 PROGRAM ENDED AT"""
    frame = AutoMemoryParser(source)[0]
    assert frame.status.scf_converged is False
    assert frame.status.normal_terminated is True
    assert (frame.charge, frame.multiplicity) == (1, 2)
    pops = frame.charge_spin_populations
    assert pops["mulliken_charges"].values == [0.490670, 0.253613, 0.255717]
    assert pops["mulliken_spins"].values == [1.042742, -0.025857, -0.016886]
    assert pops["hirshfeld_charges"].values == [-0.207, 0.604, 0.605]
    assert pops["hirshfeld_spins"].values == [1.012, -0.008, -0.004]
    assert pops["mulliken_spins"].quantity == "spin_density"


def test_cp2k_molecular_dynamics_initial_trajectory_and_step_numbers(tmp_path):
    source = """ CP2K| version string: CP2K version 9.1
 GLOBAL| Project name md
 GLOBAL| Run type MD
 MODULE QUICKSTEP: ATOMIC COORDINATES IN angstrom
 1 1 He 2 0 0 0 2.0 4.0

 *** SCF run converged in 3 steps ***
 ENERGY| Total FORCE_EVAL ( QS ) energy [a.u.]: -2.1
 *** SCF run NOT converged ***
 ENERGY| Total FORCE_EVAL ( QS ) energy [a.u.]: -2.1
 MD| Step number 1
 PROGRAM ENDED AT"""
    path = tmp_path / "md.out"
    path.write_text(source)
    positions = (
        "1\n i = 0, time = 0.0, E = -2.1\nHe 0 0 0\n1\n i = 1, time = 0.2, E = -2.1\nHe 0 0 1"
    )
    sidecar = tmp_path / "md-pos-1.xyz"
    sidecar.write_text(positions)
    job = AutoFileParser(path, sidecars=True)
    assert len(job) == 2 and job[-1].coords.m[0, 2] == 1
    assert job[0].status.scf_converged is True and job[-1].status.scf_converged is False
    assert job.task_requests[0].task_type == "md"
    for wrong in (
        positions.replace("He 0 0 0", "He 1 0 0"),
        positions.replace("i = 0", "i = 2").replace("i = 1", "i = 3"),
    ):
        sidecar.write_text(wrong)
        with pytest.raises(ParseError, match="trajectory"):
            AutoFileParser(path, sidecars=True, only_last_frame=True)


def test_cp2k_low_print_level_keeps_energy_without_geometry():
    source = """ CP2K| version string: CP2K version 9.1
 GLOBAL| Run type ENERGY
             - Atoms: 3
 *** SCF run converged in 37 steps ***
 ENERGY| Total FORCE_EVAL ( QS ) energy [a.u.]: -17.217682470519350
 PROGRAM ENDED AT"""
    job = AutoMemoryParser(source)
    assert len(job) == 1 and job[0].atoms == []
    assert job[0].forces is None and not job.check_export("xyz").ok
    assert job[0].energies.total_energy.m_as("hartree") == pytest.approx(-17.217682470519350)
    assert job.status.scf_converged and job.status.normal_terminated


@pytest.mark.parametrize("last", [True, False])
def test_unfinished_cp2k_steps_do_not_replace_the_last_result(last):
    end = "\n SCF WAVEFUNCTION OPTIMIZATION\n *** SCF run NOT converged ***\n [ABORT]"
    incomplete = GEO.read_text() + end
    job = AutoMemoryParser(incomplete, capture_source_evidence=True, only_last_frame=last)
    assert job[-1].file_frame_index == 2 and job[-1].status.scf_converged is True
    assert job.status.normal_terminated is job.status.scf_converged is False
    failed_run = " CP2K| version string: CP2K version 9.1\n GLOBAL| Project name failed" + end
    restarted = AutoMemoryParser(
        WATER.read_text() + failed_run, capture_source_evidence=True, only_last_frame=last
    )
    assert len(restarted) == 1 and restarted[-1].project_name == "water"
    assert restarted.status.normal_terminated is False and restarted.project_name == "failed"
    assert restarted.source_segments[-1].frame_count == 0
    with pytest.raises(ParseError, match="No CP2K"):
        AutoMemoryParser(failed_run, parser_detection="cp2kout")


@pytest.mark.parametrize("last", [True, False])
def test_cp2k_optimization_convergence_before_reevaluation(last):
    source = (
        GEO.read_text()
        + """
 --------  Informations at step =    2 ------------
  Real energy change         =        -0.0000008433
  Convergence check :
  Max. step size             =         0.0021948337
  Conv. limit for step size  =         0.0030000000
  RMS step size              =         0.0011760473
  Conv. limit for RMS step   =         0.0015000000
  Max. gradient              =         0.0001655331
  Conv. limit for gradients  =         0.0004500000
  RMS gradient               =         0.0000856956
  Conv. limit for RMS grad.  =         0.0003000000
 *** GEOMETRY OPTIMIZATION COMPLETED ***
 Reevaluating energy at the minimum
 SCF WAVEFUNCTION OPTIMIZATION
 *** SCF run converged in 3 steps ***
 ENERGY| Total FORCE_EVAL ( QS ) energy [a.u.]: -17.219165918
 PROGRAM ENDED AT"""
    )
    job = AutoMemoryParser(source, only_last_frame=last, capture_source_evidence=True)
    assert job[-1].file_frame_index == 3 and job[-1].forces is None
    assert job[-1].geometry_optimization_status is None
    opt = job.geometry_optimization_status
    assert opt.geometry_optimized is True and opt.rms_force_converged is True
    assert opt.energy_change.m_as("hartree") == pytest.approx(-0.0000008433)
    assert opt.max_force.m_as("hartree/bohr") == pytest.approx(0.0001655331)
    assert opt.max_displacement_threshold.m_as("bohr") == pytest.approx(0.003)
    assert opt.source_labels["rms_displacement"] == "RMS step size"
    if not last:
        assert job[-2].geometry_optimization_status == opt
        assert job[-2].geometry_optimization_status is not opt
        assert job[0].geometry_optimization_status is None
    stopped = (
        source.split(" *** GEOMETRY")[0] + " *** MAXIMUM NUMBER OF OPTIMIZATION STEPS REACHED ***"
    )
    assert AutoMemoryParser(stopped).geometry_optimization_status.geometry_optimized is False


def test_cp2k_stress_tensor_excludes_principal_axes_and_checks_rows():
    text = (
        WATER.read_text()
        + """
 STRESS| Analytical stress tensor [GPa]
 STRESS|                        x                   y                   z
 STRESS|      x       -3.92414646043E-02   8.20671314894E-08  -1.91800193537E-07
 STRESS|      y        8.20671314894E-08   5.50791341652E-01  -4.56139586133E-07
 STRESS|      z       -1.91800193537E-07  -4.56139586133E-07   2.61383356408E-01
 STRESS| 1/3 Trace                                             2.57644411152E-01
 STRESS| Eigenvectors and eigenvalues of the analytical stress tensor [GPa]
 STRESS|      x           1.000000000000     -0.000000638005      0.000000139090"""
    )
    frame = AutoMemoryParser(text)[0]
    assert frame.stress.shape == (3, 3)
    assert frame.stress.m_as("kbar")[1, 1] == pytest.approx(5.50791341652)
    assert frame.stress.m_as("GPa")[0, 0] == pytest.approx(-0.0392414646043)
    assert "stress" in frame.check_export("xyz").warnings[0].fields
    assert AutoMemoryParser(text, only_extract_structure=True)[0].stress is None
    for old, new in (
        ("[GPa]", "[kcal]"),
        ("STRESS|      z", "STRESS|      x"),
        ("2.61383356408E-01", "1D999"),
        (" x                   y", " z                   y"),
    ):
        assert old in text
        with pytest.raises(ParseError):
            AutoMemoryParser(text.replace(old, new, 1), parser_detection="cp2kout")
