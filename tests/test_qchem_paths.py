"""Reported path steps and grid points are a subset of the Q-Chem evaluations."""

from pathlib import Path

import numpy as np
import pytest

from molop import AutoFileParser, AutoMemoryParser, AutoParser


DATA = Path(__file__).parent / "test_files" / "qchem"
IRC = DATA / "ts_30_irc.out"
SCAN = DATA / "pes_scan_single_variable.qout"
GRID = DATA / "pes_scan_double_variable.qout"

_ORIENTATION = """Standard Nuclear Orientation (Angstroms)
 I Atom X Y Z
 -----------------
 1 H 0.0 0.0 0.0
 2 H 0.0 0.0 0.75
 -----------------
"""


def _job(rem, scan=""):
    header = f"""Welcome to Q-Chem
Q-Chem 6.3
$molecule
0 1
H 0 0 0
H 0 0 0.75
$end
$rem
METHOD HF
BASIS STO-3G
JOBTYPE {rem}
$end
"""
    if scan:
        header += f"$scan\n{scan}\n$end\n"
    return header + _ORIENTATION


def test_irc_branches_keep_trials_and_exclude_the_restored_ts():
    job = AutoFileParser(IRC, capture_source_evidence=True, release_file_content=False)
    assert len(job) == 7
    assert "".join(f.frame_content for f in job).encode() == IRC.read_bytes()
    assert job.status.normal_terminated
    (request,) = job.task_requests
    assert request.task_type == "irc" and request.derivative_order == 1
    assert request.options == {"rpath_max_cycles": 200}
    frames = job.path_frames
    assert [f.path_point.step for f in frames] == [1, 2, 41, 1, 2, 36]
    assert [f.path_point.direction for f in frames] == [1] * 3 + [-1] * 3
    assert [f.path_point.converged for f in frames] == [None, None, True] * 2
    assert all(
        f.path_point.kind == "irc" and f.path_point.coordinate_system == "cartesian" for f in frames
    )
    assert all(f.parse_presence["path_point"] == "parsed" for f in frames)
    assert job[1].path_point is None
    assert job[1].energies.total_energy.m_as("hartree") == -230.0673871256
    # Re-evaluation at the TS is real, the unevaluated replay in the footer is not.
    np.testing.assert_allclose(frames[0].coords.magnitude, frames[3].coords.magnitude)
    assert frames[-1] is job[-1]
    assert frames[-1].energies.total_energy.m_as("hartree") == -230.2040850206
    point = frames[-1].path_point
    assert point.energy.m_as("hartree") == -230.204085
    assert point.path_length == 3.6824 and point.displacement == 3.0971
    assert point.gradient_norm == 0.004512
    for f in frames:
        point = f.path_point
        displacement = np.linalg.norm((f.coords - frames[0].coords).m_as("bohr"))
        assert point.displacement == pytest.approx(displacement, abs=5.1e-5)
        assert point.gradient_norm == pytest.approx(
            np.linalg.norm(f.forces.m_as("hartree/bohr")), abs=6e-7
        )
        assert point.energy.magnitude == pytest.approx(
            f.energies.total_energy.magnitude, abs=5.1e-7
        )
    assert job[-1].to_summary_dict(brief=False)["IRC", "Direction", ""] == -1


@pytest.mark.parametrize("path", [IRC, SCAN, GRID])
def test_path_selection_and_structure_only_preserve_source_indices(path):
    data = path.read_text(encoding="utf-8").replace("\n", "\r\n").encode()
    all_frames = AutoMemoryParser(data, capture_source_evidence=True, release_file_content=False)
    assert "".join(f.frame_content for f in all_frames).encode() == data
    assert all_frames[-1].path_point == AutoFileParser(path)[-1].path_point
    last = AutoMemoryParser(data, only_last_frame=True, capture_source_evidence=True)
    assert last.path_frames == (last[0],)
    assert last[0].path_point == all_frames[-1].path_point
    assert last.source_segments[0].captured_frame_indices == [len(all_frames) - 1]
    assert last.calculation.stages[0].frame_count == len(all_frames)
    only_geometry = AutoFileParser(path, only_extract_structure=True)
    assert len(only_geometry) == len(all_frames)
    assert not only_geometry.path_frames
    assert only_geometry[-1].task_requests == last[0].task_requests
    assert all(f.energies is f.forces is f.path_point is None for f in only_geometry)


def test_scan_restart_has_its_own_geometry_forces_and_energy():
    job = AutoFileParser(SCAN, capture_source_evidence=True, release_file_content=False)
    assert len(job) == 3 and job.source_format == "qchemout"
    assert "".join(f.frame_content for f in job).encode() == SCAN.read_bytes()
    assert job.functional == "WB97XV"
    (task,) = job.task_requests
    assert task.scan and task.task_type == "scan" and task.derivative_order == 1
    (axis,) = task.scan_coordinates
    assert axis.kind == "distance" and axis.source_keyword == "stre"
    assert axis.atom_indices == (2, 5)
    assert (axis.start.magnitude, axis.stop.magnitude, axis.increment.magnitude) == (1.5, 1.9, 0.01)
    assert axis.model_dump(mode="json")["increment"] == {"value": 0.01, "unit": "angstrom"}
    first, last = job.path_frames
    assert first is job[0] and last is job[2]
    trial = job[1]
    assert trial.path_point is None
    assert trial.energies.total_energy.m_as("hartree") == -350.1003497953
    assert first.energies.total_energy.m_as("hartree") == -350.100349798385
    assert first.path_point.energy.m_as("hartree") == -350.1003497984
    assert trial.coordinate_provenance == "Coordinates (Angstroms)"
    np.testing.assert_allclose(trial.coords.magnitude, first.coords.magnitude, atol=1e-7)
    np.testing.assert_allclose(
        trial.forces.m_as("hartree/bohr")[0], [-0.0037708, -0.0007049, 0.0078809]
    )
    for index, frame in enumerate(job.path_frames):
        point = frame.path_point
        assert point.kind == "scan" and point.step == index + 1 and point.converged
        assert point.values[0].m_as("angstrom") == 1.50 + index * 0.01
        distance = np.linalg.norm((frame.coords[2] - frame.coords[5]).m_as("angstrom"))
        assert point.actual_values[0].magnitude == pytest.approx(distance, abs=1e-6)
    assert last.to_summary_dict(brief=False)["Scan", "Value1", "angstrom"] == 1.51


def test_scan_grid_obeys_input_axis_order_and_printed_values():
    job = AutoFileParser(GRID)
    torsion, bend = job.task_requests[0].scan_coordinates
    assert (torsion.kind, torsion.atom_indices) == ("dihedral", (0, 1, 2, 3))
    assert (bend.kind, bend.atom_indices) == ("angle", (7, 1, 8))
    assert torsion.increment.m_as("degree") == 30 and bend.increment.m_as("degree") == 10
    points = [frame.path_point for frame in job.path_frames]
    assert [tuple(v.m_as("degree") for v in point.values) for point in points] == [
        (-180.0, 80.0),
        (-180.0, 90.0),
    ]
    assert all(point.actual_values == point.values for point in points)
    assert [point.energy.m_as("hartree") for point in points] == [-158.4473789733, -158.4588475403]
    assert job[-1].to_summary_dict(brief=False)["Scan", "Actual2", "degree"] == 90.0


def test_irc_requested_initial_direction_and_printed_failures():
    step = " Step  1 E= -1.001D+00 |G|= 0.002 S_lin= 0.0 S_tot= 0.0\n"
    source = _job("RPATH\nRPATH_DIRECTION -1\nRPATH_COORDS 0\nRPATH_PRINT 2")
    job = AutoMemoryParser(source + step + _ORIENTATION + step, capture_source_evidence=True)
    assert [f.path_point.direction for f in job.path_frames] == [-1, 1]
    assert job[0].path_point.coordinate_system == "mass_weighted"
    assert job[0].energies.total_energy.m_as("hartree") == -1.001
    assert job[0].energies.observations[0].source_label == "IRC Step E"
    assert job[0].parse_presence["forces"] == "absent_in_source"
    failure = AutoMemoryParser(
        source
        + " Starting direction for rxn path = 1\n"
        + _ORIENTATION
        + step
        + " IRC -- initial gradient exceeds tolerance: 1.0E-3\nQ-Chem fatal error\n"
    )
    assert len(failure.path_frames) == 1 and failure[-1].path_point.direction == 1
    assert failure[-1].path_point.converged is False
    assert failure.status.normal_terminated is False
    unfinished = AutoMemoryParser(source + step + _ORIENTATION + "IRC --- Status = 2\n")
    assert unfinished.path_frames == (unfinished[0],)
    assert unfinished[0].path_point.converged is None
    assert unfinished[-1].path_point is unfinished[-1].energies is None
    assert not AutoMemoryParser(source + step.replace("0.002", "1e999")).path_frames


@pytest.mark.parametrize("frozen", [True, False])
def test_scan_summary_requires_matching_final_energies(frozen):
    rem = "PES_SCAN\nFROZEN_SCAN .TRUE." if frozen else "PES_SCAN"
    label = "Total energy in the final basis set =" if frozen else "Final energy is"
    log = (
        _job(rem, "stre 1 2 0.75 0.80 0.05")
        + f"{label} -1.000000\n"
        + _ORIENTATION.replace("0.75", "0.80")
        + f"{label} -1.001000\n"
        + "------- Summary of potential scan: ------\n 0.75 -1.000000\n 0.80 -1.001000\n"
    )
    job = AutoMemoryParser(log, capture_source_evidence=True)
    assert job.task_requests[0].derivative_order == (0 if frozen else 1)
    assert [f.path_point.values[0].m_as("angstrom") for f in job.path_frames] == [0.75, 0.8]
    assert all(f.path_point.converged is None for f in job)
    assert job[0].parse_presence["forces"] == ("not_requested" if frozen else "absent_in_source")
    assert not AutoMemoryParser(log.replace("0.80 -1.001000", "0.80 -1.002000")).path_frames
    assert not AutoMemoryParser(log.split("0.80 -1.001000")[0]).path_frames


@pytest.mark.parametrize(
    "definition,kind,unit",
    [
        ("r12 1 2", "distance", "angstrom"),
        ("rbend 1 2 3", "angle", "degree"),
        ("rtors 1 2 3 4", "dihedral", "degree"),
        ("r1to23 1 2 3", "distance_to_center_of_mass", "angstrom"),
        ("R1toSet 1 2 13", "distance_to_group", "angstrom"),
        ("r12mr34 1 2 1 6", "distance_difference", "angstrom"),
        ("r12pr34 1 2 3 4", "distance_sum", "angstrom"),
    ],
)
def test_restrained_scan_request(definition, kind, unit):
    log = _job("PES_SCAN", f"{definition} 2.3 1.8 -0.1 1000.0 ! restraint")
    job = AutoMemoryParser(log + "PES scan, value: 2.3 energy: -1.0\n")
    (axis,) = job.task_requests[0].scan_coordinates
    assert axis.kind == kind
    assert axis.force_constant == 1000.0 and axis.increment.m_as(unit) == -0.1
    assert job[0].path_point.values[0].m_as(unit) == 2.3


def test_unknown_scan_axis_does_not_shift_units_or_invent_a_grid():
    log = _job("PES_SCAN", "unknown 1 2 3\nstre 1 2 1 2 0.1")
    job = AutoMemoryParser(log + "PES scan, value: 90.0 1.1 energy: -1.0\n")
    (task,) = job.task_requests
    assert not task.scan_coordinates and "unknown" in task.options["scan"]
    assert job[0].path_point.values == (90.0, 1.1)
    assert not job[0].path_point.actual_values
    assert not AutoMemoryParser(log + "PES scan, value: 90 energy: 1e999\n").path_frames


def test_paths_do_not_cross_jobs_or_files():
    text = IRC.read_text() + SCAN.read_text() + _job("sp") + "SCF failed to converge\n"
    job = AutoMemoryParser(text, capture_source_evidence=True)
    assert [s.frame_count for s in job.calculation.stages] == [7, 3, 1]
    assert [f.path_point.kind for f in job.path_frames] == ["irc"] * 6 + ["scan"] * 2
    assert job[-1].path_point is None
    last = AutoMemoryParser(text, only_last_frame=True)
    assert len(last) == 1 and not last.path_frames
    batch = AutoParser([IRC, GRID], n_jobs=1)
    assert len(batch[IRC].path_frames) == 6
    assert len(batch[GRID].path_frames) == 2


def test_suppressed_input_echo_uses_reported_paths_only_in_the_current_job():
    header = "Welcome to Q-Chem\nQ-Chem 6.3\n" + _ORIENTATION
    irc = (
        "Reaction path following. The coordinates are Cartesian\n"
        " Step 1 E= -1.001 |G|= 0.002 S_lin= 0.0 S_tot= 0.0\n"
    )
    scan = " PES scan, value: 0.75 energy: -1.0\n"
    job = AutoMemoryParser(header + irc + header + scan + header + "SCF converged\n")
    assert [f.path_point.kind for f in job.path_frames] == ["irc", "scan"]
    assert job[0].path_point.coordinate_system == "cartesian"
    assert job[1].path_point.values == (0.75,)
    assert not job[-1].task_requests and job[-1].path_point is None


def test_missing_scan_reports_require_a_consistent_complete_summary():
    log = (
        _job("PES_SCAN", "stre 1 2 0.75 0.80 0.05")
        + "Final energy is -1.000000\n"
        + _ORIENTATION.replace("0.75", "0.80")
        + "Final energy is -1.001000\nPES scan, value: 0.80 energy: -1.001000\n"
        + "------- Summary of potential scan: ------\n 0.75 -1.000000\n 0.80 -1.001000\n"
    )
    job = AutoMemoryParser(log)
    assert [f.path_point.step for f in job.path_frames] == [1, 2]
    last = AutoMemoryParser(log, only_last_frame=True)
    assert last[-1].path_point == job[-1].path_point
    conflict = AutoMemoryParser(log.replace("0.80 -1.001000", "0.85 -1.001000"))
    assert conflict.path_frames == (conflict[-1],)
