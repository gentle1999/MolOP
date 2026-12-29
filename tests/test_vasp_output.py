"""OUTCAR ionic steps, observables and incomplete calculation boundaries."""

from __future__ import annotations

from hashlib import sha256
from pathlib import Path
from shutil import copyfile

import numpy as np
import pytest

from molop import AutoFileParser, AutoMemoryParser, AutoParser
from molop.io.codec_exceptions import ParseError


OUTCAR = Path(__file__).parent / "test_files" / "vasp_output" / "OUTCAR"
_HEADER = """ vasp.5.4.4 18Apr17
 POTCAR: PAW_PBE Ni 02Aug2007
 POTCAR: PAW_PBE Ni 02Aug2007
 ions per type = 1
 NIONS = 1
 NSW = 0   IBRION = -1
"""
_CELL = """ direct lattice vectors                  reciprocal lattice vectors
  2 0 0    0.5 -0.125 0
  1 4 0    0    0.25  0
  0 0 5    0    0     0.2
"""
_STEP = """ POSITION   TOTAL-FORCE (eV/Angst)
 -------------------------------------------------------------
 0.125 -0.25 1.50    0.01 0.02 -0.03
 -------------------------------------------------------------
"""
_FREE = " free energy TOTEN = -1.2345D+01 eV\n"
_FOOTER = " General timing and accounting informations for this job:\n"


def test_outcar_ionic_steps():
    raw = OUTCAR.read_bytes()
    disk = AutoFileParser(OUTCAR, capture_source_evidence=True, release_file_content=False)
    assert disk.detected_format_id == "vaspout"
    assert disk.artifact_sha256 == sha256(raw).hexdigest()
    assert "".join(f.frame_content for f in disk).encode() == raw
    assert [f.frame_role for f in disk] == ["initial", "terminal"]
    for job in (disk, AutoMemoryParser(raw), AutoMemoryParser(raw.decode())):
        assert job.source_format == "vaspout"
        assert job.qm_software == "VASP"
        assert job.qm_software_version == "6.4.3"
        assert len(job) == 2 and job.calculation.results is job[-1]
        assert job.task_requests[0].task_type == "opt"
        assert job.model_chemistry.options["ENCUT"] == 520
        assert job.model_chemistry.options["EDIFF"] == 1e-6
        for frame, a in zip(job, [4, 4.1], strict=True):
            assert frame.atoms == [22, 8, 8] and frame.charge == 0
            assert frame.pbc == (True, True, True)
            np.testing.assert_allclose(frame.atomic_masses.m_as("amu"), [47.88, 16, 16])
            np.testing.assert_allclose(
                frame.cell.m_as("angstrom"), [[a, 0, 0], [0.5, 5, 0], [0, 0, 4]]
            )
        np.testing.assert_allclose(job[0].coords.m_as("angstrom")[1], [2.25, 2.5, 0])
        np.testing.assert_allclose(job[1].coords.m_as("angstrom")[1], [2.275, 2.495, 0])
    xyz = AutoMemoryParser(disk[-1].to_XYZ(), parser_detection="xyz")[0]
    np.testing.assert_allclose(xyz.coords.m_as("angstrom"), disk[-1].coords.m_as("angstrom"))
    assert xyz.atoms == disk[-1].atoms


def test_outcar_energies_and_forces():
    first, last = AutoFileParser(OUTCAR, capture_source_evidence=True)
    for frame, total, fermi, scale in ((first, -18.76, 3.4275, 1), (last, -19.26, 3.4986, 0.1)):
        assert frame.free_energy.m_as("eV") == pytest.approx(total + 0.01)
        assert frame.energy_without_entropy.m_as("eV") == pytest.approx(total - 0.01)
        assert frame.energy_sigma_zero.m_as("eV") == total
        assert frame.energies.total_energy.m_as("eV") == pytest.approx(total)
        assert [obs.source_label for obs in frame.energies.observations] == [
            "energy(sigma->0)",
            "energy without entropy",
            "free energy TOTEN",
        ]
        assert frame.fermi_energy.m_as("eV") == fermi
        np.testing.assert_allclose(
            frame.stress.m_as("kbar"), scale * np.array([[1, 4, -6], [4, 2, 5], [-6, 5, 3]])
        )
        assert "TOTAL-FORCE" in frame.force_source_field
        np.testing.assert_allclose(
            frame.forces.m_as("eV/angstrom"),
            scale * np.array([[0.06, 0.08, 0], [-0.03, -0.04, 0], [-0.03, -0.04, 0]]),
        )
        status = frame.geometry_optimization_status
        assert status.max_force.m_as("eV/angstrom") == pytest.approx(0.1 * scale)
        assert status.max_force_threshold.m_as("eV/angstrom") == pytest.approx(0.02)


def test_outcar_calculation_status():
    job = AutoFileParser(OUTCAR, capture_source_evidence=True)
    assert job[0].status.normal_terminated is None
    assert job[0].status.scf_converged is True
    assert job[0].geometry_optimization_status.max_force_converged is False
    assert job[-1].status == job.status
    assert job.status.normal_terminated is job.status.scf_converged is True
    assert job.geometry_optimization_status.geometry_optimized is True
    assert job.wall_time.m_as("second") == 55.3 and job.cpu_time.m_as("second") == 54.12
    assert job.cpu_time_source == "observed"
    (segment,) = job.source_segments
    assert segment.termination_status is segment.scf_status is True


def test_outcar_names_and_batch(tmp_path):
    paths = [
        copyfile(OUTCAR, tmp_path / name)
        for name in (
            "OUTCAR",
            "OUTCAR.1",
            "OUTCAR-relax",
            "run.outcar",
            "run.vaspout",
            "run.log",
            "run.out",
        )
    ]
    report = AutoParser(paths, n_jobs=1, return_report=True)
    assert not report.failures and len(report.batch) == len(paths)
    assert all(report.batch[path].source_format == "vaspout" for path in paths)


@pytest.mark.parametrize("ending", ["\n", "\r\n", "\r"])
def test_outcar_last_frame_inherits_latest_cell_with_exact_spans(ending):
    source = _HEADER + _CELL + _STEP + _FREE + _CELL.replace("2 0 0", "3 0 0") + _STEP + _STEP
    raw = source.replace("\n", ending).encode("utf-8-sig")
    job = AutoMemoryParser(raw, capture_source_evidence=True, release_file_content=False)
    assert len(job) == 3
    assert [frame.cell.m_as("angstrom")[0, 0] for frame in job] == [2, 3, 3]
    assert not np.shares_memory(job[1].cell.magnitude, job[2].cell.magnitude)
    for frame in job:
        span = frame.source_span
        assert raw[span.start_byte : span.end_byte] == frame.frame_content.encode()
    last = AutoMemoryParser(raw, only_last_frame=True, capture_source_evidence=True)
    assert len(last) == 1 and last.source_segments[0].captured_frame_indices == [2]
    np.testing.assert_equal(last[0].cell.magnitude, job[-1].cell.magnitude)
    assert last[0].source_span == job[-1].source_span
    assert last[0].energies is None


def test_outcar_initial_only_and_fractional_positions():
    source = (
        _HEADER
        + _CELL
        + " position of ions in fractional coordinates (direct lattice)\n .25 .5 .5\n"
    )
    initial = AutoMemoryParser(source)[0]
    assert initial.forces is initial.energies is None
    np.testing.assert_allclose(initial.coords.m_as("angstrom"), [[1, 2, 2.5]])
    echoed = AutoMemoryParser(
        source + " position of ions in cartesian coordinates (Angst):\n 1 2 2.51\n"
    )
    assert len(echoed) == 1
    np.testing.assert_allclose(echoed[0].coords.m_as("angstrom"), [[1, 2, 2.51]])


@pytest.mark.parametrize("unit", ["Å", "Angst", "ANGSTROM", "Angstroms", "Ångström", "A"])
def test_outcar_explicit_native_units_keep_coordinates_and_forces(unit):
    cell = _CELL.replace("direct lattice vectors", f"direct lattice vectors [{unit}]")
    initial = f" position of ions in cartesian coordinates ({unit}):\n 1 2 3\n"
    frame = AutoMemoryParser(_HEADER + cell + initial)[0]
    np.testing.assert_equal(frame.coords.m_as("angstrom"), [[1, 2, 3]])
    controls = (
        " ENCUT = 520 eV 38.2 Ry\n EDIFF = 1E-5 stopping-criterion for ELM\n"
        f" EDIFFG = -0.02 eV/{unit}\n PSTRESS = 1 kBar\n"
    )
    step = _STEP.replace("eV/Angst", f"EV / {unit}")
    frame = AutoMemoryParser(_HEADER + controls + cell + step + _FREE.replace("eV", "[eV]"))[0]
    assert frame.free_energy.m_as("eV") == -12.345
    assert frame.model_chemistry.options["EDIFFG"] == -0.02
    np.testing.assert_allclose(frame.forces.m_as("eV/angstrom"), [[0.01, 0.02, -0.03]])


def test_outcar_structure_only_and_overrides():
    source = (
        _HEADER
        + _CELL
        + _STEP.replace("1.50    0.01", "1.50    ****")
        + " free energy TOTEN = NaN eV\n"
    )
    frame = AutoMemoryParser(
        source, only_extract_structure=True, total_charge=2, total_multiplicity=3
    )[0]
    assert frame.forces is frame.energies is frame.status is frame.fermi_energy is None
    assert frame.atoms == [28] and (frame.charge, frame.multiplicity) == (2, 3)
    np.testing.assert_allclose(frame.coords.m_as("angstrom"), [[0.125, -0.25, 1.5]])
    np.testing.assert_allclose(frame.cell.m_as("angstrom")[1], [1, 4, 0])


def test_outcar_repeated_species_and_charge():
    source = (
        OUTCAR.read_text()
        .replace("O:", "Ti:")
        .replace("PBE O ", "PBE Ti ")
        .replace("22.0000", "21.0000")
    )
    frame = AutoMemoryParser(source)[0]
    assert frame.atoms == [22, 22, 22] and frame.charge == 1
    fractional = AutoMemoryParser(source.replace("21.0000", "21.5000"))[0]
    assert fractional.model_chemistry.options["cell_charge"] == 0.5


def test_outcar_uses_complete_species_records_for_legacy_and_paw_labels():
    table = _STEP.replace("-0.03", "-0.03\n 0 1 2 0 0 0")
    header = """ vasp.5.4.4
 POTCAR: PAW_PBE H1.25 07Sep2000
 POTCAR: PAW_PBE Fe_pv 02Aug2007
 ions per type = 1 1
 NIONS = 2
"""
    assert AutoMemoryParser(header + table)[0].atoms == [1, 26]
    malformed = header.replace("Fe_pv", "Xx")
    with pytest.raises(ParseError):
        AutoMemoryParser(
            malformed + malformed.partition("\n")[2] + table, parser_detection="vaspout"
        )
    identities = " VRHFIN = H: s1\n VRHFIN = Fe: d6s2\n"
    assert AutoMemoryParser(malformed + identities + table)[0].atoms == [1, 26]


def test_outcar_omitted_stress_and_energy_fallback():
    source = (
        _HEADER
        + " ISIF = 1\n in kB    1 2 3 4 5 6\n"
        + _STEP.replace("0.125 -0.25", "0.125-0.25")
        + _FREE
    )
    frame = AutoMemoryParser(source)[0]
    assert frame.stress is None and frame.cell is None
    assert frame.energy_sigma_zero is frame.energy_without_entropy is None
    assert frame.energies.total_energy.m_as("eV") == pytest.approx(-12.345)
    assert not frame.energies.observations
    np.testing.assert_allclose(frame.coords.m_as("angstrom"), [[0.125, -0.25, 1.5]])
    other = AutoMemoryParser(source + " energy without entropy = -12.348\n")[0]
    assert other.energies.total_energy.m_as("eV") == pytest.approx(-12.348)


@pytest.mark.parametrize(
    "electronic,ending,scf,normal",
    [
        ("aborting loop EDIFF was not reached (unconverged)", _FOOTER, False, True),
        ("aborting loop because EDIFF is reached", "VERY BAD NEWS!\n", True, False),
        ("", "Error EDDDAV: Call to ZHEGV failed.\n", None, False),
        ("", "", None, None),
    ],
)
def test_outcar_independent_status_and_truncated_ionic_summary(electronic, ending, scf, normal):
    source = _HEADER + " Iteration 1(1)\n" + _FREE + electronic + "\n" + _STEP + ending
    job = AutoMemoryParser(source, capture_source_evidence=True)
    assert job[0].frame_role == "single_point"
    assert job[0].energies is None
    assert job[0].status == job.status
    assert job.status.scf_converged is scf and job.status.normal_terminated is normal


def test_outcar_optimization_requires_an_explicit_stop_message():
    source = _HEADER.replace("NSW = 0   IBRION = -1", "NSW = 10   IBRION = 2")
    force = AutoMemoryParser(source + " EDIFFG = -0.1\n" + _STEP + _FOOTER)
    status = force.geometry_optimization_status
    assert status.max_force_converged is True and status.geometry_optimized is None
    energy = AutoMemoryParser(source + " EDIFFG = 1D-3\n" + _STEP + _FOOTER)
    status = energy.geometry_optimization_status
    assert status.max_force_threshold is status.geometry_optimized is None
    assert status.energy_change_threshold.m_as("eV") == pytest.approx(0.001)


def test_outcar_unfinished_next_loop_keeps_last_evaluated_response():
    source = _HEADER + " E-fermi : 3.4\n EDIFF is reached\n" + _STEP + _FREE
    unfinished = (
        " Iteration 2(1)\n E-fermi : 9.9\n free energy TOTEN = -8 eV\n EDIFF was not reached\n"
    )
    job = AutoMemoryParser(source + unfinished)
    assert len(job) == 1 and job.status.scf_converged is False
    assert job[0].status.scf_converged is True
    assert job[0].fermi_energy.m_as("eV") == 3.4 and job[0].free_energy.m_as("eV") == -12.345


@pytest.mark.parametrize("last_only", [False, True])
@pytest.mark.parametrize("complete", [False, True])
@pytest.mark.parametrize("electronic", ["", " free energy TOTEN = -8 eV\n" * 2])
def test_outcar_without_iteration_headings_keeps_each_ionic_summary(
    complete, last_only, electronic
):
    header = _HEADER.replace("NSW = 0   IBRION = -1", "NSW = 2   IBRION = 2")
    first = (
        header
        + _CELL
        + electronic
        + " E-fermi : 3.4\n aborting loop because EDIFF is reached\n in kB 1 2 3 4 5 6\n"
        + _STEP
        + _FREE
        + " energy without entropy = -12.348 energy(sigma->0) = -12.3465\n"
    )
    second = (
        electronic
        + " E-fermi : 9.9\n aborting loop because EDIFF was not reached\n in kB 7 8 9 0 1 2\n"
    )
    if complete:
        second += _STEP + " free energy TOTEN = -10 eV\n" + _FOOTER
    job = AutoMemoryParser(
        first + second,
        only_last_frame=last_only,
        capture_source_evidence=True,
        release_file_content=False,
    )
    assert len(job) == (2 if complete and not last_only else 1)
    assert job.status.scf_converged is False
    if not complete or not last_only:
        frame = job[0]
        assert frame.free_energy.m_as("eV") == -12.345
        assert frame.energy_sigma_zero.m_as("eV") == -12.3465
        assert frame.fermi_energy.m_as("eV") == 3.4
        assert frame.stress.m_as("kbar")[0, 0] == 1
        assert frame.status.scf_converged is True
        assert frame.frame_content == (first if complete else first + second)
    if complete:
        assert job[-1].frame_content == second
        assert job[-1].free_energy.m_as("eV") == -10
        assert job[-1].energy_sigma_zero is None
        assert job[-1].fermi_energy.m_as("eV") == 9.9
        assert job[-1].stress.m_as("kbar")[0, 0] == 7
        assert job[-1].status.scf_converged is False
        assert job[-1].cell.m_as("angstrom")[1, 1] == 4


@pytest.mark.parametrize(
    "failure", ["EDIFF was not reached", "electronic self-consistency was not achieved"]
)
def test_outcar_standalone_scf_status_precedes_its_own_geometry(failure):
    source = _HEADER + " EDIFF is reached\n" + _STEP + _FREE + f" {failure}\n" + _STEP
    job = AutoMemoryParser(source)
    assert job[0].status.scf_converged is True
    assert job[1].status.scf_converged is False
    assert job.status.scf_converged is False


@pytest.mark.parametrize("last_only", [False, True])
def test_outcar_first_banner_after_unlabelled_job_does_not_override_finished_step(last_only):
    first = OUTCAR.read_text().partition("\n")[2]
    second = _HEADER + " I REFUSE TO CONTINUE WITH THIS SICK JOB\n"
    job = AutoMemoryParser(first + second, only_last_frame=last_only, capture_source_evidence=True)
    assert [segment.frame_count for segment in job.source_segments] == [2, 0]
    assert job[-1].segment_index == 0 and job[-1].status.normal_terminated is True
    assert job[-1].free_energy.m_as("eV") == -19.25
    assert job.status.normal_terminated is False
    assert job.status.scf_converged is None and job.calculation.results is None
    assert job.wall_time is None


@pytest.mark.parametrize("last_only", [True, False])
def test_outcar_restarts_do_not_share_results(last_only):
    source = OUTCAR.read_text() + _HEADER + _STEP + _FREE
    job = AutoMemoryParser(source, only_last_frame=last_only, capture_source_evidence=True)
    assert job[-1].qm_software_version == "5.4.4" and job[-1].atoms == [28]
    assert job[-1].cell is job[-1].fermi_energy is job[-1].stress is None
    assert job.source_segments[-1].segment_index == 1
    assert job.status.normal_terminated is None and job.wall_time is None
    failed = AutoMemoryParser(
        source + " vasp.6.4.0\n I REFUSE TO CONTINUE WITH THIS SICK JOB\n",
        only_last_frame=last_only,
        capture_source_evidence=True,
    )
    assert failed.calculation.results is None and failed.status.normal_terminated is False
    assert failed.source_segments[-1].frame_count == 0


@pytest.mark.parametrize(
    "source",
    [
        _HEADER,
        _HEADER.replace("Ni ", "Xx ") + _STEP,
        _HEADER.replace("NIONS = 1", "NIONS = 2") + _STEP,
        _HEADER + " NIONS = 2\n" + _STEP,
        _HEADER + " ions per type = 2\n" + _STEP,
        _HEADER.replace("type = 1", "type = -1") + _STEP,
        _HEADER + " TITEL = PAW_PBE Ti_pv 07Sep2000\n" + _STEP,
        _HEADER + " POMASS = -1.0\n" + _STEP,
        _HEADER + " POMASS = 58.69; ZVAL = NaN mass and valence\n" + _STEP,
        _HEADER + " position of ions in fractional coordinates\n .5 0 .5\n",
        _HEADER + " position of ions in cartesian coordinates (Bohr):\n 1 2 3\n",
        _HEADER + _CELL + " position of ions in fractional coordinates (Å):\n .5 0 .5\n",
        _HEADER + _CELL.replace("lattice vectors ", "lattice vectors [Bohr] ") + _STEP,
        _HEADER + " ENCUT = 520.0 Hartree\n" + _STEP,
        _HEADER + " PSTRESS = 2 GPa\n" + _STEP,
        _HEADER + " EDIFFG = -0.1 Ha/Bohr\n" + _STEP,
        _HEADER + _CELL.replace("0 0 5", "0 0 0") + _STEP,
        _HEADER + _STEP.replace("1.50", "NaN"),
        _HEADER + _STEP.replace("eV/Angst", "Hartree/Bohr"),
        _HEADER + _STEP.replace("(eV/Angst)", "(eV/Angst"),
        _HEADER + _STEP + _FREE.replace("eV", "Hartree"),
        _HEADER + _STEP + _FREE.replace("eV", "[kcal/mol]"),
        _HEADER + _STEP + _FREE.replace("eV", "(Ha)"),
        _HEADER + _STEP + _FREE.replace("eV", "(Ha"),
        _HEADER + _STEP + _FREE.replace("eV", "Ha]"),
        _HEADER + " E-fermi : 1.23 [Ry]\n" + _STEP,
        _HEADER + " E-fermi : 1.23 Ha\n" + _STEP,
        _HEADER + _STEP.replace("-0.03", ""),
        _HEADER + _STEP.replace("-0.03", "1D9999"),
        _HEADER + _STEP.replace("-0.03", "-0.03\n 0 0 0 0 0 0"),
        _HEADER + _STEP + _FREE.replace("-1.2345D+01", "****"),
        _HEADER + " in kB   1 2 3 4\n" + _STEP,
    ],
)
def test_outcar_rejects_inconsistent_tables(source):
    with pytest.raises(ParseError):
        AutoMemoryParser(source, parser_detection="vaspout")


@pytest.mark.parametrize("magnitude", [1.0e-201, 1.0e201])
def test_outcar_maximum_force_does_not_square_extreme_components(magnitude):
    header = _HEADER.replace("NSW = 0   IBRION = -1", "NSW = 2   IBRION = 2")
    step = _STEP.replace("0.01 0.02 -0.03", f"{3 * magnitude} 0 {-4 * magnitude}")
    with np.errstate(over="raise", under="raise"):
        frame = AutoMemoryParser(header + step + _FREE)[0]
        maximum = frame.geometry_optimization_status.max_force.m_as("eV/angstrom")
    assert maximum / magnitude == pytest.approx(5.0)


def test_outcar_does_not_parse_a_suffix_as_an_ionic_energy():
    text = _HEADER + _STEP + _FREE + " not_energy(sigma->0) = 99.0\n"
    frame = AutoMemoryParser(text)[0]
    assert frame.energy_sigma_zero is None
    assert frame.energies.total_energy.m_as("eV") == pytest.approx(-12.345)


def test_outcar_and_vasprun_share_geometry_and_energy_conventions():
    outcar = _HEADER + _CELL + " E-fermi : 3.5\n in kB 1 2 3 4 5 6\n" + _STEP + _FREE
    outcar += " energy without entropy= -12.355 energy(sigma->0) = -12.350\n"
    xml = """<modeling>
 <generator><i name="program">vasp</i><i name="version">5.4.4</i></generator>
 <incar><i name="NSW">0</i><i name="IBRION">-1</i></incar>
 <atominfo><atoms>1</atoms><array name="atoms"><set><rc><c>Ni</c><c>1</c></rc></set></array></atominfo>
 <calculation>
  <structure>
   <crystal><varray name="basis"><v>2 0 0</v><v>1 4 0</v><v>0 0 5</v></varray></crystal>
   <varray name="positions"><v>0.09375 -0.0625 0.3</v></varray>
  </structure>
  <varray name="forces"><v>0.01 0.02 -0.03</v></varray>
  <varray name="stress"><v>1 4 6</v><v>4 2 5</v><v>6 5 3</v></varray>
  <energy><i name="e_fr_energy">-12.345</i><i name="e_wo_entrp">-12.355</i><i name="e_0_energy">-12.350</i></energy>
  <dos><i name="efermi">3.5</i></dos>
 </calculation>
</modeling>"""
    text_frame, xml_frame = (
        AutoMemoryParser(source, capture_source_evidence=True)[0] for source in (outcar, xml)
    )
    for field in (
        "qm_software",
        "qm_software_version",
        "model_chemistry",
        "task_requests",
        "atoms",
        "pbc",
        "coordinate_source",
        "forces_orientation",
        "forces_axis_order",
        "forces_atom_order",
        "energies",
        "free_energy",
        "energy_sigma_zero",
        "energy_without_entropy",
        "fermi_energy",
    ):
        assert getattr(text_frame, field) == getattr(xml_frame, field), field
    for field in ("cell", "coords", "forces", "stress"):
        text_values, xml_values = getattr(text_frame, field), getattr(xml_frame, field)
        assert text_values.units == xml_values.units
        np.testing.assert_allclose(text_values.magnitude, xml_values.magnitude)
