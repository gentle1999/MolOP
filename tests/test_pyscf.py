"""PySCF Mole builds, solver phases and the public file, memory, batch and CLI paths."""

from __future__ import annotations

from hashlib import sha256
from pathlib import Path
from shutil import copyfile

import numpy as np
import pytest

from molop import AutoFileParser, AutoMemoryParser, AutoParser
from molop.io.codec_exceptions import FormatMismatchError, ParseError
from molop.io.logic.pyscf.output.frame_parsers._sections import PySCFSections
from molop.io.logic.pyscf.output.locators import check_pyscf_output


DATA = Path(__file__).parent / "test_files" / "pyscf"
WATER = DATA / "water.out"


def _text(stem="water"):
    return (DATA / f"{stem}.out").read_text(encoding="utf-8")


@pytest.mark.parametrize(
    "stem,reference,method,xc,basis,multiplicity,energy",
    [
        ("water", "RHF", "HF", "", "sto-3g", 1, -74.9633190700913),
        ("oh_rohf", "ROHF", "HF", "", "sto-3g", 2, -74.3615619579328),
        ("oh_uhf", "UHF", "HF", "", "sto-3g", 2, -74.3626691947673),
        ("water_rks", "RKS", "DFT", "B3LYP", "6-31g*", 1, -76.4068859315777),
        ("oh_uks", "UKS", "DFT", "PBE0", "sto-3g", 2, -74.5946319011704),
        ("water_df", "RHF", "MP2", "", "sto-3g", 1, -74.9991226743308),
        ("water_cc", "RHF", "CCSD(T)", "", "sto-3g", 1, -75.01310493756512),
        ("water_cisd", "RHF", "CISD", "", "sto-3g", 1, -75.01243946501864),
        ("water_casci", "RHF", "CASCI", "", "sto-3g", 1, -74.9708096848979),
        ("water_casscf", "RHF", "CASSCF", "", "sto-3g", 1, -74.9852121484774),
    ],
)
def test_native_logs(stem, reference, method, xc, basis, multiplicity, energy):
    path = DATA / f"{stem}.out"
    for job in (
        AutoFileParser(path),
        AutoMemoryParser(_text(stem)),
        AutoMemoryParser(path.read_bytes()),
    ):
        assert job.source_format == "pyscfout"
        (frame,) = job
        assert job.calculation.results is frame
        assert job.qm_software == frame.qm_software == "PySCF"
        assert job.qm_software_version == frame.qm_software_version == "2.15.1"
        assert (frame.charge, frame.multiplicity) == (0, multiplicity)
        assert frame.model_chemistry.reference_method == reference
        assert job.method == frame.method == method
        assert job.functional == frame.functional == xc
        assert job.basis_set == frame.basis_set == basis
        assert frame.task_requests[0].task_type == "sp"
        assert frame.energies.total_energy.m_as("hartree") == pytest.approx(energy, abs=1e-11)
        assert frame.status.scf_converged is True
        assert (
            job.status.normal_terminated is frame.status.normal_terminated is job.is_error is None
        )


def test_source_evidence_and_dual_coordinate_columns():
    job = AutoFileParser(WATER, capture_source_evidence=True)
    frame = job[0]
    assert frame.atoms == [8, 1, 1]
    np.testing.assert_allclose(
        frame.coords.m_as("angstrom"), [[0, 0, 0], [0, 0, 0.96], [0.929422, 0, -0.240365]]
    )
    assert frame.coordinate_source == "observed" and frame.frame_role == "single_point"
    assert frame.coordinate_decimal_places == 12
    assert job.resource_request.num_cpu == 1
    assert job.resource_request.memory.m_as("MB") == pytest.approx(4000)
    (segment,) = job.source_segments
    assert segment.scf_status is True and segment.termination_status is None
    assert (
        segment.source_block_sha256
        == frame.source_block_sha256
        == sha256(WATER.read_bytes()).hexdigest()
    )
    observations = {o.source_label: o for o in frame.energies.observations}
    assert observations["converged SCF energy"].quantity_semantics == "total_energy"
    repulsion = observations["Nuclear Repulsion Energy"]
    assert repulsion.quantity_semantics == "component"
    assert repulsion.value.m_as("hartree") == pytest.approx(9.168191822746827)
    assert not AutoMemoryParser(_text())[0].energies.observations
    bohr = AutoMemoryParser(_text("h2_bohr"))[0]
    assert bohr.coords.m_as("bohr")[1, 2] == pytest.approx(1.4)
    assert bohr.model_chemistry.options["point_group"] == "Dooh"
    tagged = AutoMemoryParser(_text("water_explicit"))[0]
    assert tagged.atoms == frame.atoms
    assert tagged.basis_set == "{'O': '6-31g', 'H': 'sto3g'}"
    with pytest.raises(ParseError, match="Inconsistent"):
        AutoMemoryParser(_text().replace("1.814137079582", "1.000000000000"))
    with pytest.raises(ParseError):
        AutoMemoryParser(_text().partition("[INPUT]  3 H")[0])


def test_only_structure_never_indexes_results_or_reads_companions(monkeypatch):
    def unexpected(*args):
        pytest.fail("Structure-only parsing reached the result index")

    monkeypatch.setattr(PySCFSections, "locate", unexpected)
    (frame,) = AutoFileParser(WATER, only_extract_structure=True, sidecars=True)
    assert frame.atoms == [8, 1, 1]
    assert frame.model_chemistry.reference_method == "RHF"
    assert frame.energies is frame.molecular_orbitals is frame.wavefunction is None
    assert frame.status is frame.polarizability is None
    assert not frame.sidecar_sources


def test_molecule_reuse_new_builds_and_scanner_geometry_updates():
    source = _text("water_multi").replace("\n", "\r\n").encode()
    job = AutoMemoryParser(source, capture_source_evidence=True, release_file_content=False)
    first, second = job
    assert [frame.method for frame in job] == ["HF", "DFT"]
    assert second.functional == "PBE0" and not first.functional
    assert first.coordinate_source == "observed" and second.coordinate_source == "inherited"
    np.testing.assert_array_equal(first.coords.m, second.coords.m)
    assert "".join(frame.frame_content for frame in job).encode() == source
    for frame in job:
        span = frame.source_span
        assert (
            sha256(source[span.start_byte : span.end_byte]).hexdigest() == frame.source_block_sha256
        )
    (last,) = AutoMemoryParser(source, only_last_frame=True)
    assert last.energies == second.energies.model_copy(update={"observations": []})
    assert last.atoms == first.atoms
    np.testing.assert_array_equal(last.coords.m, first.coords.m)
    water, hydroxyl = AutoMemoryParser(_text("water_mix"))
    assert water.atoms == [8, 1, 1] and hydroxyl.atoms == [8, 1]
    assert (water.multiplicity, hydroxyl.multiplicity) == (1, 2)
    scan = AutoMemoryParser(_text("water_scans"), capture_source_evidence=True)
    assert len(scan) == 4 and all(f.coordinate_source == "observed" for f in scan)
    np.testing.assert_allclose([f.coords.m[1, 2] for f in scan], [0.96, 0.90, 0.91, 0.93])
    assert all(f.frame_role == "single_point" for f in scan)


def test_ignores_echoed_python_even_with_output_and_error_literals():
    embedded = '''sample = """
#INFO: ******************** input file end ********************
converged SCF energy = -998.0
PySCF version 0.0.0
[INPUT] num. atoms = 72
method = UKS
XC functionals = BLYP
converged SCF energy = -999.0
New geometry
Traceback (most recent call last):
"""'''
    (frame,) = AutoMemoryParser(_text().replace("mf.kernel()", embedded))
    assert frame.method == "HF" and frame.status.normal_terminated is None
    assert frame.energies.total_energy.m == pytest.approx(-74.96331907009)
    for source in (
        "from pyscf import gto, scf\nmf.kernel()",
        "SCF energy = -4.2",
        "PySCF version 2.13",
    ):
        with pytest.raises(FormatMismatchError):
            check_pyscf_output(source)


def test_quiet_restarts_do_not_steal_convergence_or_lose_the_first_result():
    good = _text("water_v3")
    failed = _text("water_v3bad")
    job = AutoMemoryParser(
        "Initialization complete\n" + good + failed + _text(), capture_source_evidence=True
    )
    assert [f.status.scf_converged for f in job] == [True, False, True]
    assert [s.scf_status for s in job.source_segments] == [True, False, True]
    assert [f.method for f in job] == ["SCF", "SCF", "HF"]
    assert [len(f.atoms) for f in job] == [0, 0, 3]
    assert job[1].energies.total_energy.m == pytest.approx(-74.9128285136286)


def test_partial_last_molecule_cannot_claim_the_previous_wavefunction(tmp_path):
    path = tmp_path / "unfinished.out"
    path.write_text(_text() + _text("oh_uhf").partition("[INPUT]  2 H")[0], encoding="utf-8")
    copyfile(WATER.with_suffix(".molden"), path.with_suffix(".molden"))
    job = AutoFileParser(path, sidecars=True, capture_source_evidence=True)
    assert [s.frame_count for s in job.source_segments] == [1, 0]
    assert job.status.scf_converged is None and job[0].status.scf_converged is True
    assert job[0].wavefunction is None and not job[0].sidecar_sources


def test_cation_ghost_and_unrecognized_atom():
    (cation,) = AutoFileParser(DATA / "water_cation.out", sidecars=True)
    assert cation.charge == 1 and cation.multiplicity == 2
    assert cation.wavefunction.electron_count == 9
    (ghost,) = AutoMemoryParser(_text("ghost"))
    assert ghost.atoms == [8, 1, 1]
    assert len(ghost.molecular_orbitals) == 8
    assert ghost.charge_spin_populations is None
    with pytest.raises(ParseError, match="Unknown PySCF atom"):
        AutoMemoryParser(_text().replace("[INPUT]  1 O", "[INPUT]  1 Qa"))


def test_sparse_output_and_unfinished_solver():
    (minimal,) = AutoMemoryParser(_text("water_v3"), capture_source_evidence=True)
    assert not minimal.atoms and minimal.coords.size == 0
    assert minimal.method == "SCF" and minimal.model_chemistry.reference_method is None
    assert not minimal.basis_set and minimal.status.scf_converged is True
    assert minimal.energies.total_energy.m == pytest.approx(-74.9633190700913)
    assert minimal.molecular_orbitals is None
    (levels,) = AutoMemoryParser(_text("water_an3"))
    assert not levels.atoms and len(levels.molecular_orbitals) == 7
    assert levels.charge_spin_populations is None
    (partial,) = AutoMemoryParser(_text().partition("converged SCF energy")[0])
    assert partial.atoms == [8, 1, 1] and partial.status.scf_converged is None
    assert partial.is_error is partial.energies is partial.molecular_orbitals is None
    # A HOMO/LUMO line in the last SCF iteration does not report the MO table.
    (plain,) = AutoMemoryParser(_text("water_min"))
    assert plain.molecular_orbitals is None and plain.energies is not None


@pytest.mark.parametrize(
    "name,scf,terminated,energy",
    [
        ("water_nonconv", False, None, -74.9128285136286),
        ("water_fail", True, False, -74.9633190700913),
        ("water_cc_bad", True, None, -75.0084551083372),
    ],
)
def test_iteration_limits_and_script_failures(name, scf, terminated, energy):
    job = AutoMemoryParser(_text(name), capture_source_evidence=True)
    (segment,) = job.source_segments
    (frame,) = job
    assert job.status.scf_converged is segment.scf_status is frame.status.scf_converged is scf
    assert (
        job.status.normal_terminated
        is segment.termination_status
        is frame.status.normal_terminated
        is terminated
    )
    assert frame.energies.total_energy.m == pytest.approx(energy, abs=1e-11)
    if name == "water_cc_bad":
        assert frame.model_chemistry.options["post_scf_converged"] is False
    else:
        assert job.is_error is frame.is_error is True


def test_correlation_energies_scaled_alternatives_and_continuum():
    (mp2,) = AutoMemoryParser(_text("water_df"), capture_source_evidence=True)
    assert mp2.model_chemistry.auxiliary_basis_set == "def2-svp-jkfit"
    assert mp2.energies.mp2_energy == mp2.energies.electronic_energy
    assert mp2.energies.reference_energy.m == pytest.approx(-74.9634059613705)
    assert any(
        o.source_label == "E(SCS-DFRMP2)" and o.value.m == pytest.approx(-75.0044954249411)
        for o in mp2.energies.observations
    )
    for name in ("water_cc", "old_water_cc"):
        (cc,) = AutoMemoryParser(_text(name), capture_source_evidence=True)
        assert cc.qm_software_version == ("2.8.0" if name.startswith("old_") else "2.15.1")
        assert cc.energies.ccsd_energy.m == pytest.approx(-75.01303708032981, abs=1e-11)
        assert cc.energies.ccsd_t_energy.m == pytest.approx(-75.01310493756512, abs=1e-11)
        assert cc.model_chemistry.options["post_scf_converged"] is True
        assert any(
            o.quantity_semantics == "correlation_correction"
            and o.source_label == "CCSD(T) correction"
            for o in cc.energies.observations
        )
    (partial,) = AutoMemoryParser(_text("water_cc").partition("CCSD converged")[0])
    assert (
        partial.method == "CCSD"
        and partial.energies.ccsd_energy is partial.energies.electronic_energy is None
    )
    assert partial.energies.reference_energy.m == pytest.approx(-74.9633190700913)
    (solvated,) = AutoMemoryParser(_text("water_pcm"))
    assert solvated.solvent.solvent_model == "PCM"
    assert solvated.solvent.solvent_epsilon == pytest.approx(78.3553)


@pytest.mark.parametrize("workers", [1, 2])
def test_shared_extensions_in_mixed_batch(workers):
    paths = [
        WATER,
        DATA.parent / "psi4" / "water_hf.out",
        DATA.parent / "qchem" / "water_mp2.out",
        DATA.parent / "wavefunction" / "ion.out",
        DATA / "oh_uhf.out",
    ]
    report = AutoParser(paths, n_jobs=workers, sidecars=True, return_report=True)
    assert not report.failures
    assert [report.batch[p].source_format for p in paths] == [
        "pyscfout",
        "psi4out",
        "qchemout",
        "orcaout",
        "pyscfout",
    ]
    assert report.batch[WATER][0].wavefunction.source_format == "molden"


def test_pyscf_new_geometry_trailing_spaces_keep_each_step():
    text = _text("water_opt_freq")
    padded = text.replace("New geometry\n", "New geometry \t\r\n")
    job = AutoMemoryParser(padded)
    reference = AutoMemoryParser(text)
    assert len(job) == len(reference) > 2
    for actual, expected in zip(job, reference, strict=True):
        np.testing.assert_array_equal(actual.coords.m, expected.coords.m)
        assert actual.energies == expected.energies


@pytest.mark.parametrize("count", ["***", "3.5", "-1", "0", ""])
def test_pyscf_bad_atom_count_cannot_turn_a_partial_geometry_into_a_quiet_log(count):
    source = _text().replace("num. atoms = 3", f"num. atoms = {count}")
    source = source.replace("[INPUT]  2 H", "[INPUT] ?? H")
    with pytest.raises(ParseError, match="atom count"):
        AutoMemoryParser(source)


@pytest.mark.parametrize("line", ["charge =", "spin (= nelec alpha-beta = 2S) ="])
@pytest.mark.parametrize("value", ["-1.2", "+3D2", "-2_0", "nan", "1bad", ""])
def test_pyscf_damaged_state_does_not_become_a_different_integer(line, value):
    source = _text().replace(f"[INPUT] {line} 0", f"[INPUT] {line}\t{value}")
    with pytest.raises(ParseError, match="PySCF"):
        AutoMemoryParser(source)


def test_pyscf_signed_state_after_tab_separators():
    source = _text().replace("[INPUT] charge = 0", "[INPUT] charge =\t-1")
    source = source.replace("2S) = 0", "2S) =\t-1")
    job = AutoMemoryParser(source)
    assert (job[0].charge, job[0].multiplicity) == (-1, 2)


@pytest.mark.parametrize("value", ["", "1e+", "1e999", "nan"])
def test_pyscf_missing_quiet_energy_does_not_create_an_empty_frame(value):
    source = _text("water_v3") + f"converged SCF energy = {value}\n"
    job = AutoMemoryParser(source, capture_source_evidence=True)
    assert len(job) == 1
    assert [segment.frame_count for segment in job.source_segments] == [1, 0]
    assert job[0].energies.total_energy.m == pytest.approx(-74.9633190700913)
    assert job.calculation.results is None


def test_pyscf_corrupt_resource_setting_preserves_results():
    text = _text().replace("max_memory 4000 MB", "max_memory 1e999 MB")
    frame = AutoMemoryParser(text)[0]
    assert frame.resource_request.memory is None
    assert frame.resource_request.num_cpu == 1
    assert frame.energies.total_energy.m == pytest.approx(-74.9633190700913)
