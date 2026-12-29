"""Native Psi4 outputs generated with the inputs in tests/test_files/psi4."""

from __future__ import annotations

from hashlib import sha256
from pathlib import Path
from shutil import copyfile

import numpy as np
import pytest

from molop import AutoFileParser, AutoMemoryParser, AutoParser
from molop.io.codec_exceptions import ParseError


DATA = Path(__file__).parent / "test_files" / "psi4"
HF = DATA / "water_hf.out"
OPT_FREQ = DATA / "water_optfreq.out"


def _text(path: Path) -> str:
    return path.read_text(encoding="utf-8")


@pytest.mark.parametrize(
    "name,reference,method,functional,basis,multiplicity,energy",
    [
        ("water_hf", "RHF", "HF", "", "STO-3G", 1, -74.96242341322915),
        ("oh_uhf", "UHF", "HF", "", "STO-3G", 2, -74.36266919481545),
        ("oh_rohf", "ROHF", "HF", "", "STO-3G", 2, -74.36156195798031),
        ("oh_uks", "UKS", "DFT", "PBE0", "6-31G", 2, -75.62696899372355),
        ("water_cp_dft", "RKS", "DFT", "B3LYP", "6-31G*", 1, -76.40852911787358),
        ("water_b2plyp", "RKS", "DFT", "B2PLYP", "STO-3G", 1, -75.2099015685793),
        ("water_cp_mp2", "RHF", "MP2", "", "STO-3G", 1, -74.99763600970697),
        ("water_cp_cc", "RHF", "CCSD(T)", "", "STO-3G", 1, -75.01142088938248),
    ],
)
def test_single_points(name, reference, method, functional, basis, multiplicity, energy):
    path = DATA / f"{name}.out"
    for job in (
        AutoFileParser(path),
        AutoMemoryParser(_text(path)),
        AutoMemoryParser(path.read_bytes()),
    ):
        assert job.source_format == "psi4out" and len(job) == 1
        frame = job.calculation.results
        assert frame is job[0]
        assert job.qm_software == frame.qm_software == "Psi4"
        assert job.qm_software_version == frame.qm_software_version == "1.11"
        assert (frame.charge, frame.multiplicity) == (0, multiplicity)
        assert frame.model_chemistry.reference_method == reference
        assert frame.method == job.method == method
        assert frame.functional == job.functional == functional
        assert frame.basis_set == job.basis_set == basis
        assert frame.task_requests[0].task_type == "sp"
        assert frame.energies.total_energy.m_as("hartree") == pytest.approx(energy, abs=1e-11)
        assert frame.status.normal_terminated is frame.status.scf_converged is True


def test_hf_geometry_resources_properties_and_evidence():
    job = AutoFileParser(HF, capture_source_evidence=True)
    frame = job[0]
    assert frame.frame_role == "single_point"
    assert frame.atoms == [8, 1, 1] and frame.coordinate_source == "observed"
    np.testing.assert_allclose(
        frame.coords.m_as("angstrom"),
        [[0, 0, -0.065470200874], [0, -0.753, 0.519529799126], [0, 0.753, 0.519529799126]],
    )
    np.testing.assert_allclose(
        frame.atomic_masses.m_as("amu"), [15.99491461957, 1.00782503223, 1.00782503223]
    )
    np.testing.assert_allclose(
        frame.rotation_constants.m_as("MHz"), [824965.39914, 442193.25132, 287883.55108]
    )
    assert job.resource_request.num_cpu == 1
    assert job.resource_request.memory.m_as("MiB") == 476
    assert job.wall_time.m_as("s") == 0.30 and job.cpu_time.m_as("s") == pytest.approx(0.27)
    assert job.cpu_time_source == "observed"
    (segment,) = job.source_segments
    assert segment.termination_status is segment.scf_status is True
    assert segment.source_block_sha256 == sha256(HF.read_bytes()).hexdigest()
    assert frame.energies.observations[0].source_label == "RHF Final Energy"
    assert frame.energies.reference_energy == frame.energies.total_energy
    mo = frame.molecular_orbitals
    assert mo.orbital_basis == "shared_spatial"
    assert mo.total_occupancies == [2, 2, 2, 2, 2, 0, 0]
    assert mo.HOMO_id == mo.beta_HOMO_id == 4
    assert mo.alpha_energies.m_as("hartree")[4] == -0.391653
    assert frame.wavefunction is None and not mo.coefficients
    populations = frame.charge_spin_populations
    assert populations["mulliken_charges"].values == [-0.3695, 0.18475, 0.18475]
    assert populations["lowdin_charges"].values[0] == -0.25516
    orders = frame.bond_orders
    assert orders["mayer_bond_order"].values[0, 1] == pytest.approx(0.95343591709348)
    assert orders["wiberg_bond_order"].values[1, 0] == pytest.approx(0.98312438813837)
    np.testing.assert_allclose(
        frame.polarizability.dipole.m_as("debye"), [0, 0, 1.73194478], atol=1e-8
    )
    np.testing.assert_allclose(
        frame.polarizability.quadrupole.m_as("debye*angstrom"),
        [-6.09125123, -4.36574491, -5.21190963, 0, 0, 0],
        atol=1e-8,
    )


def test_spin_occupation_and_reported_spin_density():
    uhf = AutoFileParser(DATA / "oh_uhf.out")[0]
    assert uhf.total_spin.spin_square == pytest.approx(0.7532619423)
    assert uhf.charge_spin_populations["mulliken_spins"].values == [1.06976, -0.06976]
    alpha_beta = uhf.molecular_orbitals
    spatial = AutoFileParser(DATA / "oh_rohf.out")[0].molecular_orbitals
    assert alpha_beta.orbital_basis == "spin_resolved" and spatial.orbital_basis == "shared_spatial"
    assert alpha_beta.HOMO_id == spatial.HOMO_id == 4
    assert alpha_beta.beta_HOMO_id == spatial.beta_HOMO_id == 3
    assert spatial.total_occupancies == [2, 2, 2, 2, 1, 0]
    fractional = AutoFileParser(DATA / "water_fract.out")[0].molecular_orbitals
    assert fractional.alpha_occupancies == [1, 1, 1, 1, 0.5, 0, 0]
    assert sum(fractional.beta_occupancies) == 5


def test_correlated_and_double_hybrid_totals_are_method_specific():
    cc = AutoFileParser(DATA / "water_cp_cc.out", capture_source_evidence=True)[0].energies
    assert cc.reference_energy.m_as("hartree") == pytest.approx(-74.96242341322915, abs=1e-11)
    assert cc.mp2_energy.m_as("hartree") == pytest.approx(-74.99764724421857, abs=1e-11)
    assert cc.ccsd_energy.m_as("hartree") == pytest.approx(-75.01135452285777, abs=1e-11)
    assert cc.total_energy == cc.ccsd_t_energy
    assert any(o.quantity_semantics == "correlation_correction" for o in cc.observations)
    mp2 = AutoFileParser(DATA / "water_cp_mp2.out")[0]
    assert mp2.basis_set == "STO-3G" and mp2.model_chemistry.auxiliary_basis_set == "(STO-3G AUX)"
    assert mp2.energies.total_energy == mp2.energies.mp2_energy
    double = AutoFileParser(DATA / "water_b2plyp.out")[0].energies
    assert double.mp2_energy.m_as("hartree") == pytest.approx(-75.24221402298664, abs=1e-11)
    assert double.reference_energy.m_as("hartree") == pytest.approx(-75.1979503868122, abs=1e-11)
    assert double.total_energy != double.mp2_energy


def test_two_scaled_variants_in_one_process_have_distinct_results():
    job = AutoFileParser(DATA / "water_scsnorm.out", capture_source_evidence=True)
    assert [s.frame_count for s in job.calculation.stages] == [1, 1]
    assert [f.method for f in job] == ["MP2", "SCS-MP2"]
    assert [f.qm_software_version for f in job] == ["1.11", "1.11"]
    assert job[0].energies.total_energy == job[0].energies.mp2_energy
    assert job[1].energies.total_energy.m_as("hartree") == pytest.approx(
        -75.00295072619815, abs=1e-11
    )
    assert job[1].energies.mp2_energy.m_as("hartree") == pytest.approx(
        -74.99764724421854, abs=1e-11
    )
    assert job[0].status.normal_terminated is None and job[1].status.normal_terminated is True


def test_optking_then_analytic_frequency_crlf_spans_and_only_last():
    source = _text(OPT_FREQ).replace("\n", "\r\n").encode()
    job = AutoMemoryParser(source, capture_source_evidence=True, release_file_content=False)
    assert [s.task_types for s in job.source_segments] == [["opt"], ["freq"]]
    assert [s.frame_count for s in job.source_segments] == [5, 1]
    assert [f.frame_role for f in job] == [
        "initial",
        "intermediate",
        "intermediate",
        "intermediate",
        "terminal",
        "terminal",
    ]
    assert "".join(f.frame_content for f in job).encode() == source
    for f in job:
        span = f.source_span
        assert sha256(source[span.start_byte : span.end_byte]).hexdigest() == f.source_block_sha256
    np.testing.assert_allclose(
        [f.energies.total_energy.m_as("hartree") for f in job],
        [
            -74.9624234132,
            -74.9658049985,
            -74.9658830404,
            -74.9659009616,
            -74.9659011922,
            -74.9659011922,
        ],
        rtol=0,
        atol=1e-10,
    )
    assert job[0].force_source_field == "-Total Gradient:"
    assert job[0].force_transformation == "Negated Cartesian gradient"
    assert job[0].forces.m_as("hartree/bohr")[0, 2] == pytest.approx(-0.067740905743)
    first = job[0].geometry_optimization_status
    assert first.max_force_threshold.m_as("hartree/bohr") == pytest.approx(0.0003)
    assert (
        first.source_converged["max_force"] is False and first.source_converged["rms_force"] is None
    )
    assert job[-2].geometry_optimization_status.geometry_optimized
    assert job[-1].geometry_optimization_status is None
    assert job[-1].forces.m_as("hartree/bohr")[1, 1] == pytest.approx(5.111624e-6)
    assert job.cpu_time.m_as("s") == pytest.approx(0.69)
    assert job.wall_time.m_as("s") == pytest.approx(1.12)
    final = AutoMemoryParser(source, only_last_frame=True, capture_source_evidence=True)
    assert len(final) == 1 and final.source_segments[0].segment_index == 1
    assert final[0].source_span == job[-1].source_span
    assert final[0].source_span.end_byte == len(source)
    np.testing.assert_allclose(final[0].coords.m, job[-1].coords.m)
    assert final[0].hessian.shape == (9, 9)


def test_hessian_ir_modes_and_thermochemistry():
    frame = AutoFileParser(OPT_FREQ, only_last_frame=True)[0]
    hessian = frame.hessian.m_as("hartree/bohr**2")
    np.testing.assert_allclose(hessian, hessian.T, atol=1e-9)
    assert hessian[2, 2] == pytest.approx(0.63488633360966)
    assert hessian[2, 8] == pytest.approx(-0.31744316680503)
    modes = frame.vibrations
    assert modes.source_mode_indices == [7, 8, 9] and modes.mass_weighting == "not_mass_weighted"
    np.testing.assert_allclose(modes.frequencies.m_as("1/cm"), [2170.0369, 4139.9617, 4391.0368])
    np.testing.assert_allclose(modes.reduced_masses.m_as("amu"), [1.0785, 1.0491, 1.0774])
    np.testing.assert_allclose(
        modes.force_constants.m_as("millidyne/angstrom"), [2.9923, 10.5939, 12.2390]
    )
    np.testing.assert_allclose(modes.IR_intensities.m_as("km/mol"), [7.2378, 44.2858, 29.9709])
    np.testing.assert_allclose(modes.vibration_modes[0].m_as("bohr")[1], [0, 0.45, 0.54])
    thermo = frame.thermal_informations
    assert thermo.source_program == "Psi4" and thermo.entropy_model == "RRHO"
    assert frame.temperature.m_as("K") == 298.15 and frame.pressure.m_as("Pa") == 101325
    assert thermo.rotational_symmetry_number == 2
    assert thermo.S.m_as("cal/mol/K") == pytest.approx(45.281)
    assert thermo.C_V.m_as("cal/mol/K") == pytest.approx(5.968)
    assert thermo.translational_enthalpy.m_as("hartree/particle") == pytest.approx(0.00236046)
    np.testing.assert_allclose(
        thermo.vibrational_temperatures.m_as("K"), [3122.2, 5956.4832, 6317.7243]
    )
    for key, number in {
        "ZPVE": 0.02437875,
        "U_0": -74.94152244,
        "TCE": 0.02721159,
        "U_T": -74.93868961,
        "TCH": 0.02815577,
        "H_T": -74.93774542,
        "TCG": 0.00664108,
        "G_T": -74.95926012,
    }.items():
        assert getattr(thermo, key).m_as("hartree/particle") == pytest.approx(number, abs=1e-9)


def test_gradients_in_finite_differences_are_not_optimization_frames():
    path = DATA / "h2_fd.out"
    job = AutoFileParser(path, capture_source_evidence=True)
    (frame,) = job
    assert len(job.source_segments) == 1
    assert frame.task_requests[0].task_type == "freq"
    assert frame.energies.total_energy.m_as("hartree") == pytest.approx(
        -1.116759307378158, abs=1e-12
    )
    assert frame.forces.m_as("hartree/bohr")[0, 2] == pytest.approx(0.027679601027)
    assert job.cpu_time is None and job.wall_time.m_as("s") == 1.74
    assert frame.hessian is None
    np.testing.assert_allclose(
        frame.vibrations.frequencies.m_as("cm^-1"), [1018.9573, 1018.9573, 5040.5473]
    )
    partial = _text(path).partition("FiniteDifference Results")[0]
    interrupted = AutoMemoryParser(partial)
    assert interrupted[0].vibrations is None and interrupted.status.normal_terminated is None
    assert interrupted[0].energies.total_energy == frame.energies.total_energy
    restart = AutoMemoryParser(partial + "\n" + _text(HF), capture_source_evidence=True)
    assert [s.termination_status for s in restart.source_segments] == [None, True]
    assert [f.atoms for f in restart] == [[1, 1], [8, 1, 1]]


def test_projection_gradient_cannot_supply_missing_hessian_scf_results():
    text = _text(OPT_FREQ).rpartition("@RHF iter SAD")[0]
    frame = AutoMemoryParser(text, only_last_frame=True)[0]
    assert frame.status.scf_converged is frame.status.normal_terminated is None
    assert frame.energies is frame.molecular_orbitals is frame.hessian is None
    assert frame.forces is not None


def test_tddft_excited_state_summary_and_configurations():
    frame = AutoFileParser(DATA / "water_td.out")[0]
    (request,) = frame.excited_state_requests
    assert request.family == "TDDFT" and request.nroots == 3 and request.singlets
    assert not request.triplets and request.options["tda"] is False
    states = frame.electronic_states.states
    assert [s.root for s in states] == [1, 2, 3]
    np.testing.assert_allclose(
        [s.excitation_energy.m_as("eV") for s in states], [11.78509, 14.08803, 14.60921]
    )
    assert [s.oscillator_strength for s in states] == [0.0024, 0, 0.0643]
    assert states[0].energy.m_as("hartree") == pytest.approx(-74.87832, abs=1e-6)
    assert states[0].multiplicity == 1 and states[0].irrep == "A"
    (transition,) = states[0].configurations
    assert transition.orbital_indices == [4, 5] and transition.amplitude_type == "X"
    assert transition.coefficient == pytest.approx(1.001144)
    assert frame.energies.total_energy.m_as("hartree") == pytest.approx(-75.311413657, abs=1e-9)


@pytest.mark.parametrize(
    "stem,scf,terminated,energy",
    [
        ("water_nonconv", False, False, None),
        ("water_max", False, True, -74.9134811),
        ("water_optmax", True, False, -74.965804998),
    ],
)
def test_scf_driver_and_optimization_status_are_independent(stem, scf, terminated, energy):
    job = AutoFileParser(DATA / f"{stem}.out", capture_source_evidence=True)
    frame = job[-1]
    (segment,) = job.source_segments
    assert job.status.scf_converged is segment.scf_status is frame.status.scf_converged is scf
    assert (
        job.status.normal_terminated
        is segment.termination_status
        is frame.status.normal_terminated
        is terminated
    )
    assert job.is_error
    if energy is None:
        assert frame.energies is frame.molecular_orbitals is None
    else:
        assert frame.energies.total_energy.m_as("hartree") == pytest.approx(energy, abs=1e-9)
    if stem == "water_optmax":
        assert len(job) == 2 and job.geometry_optimization_status.geometry_optimized is False


@pytest.mark.parametrize("only_last", [True, False])
def test_second_call_fails_before_structure_without_inheriting_first_result(tmp_path, only_last):
    path = copyfile(DATA / "water_fail.out", tmp_path / "water.out")
    copyfile(HF.with_suffix(".fchk"), path.with_suffix(".fchk"))
    job = AutoFileParser(
        path, only_last_frame=only_last, capture_source_evidence=True, sidecars=True
    )
    assert [s.frame_count for s in job.calculation.stages] == [1, 0]
    assert job.calculation.results is None and len(job.calculation.sources) == 1
    assert job.status.normal_terminated is False and job.status.scf_converged is None
    assert job[0].status.scf_converged and job[0].status.normal_terminated is None
    assert not job[0].sidecar_sources and job[0].wavefunction is None


def test_psiapi_without_banner_bohr_geometry_and_guess_calculation():
    path = DATA / "h2_scf.out"
    text = _text(path)
    frame = AutoMemoryParser(text[text.index("Scratch directory:") :])[0]
    assert frame.qm_software == "Psi4" and frame.atoms == [1, 1]
    np.testing.assert_allclose(frame.coords.m_as("bohr")[:, 2], [-0.7, 0.7])
    guess = AutoFileParser(DATA / "water_sad.out", capture_source_evidence=True)
    assert len(guess) == 1 and guess.basis_set == "6-31G"
    assert guess[0].energies.total_energy.m_as("hartree") == pytest.approx(
        -75.98391780188351, abs=1e-11
    )
    assert all(o.value.m_as("hartree") < -75 for o in guess[0].energies.observations)


def test_echoed_input_is_data_and_truncation_does_not_create_results(tmp_path):
    sentinel = tmp_path / "unexpected"
    source = _text(HF).replace(
        "memory 500 MB",
        f"open({str(sentinel)!r}, 'w')\n"
        'print("""\n  @RHF Final Energy: -999\n  SCF\n  *** Psi4 encountered an error\n""")',
    )
    job = AutoMemoryParser(source, capture_source_evidence=True)
    assert job.status.normal_terminated and not sentinel.exists() and len(job) == 1
    assert all(o.value.m_as("hartree") > -100 for o in job[0].energies.observations)
    with pytest.raises(ParseError):
        AutoMemoryParser(source.partition("1.007825032230")[0])
    partial = AutoMemoryParser(source.partition("7A      0.746164")[0])
    assert partial[0].molecular_orbitals is partial[0].energies is None
    assert partial.status.normal_terminated is None


def test_legacy_displacement_order_and_thermochemical_labels():
    reference = _text(DATA / "h2_scf.out")
    header, _, body = reference.partition("Scratch directory:")
    first = body.partition("Psi4 stopped on:")[0].replace("0.700000000000", "0.750000000000")
    old = (
        header
        + " // Loading displacement 1 of 2 //\n"
        + first
        + " // Loading displacement 2 of 2 //\n"
        + body.partition("Psi4 stopped on:")[0]
        + """
    Irrep      Harmonic Frequency
                   (cm-1)
    -----------------------------------
       Ag          4800.1234i
    -----------------------------------
    Normal Modes (non-mass-weighted).
    Frequencies in cm^-1; force constants in au.
    Frequency: 4800.12i
    Force constant: 0.44
       X    Y    Z    mass
    H 0.0 0.0 -0.7 1.007825
    H 0.0 0.0  0.7 1.007825
    ==> Inputs to Thermochemistry <==
    Temperature: 300.00 [K]
    Pressure: 100000.00 [Pa]
    ==> Energy Analysis <==
    Correction ZPE    0.0123 [Eh]
    Total ZPE, Electronic energy at 0 [K]   -1.1044 [Eh]
    Translational H  0.0024 [Eh]
    *** Psi4 exiting successfully
    """
    )
    (frame,) = AutoMemoryParser(old)
    np.testing.assert_allclose(frame.coords.m_as("bohr")[:, 2], [-0.7, 0.7])
    assert frame.vibrations.reported_imaginary == [True]
    assert frame.vibrations.frequencies.m_as("1/cm")[0] == -4800.1234
    assert frame.vibrations.vibration_modes[0].m_as("bohr")[0, 2] == pytest.approx(-0.7)
    assert frame.thermal_informations.ZPVE.m_as("hartree/particle") == pytest.approx(0.0123)
    assert frame.thermal_informations.U_0.m_as("hartree/particle") == pytest.approx(-1.1044)
    with pytest.raises(ParseError):
        AutoMemoryParser(header + " // Loading displacement 1 of 2 //\n" + first)


def test_malformed_matrices_and_incomplete_spectra_do_not_invalidate_geometry():
    text = _text(OPT_FREQ).replace("0.21630639975984", "0.91630639975984", 1)
    # Remove one printed frequency without changing the mode indices.
    text = text.replace("4139.9617", "*********")
    frame = AutoMemoryParser(text, only_last_frame=True)[0]
    assert frame.hessian is frame.vibrations is None
    assert frame.forces is not None and frame.thermal_informations is not None


def test_structure_only_and_absent_tables_skip_property_phases(monkeypatch):
    from molop.io.logic.psi4.output.frame_parsers import Psi4FileFrameParser as parser

    def unexpected(*args, **kwargs):
        pytest.fail("attempted to decode an unrequested table")

    for name in (
        "thermochemistry",
        "electronic_states",
        "vibrations",
        "derivatives",
        "optimization",
        "printed_orbitals",
    ):
        monkeypatch.setattr(parser, name, unexpected)
    assert AutoFileParser(HF)[0].energies is not None
    monkeypatch.setattr(parser.Psi4Sections, "locate", unexpected)
    monkeypatch.setattr(parser, "job_status", unexpected)
    for path in (HF, HF.with_suffix(".fchk"), OPT_FREQ):
        job = AutoFileParser(
            path,
            only_last_frame=True,
            only_extract_structure=True,
            sidecars=True,
            capture_source_evidence=True,
            total_charge=1,
            total_multiplicity=2,
        )
        (frame,) = job
        assert frame.atoms == [8, 1, 1] and (frame.charge, frame.multiplicity) == (1, 2)
        assert (
            frame.energies is frame.molecular_orbitals is frame.status is frame.wavefunction is None
        )
        assert not frame.sidecar_sources


@pytest.mark.parametrize("workers", [1, 2])
def test_batch_shared_extensions_and_grouped_checkpoints(workers):
    paths = [
        HF,
        HF.with_suffix(".fchk"),
        DATA / "oh_uhf.out",
        DATA.parent / "qchem" / "water_mp2.out",
        DATA.parent / "wavefunction" / "ion.out",
    ]
    report = AutoParser(paths, n_jobs=workers, sidecars=True, return_report=True)
    assert not report.failures
    batch = report.batch
    assert [batch[path].source_format for path in paths] == [
        "psi4out",
        "psi4fchk",
        "psi4out",
        "qchemout",
        "orcaout",
    ]
    assert len(batch.calculations) == 4


@pytest.mark.parametrize(
    "filename,cut,reference",
    [
        ("water_cp_cc.out", "* CCSD(T) total energy", -74.96242341322915),
        ("water_b2plyp.out", "@Final double-hybrid DFT total energy", -75.1979503868122),
    ],
)
def test_missing_method_total_preserves_observed_lower_levels(filename, cut, reference):
    frame = AutoMemoryParser(_text(DATA / filename).partition(cut)[0])[0]
    energies = frame.energies
    assert energies.electronic_energy is None
    assert energies.reference_energy.m_as("hartree") == pytest.approx(reference, abs=1e-11)
    assert energies.mp2_energy is not None and frame.status.normal_terminated is None


def test_old_cartesian_gradient_after_symmetry_adapted_forces():
    text = (
        _text(DATA / "h2_scf.out").partition("Psi4 stopped on:")[0]
        + """
    Forces are for mass-weighted, symmetry-adapted cartesians (in au).
    Coord    Energy(-)   Energy(+)    Force
      0      -1.0         -1.1       0.125
    Gradient written.
    -------------------------------------------------------------
    Irrep: 1 Size: 2 x 3
          1         2         3
    1     0.00      0.00     -1.25D-02
    2     0.00      0.00      1.25D-02
    *** Psi4 exiting successfully
    """
    )
    frame = AutoMemoryParser(text, capture_source_evidence=True)[0]
    assert frame.task_requests[0].task_type == "gradient"
    np.testing.assert_allclose(frame.forces.m_as("hartree/bohr")[:, 2], [0.0125, -0.0125])
    assert frame.force_source_field == "Gradient written."
    assert AutoMemoryParser(text.replace("Size: 2", "Size: 3"))[0].forces is None


def test_analytic_frequency_in_legacy_thermochemistry_inputs_at_two_temperatures():
    table = """
  ==> Inputs to Thermochemistry <==
  Temperature: 298.15 [K]
  Pressure: 101325.00 [Pa]
  No.    Vib. Freq. [cm^-1]      Vib. Temp. [K]
   1         2170.037             3122.200
   2         4139.962             5956.483
   3         4391.037             6317.724

  ==> Energy Analysis <==
  Total G, Free enthalpy at  298.15 [K]   -74.95926012 [Eh]
    """
    body = _text(HF).partition("Psi4 stopped on:")[0]
    frame = AutoMemoryParser(
        body + table + table.replace("298.15", "400.00").replace("-74.95926012", "-74.96")
    )[0]
    assert frame.task_requests[0].task_type == "freq"
    np.testing.assert_allclose(
        frame.vibrations.frequencies.m_as("1/cm"), [2170.037, 4139.962, 4391.037]
    )
    assert frame.temperature.m_as("K") == 298.15
    assert frame.thermal_informations.G_T.m_as("hartree/particle") == pytest.approx(
        -74.95926012, abs=1e-9
    )
    (variant,) = frame.thermal_variants
    assert variant.temperature.m_as("K") == 400
    assert variant.G_T.m_as("hartree/particle") == pytest.approx(-74.96, abs=1e-9)
    np.testing.assert_allclose(
        variant.vibrational_temperatures.m_as("K"), [3122.2, 5956.483, 6317.724]
    )


def test_optking_irc_retains_trials_and_only_marks_confirmed_points():
    path = DATA / "per_irc.out"
    job = AutoFileParser(path, capture_source_evidence=True)
    assert len(job) == 13 and job.source_segments[0].task_types == ["irc"]
    assert [i for i, f in enumerate(job) if f.path_point is not None] == [3, 8, 12]
    assert [f.path_point.step for f in job.path_frames] == [1, 2, 3]
    for f in job.path_frames:
        assert f.path_point.converged and f.path_point.direction == -1
        assert f.path_point.path_length is None
    # The separate OptKing progress report gives the accepted energies.
    np.testing.assert_allclose(
        [f.energies.total_energy.m_as("hartree") for f in job.path_frames],
        [-148.749054966847, -148.750778198790, -148.751675690302],
        atol=1e-10,
        rtol=0,
    )
    last = AutoFileParser(path, only_last_frame=True)
    assert len(last.path_frames) == 1 and last[0].path_point.step == 3
    text = _text(path).partition("Final optimized geometry and variables:")[0]
    partial = AutoMemoryParser(text.replace("\n", "\r\n"))
    assert [f.path_point.step for f in partial.path_frames] == [1, 2]
    assert partial[-1].path_point is None


def test_old_optking_explicit_irc_point_and_wrong_energy():
    body = _text(HF).partition("Psi4 stopped on:")[0]
    report = """
@IRC  **** Point -3 on IRC path is optimized ****
@IRC    Final energy:           -74.9624234132291
@IRC    Arc path distance:         0.5791
@IRC    Linear path distance:      0.4834
"""
    (frame,) = AutoMemoryParser(body + report)
    assert frame.path_point.direction == -1 and frame.path_point.step == 3
    assert frame.path_point.path_length == 0.5791 and frame.path_point.displacement == 0.4834
    assert AutoMemoryParser(body + report.replace("-74.962", "-74.999"))[0].path_point is None


def test_mp4_intermediates_and_fci_are_distinct_from_the_reference():
    mp4 = AutoFileParser(DATA / "ex_mp4.out", capture_source_evidence=True)[0]
    assert mp4.method == "MP4" and mp4.energies.mp4_energy == mp4.energies.total_energy
    assert mp4.energies.mp4_energy.m_as("hartree") == pytest.approx(-76.119185080559, abs=1e-11)
    assert any(
        o.method == "MP4(SDQ)" and o.quantity_semantics == "total_energy"
        for o in mp4.energies.observations
    )
    fci = AutoFileParser(DATA / "water_fci.out")[0]
    assert fci.method == "FCI"
    assert fci.energies.total_energy.m_as("hartree") == pytest.approx(
        -75.011468709971680, abs=1e-11
    )
    assert fci.energies.reference_energy.m_as("hartree") == pytest.approx(
        -74.96242341322915, abs=1e-11
    )


def test_eom_ccsd_converged_roots_and_largest_configurations():
    frame = AutoFileParser(DATA / "water_eom.out")[0]
    (request,) = frame.excited_state_requests
    assert request.family == "EOM-CCSD" and request.nroots == 2
    first, second = frame.electronic_states
    assert first.root == 1 and second.root == 2
    assert first.method == "EOM-CCSD" and first.oscillator_strength is None
    assert first.energy.m_as("hartree") == pytest.approx(-74.549771732685, abs=1e-10)
    assert first.excitation_energy.m_as("hartree") == pytest.approx(0.4615827902, abs=1e-9)
    assert frame.energies.electronic_energy == frame.energies.ccsd_energy
    assert first.configurations[0].coefficient == pytest.approx(-0.6892918064)
    assert first.configurations[0].orbital_indices == [4, 5]
    assert first.configurations[1].orbital_indices == [2, 4, 6, 5]
    assert all(c.spin_channel is None for c in first.configurations)


def test_eom_spin_and_irrep_dependent_labels():
    sym = AutoFileParser(DATA / "sym_eom.out")[0]
    assert sym.excited_state_requests[0].options["roots_per_irrep"] == {
        "A1": 1,
        "A2": 0,
        "B1": 1,
        "B2": 1,
    }
    assert [s.irrep for s in sym.electronic_states] == ["A1", "B1", "B2"]
    assert sym.electronic_states[1].configurations[0].orbital_indices == [4, 5]
    open_shell = AutoFileParser(DATA / "open_eom.out")[0].electronic_states[0]
    assert open_shell.configurations[0].spin_channel == "alpha"
    assert open_shell.configurations[2].spin_channel == "beta"
    assert open_shell.configurations[2].orbital_indices == [3, 4]
    assert open_shell.configurations[4].spin_channel is None


def test_solver_output_and_higher_multipoles():
    pcm = AutoFileParser(DATA / "water_pcm2.out")[0]
    assert pcm.model_chemistry.solvation_model == "IEFPCM"
    assert pcm.solvent.solvent == "Water" and pcm.solvent.solvent_epsilon == 78.39
    assert pcm.solvent.solvent_epsilon_infinite == 1.78
    assert pcm.energies.total_energy.m_as("hartree") == pytest.approx(-74.96826959465025, abs=1e-11)
    electric = AutoFileParser(DATA / "water_mull.out")[0].polarizability
    assert electric.octapole.m_as("debye*angstrom**2")[2] == pytest.approx(-0.61181681)
    assert electric.hexadecapole.m_as("debye*angstrom**3")[1] == pytest.approx(-6.45914432)


@pytest.mark.parametrize("only_last", [False, True])
@pytest.mark.parametrize("tail", ["RHF Reference", "1.007825032230"])
def test_interrupted_optking_step_retains_previous_geometry(only_last, tail):
    source = _text(OPT_FREQ)
    header, first, step = source.split("Scratch directory:", 2)
    assert tail in step
    partial = "Scratch directory:".join((header, first, step.partition(tail)[0]))
    job = AutoMemoryParser(partial, only_last_frame=only_last, capture_source_evidence=True)
    assert [s.frame_count for s in job.calculation.stages] == [1, 0]
    assert (
        job[0].energies.electronic_energy == AutoFileParser(OPT_FREQ)[0].energies.electronic_energy
    )
    assert job[0].status.scf_converged is True
    assert job.status.scf_converged is job.status.normal_terminated is None
    assert job.calculation.results is None
    assert job.source_segments[-1].source_span.end_byte == len(partial.encode())


def test_incomplete_finite_difference_reference_does_not_return_a_displacement():
    source = _text(DATA / "h2_fd.out")
    before, _, rest = source.partition("==> Input QCSchema <==")
    _, marker, after = rest.partition("Psi4: An Open-Source")
    assert marker
    with pytest.raises(ParseError, match="no frames"):
        AutoMemoryParser(before + "==> Input QCSchema <==\n" + marker + after)


def test_quoted_and_conditional_calls_do_not_label_an_unrelated_scf():
    source = _text(HF)
    call = "e, w = energy('hf', return_wfn=True)"
    assert call in source
    script = '''doc = """
Psi4: An Open-Source Ab Initio Electronic Structure Package
energy('ccsd')
SCF
"""
if False:
    energy('mp2')
name = "hf"
e, w = energy(name, return_wfn=True)'''
    job = AutoMemoryParser(source.replace(call, script), capture_source_evidence=True)
    assert len(job.source_segments) == len(job) == 1
    assert job[0].method == "HF"
    assert job[0].energies.electronic_energy == job[0].energies.reference_energy


def test_correlated_drivers_sharing_total_energy_tables():
    data = _text(DATA / "pair_mp.out")
    for source in (data, data[data.index("Scratch directory:") :]):
        job = AutoMemoryParser(source)
        assert [f.method for f in job] == ["MP2.5", "MP3"]
        assert [f.energies.electronic_energy.m_as("hartree") for f in job] == pytest.approx(
            [-76.11320463524974, -76.11401773443711], abs=1e-11
        )
    scaled = AutoFileParser(DATA / "pair_scaled.out")
    assert [f.method for f in scaled] == ["SOS-PI-MP2", "SCS-MP2-VDW"]
    assert [f.energies.electronic_energy.m_as("hartree") for f in scaled] == pytest.approx(
        [-75.00892393287717, -75.00594276109923], abs=1e-11
    )


@pytest.mark.parametrize(
    "name,local,sym,root,total",
    [
        ("water_eom", 2, "A", 2, -74.465250168111),
        ("sym_eom", 1, "B2", 3, -74.307590080757),
        ("eom_first", 1, "A", 1, -74.549771732685),
        ("open_eom_sym", 1, "A2", 2, -75.461950937768),
    ],
)
def test_eom_driver_target_matches_returned_energy(name, local, sym, root, total):
    job = AutoFileParser(DATA / f"{name}.out", capture_source_evidence=True)
    frame = job[0]
    (request,) = frame.excited_state_requests
    assert request.options["prop_sym"] == sym
    assert request.options["prop_root"] == local
    assert (
        request.root
        == job.task_requests[0].target_state
        == frame.task_requests[0].target_state
        == root
    )
    selected = next(state for state in frame.electronic_states if state.root == request.root)
    assert selected.energy.m_as("hartree") == pytest.approx(total, abs=1e-11)
    assert frame.energies.electronic_energy == frame.energies.ccsd_energy
    assert frame.energies.electronic_energy != selected.energy
    current = frame.energies.observations[-1]
    assert current.source_label == "CURRENT ENERGY" and current.method == "EOM-CCSD"
    assert current.value.m_as("hartree") == pytest.approx(total, abs=5.1e-11)


def test_missing_eom_target_does_not_select_another_converged_root():
    partial = AutoFileParser(DATA / "eom_partial.out")[0]
    (request,) = partial.excited_state_requests
    assert request.options["prop_sym"] == "B1" and request.options["prop_root"] == 2
    assert request.nroots == 4 and len(partial.electronic_states) == 3
    assert partial.status.normal_terminated
    assert request.root is partial.task_requests[0].target_state is None

    source = _text(DATA / "water_eom.out").replace(
        "CURRENT ENERGY:              -74.4652501681", "CURRENT ENERGY:              -74.5497717327"
    )
    frame = AutoMemoryParser(source)[0]
    assert len(frame.electronic_states) == 2 and frame.task_requests[0].target_state is None


@pytest.mark.parametrize(
    "old,new", [("15.994914619570", "-1.0"), ("multiplicity = 1:", "multiplicity = 0:")]
)
def test_psi4_invalid_mass_or_multiplicity_is_a_geometry_error(old, new):
    source = _text(HF)
    assert old in source
    with pytest.raises(ParseError, match="Psi4"):
        AutoMemoryParser(source.replace(old, new))


@pytest.mark.parametrize("token", ["3.5", "3_0", "3D1", "3bad", "nan", ""])
def test_psi4_geometry_count_must_be_a_complete_integer(token):
    text = _text(HF).replace("Number of atoms:                   3", f"Number of atoms:\t{token}")
    with pytest.raises(ParseError, match="Psi4 atom count"):
        AutoMemoryParser(text)


def test_psi4_numeric_overflow_is_distinct_from_explicit_linear_axis():
    source = _text(HF)
    assert "824965.39914" in source
    bad = AutoMemoryParser(source.replace("824965.39914", "1e999"))[0]
    assert not bad.rotation_constants.size
    linear = AutoMemoryParser(source.replace("824965.39914", "*****"))[0]
    assert np.isinf(linear.rotation_constants.m[0])


def test_psi4_optimization_does_not_use_overflowed_limits():
    text = _text(OPT_FREQ).replace("3.00e-04 *", "1.00e+999 *", 1)
    metrics = AutoMemoryParser(text)[0].geometry_optimization_status
    assert metrics.max_force_threshold is None
    assert metrics.max_force is not None
    assert metrics.energy_change_threshold is not None


@pytest.mark.parametrize(
    "name,old,new",
    [
        ("water_td", "Excited State    2 (", "Excited State    ? ("),
        ("water_eom", "EOM State 2     14.860", "EOM State 2     *****"),
    ],
)
def test_psi4_damaged_excited_state_does_not_move_configurations(name, old, new):
    text = _text(DATA / f"{name}.out")
    assert old in text
    first = AutoMemoryParser(text)[0].electronic_states[0]
    broken = AutoMemoryParser(text.replace(old, new))[0].electronic_states[0]
    assert first.configurations and first.configurations == broken.configurations


def test_psi4_thermochemistry_skips_overflowed_conditions():
    text = _text(OPT_FREQ)
    for old, new in (
        ("298.15 [K]", "1e999 [K]"),
        ("101325.00 [Pa]", "1e999 [Pa]"),
        ("18.0106 [u]", "1e999 [u]"),
    ):
        assert old in text
        text = text.replace(old, new)
    thermo = AutoMemoryParser(text)[-1].thermal_informations
    assert thermo.temperature is thermo.pressure is thermo.molecular_mass is None
    assert thermo.ZPVE is not None


def test_psi4_overflowed_memory_and_timing_do_not_hide_results():
    text = _text(HF).replace("476 MiB Core", "1e999 MiB Core")
    text = text.replace("0.22 seconds", "1e999 seconds")
    frame = AutoMemoryParser(text)[0]
    assert frame.resource_request.num_cpu == 1 and frame.resource_request.memory is None
    assert frame.cpu_time is None and frame.wall_time is not None
    assert frame.energies.reference_energy is not None
