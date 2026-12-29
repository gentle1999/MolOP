"""Geometries, gradients, harmonic analyses and excited states printed by PySCF."""

from hashlib import sha256
from pathlib import Path

import numpy as np
import pytest

from molop import AutoFileParser, AutoMemoryParser
from molop.io.logic.pyscf.output.frame_parsers._sections import PySCFSections


DATA = Path(__file__).parent / "test_files" / "pyscf"
OPT = DATA / "water_opt_freq.out"


def _text(stem):
    return (DATA / f"{stem}.out").read_text(encoding="utf-8")


def test_geometric_then_frequency_crlf_and_final_wavefunction():
    source = _text("water_opt_freq").replace("\n", "\r\n").encode()
    job = AutoMemoryParser(source, capture_source_evidence=True, release_file_content=False)
    assert [s.task_types for s in job.source_segments] == [["sp"], ["opt"], ["freq"]]
    assert [s.frame_count for s in job.source_segments] == [1, 5, 1]
    assert [f.frame_role for f in job] == [
        "single_point",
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
        assert f.source_block_sha256 == sha256(source[span.start_byte : span.end_byte]).hexdigest()
    np.testing.assert_allclose(
        [f.energies.total_energy.m for f in job],
        [
            -74.9633190700913,
            -74.9633190700928,
            -74.9657029176119,
            -74.9658606709003,
            -74.9659003670209,
            -74.9659011863606,
            -74.9659011863607,
        ],
        atol=1e-11,
        rtol=0,
    )
    assert job[0].geometry_optimization_status is job[0].forces is None
    assert [f.geometry_optimization_status.geometry_optimized for f in job[1:6]] == [False] * 4 + [
        True
    ]
    final = job[-2]
    opt = final.geometry_optimization_status
    assert opt.rms_displacement.m_as("angstrom") == pytest.approx(4.032e-4)
    assert opt.max_displacement_threshold.m_as("angstrom") == pytest.approx(0.0018)
    assert opt.rms_force.m_as("hartree/bohr") == pytest.approx(6.261e-5)
    assert opt.energy_change.m_as("hartree") == pytest.approx(-8.193e-7)
    assert opt.max_force_threshold.m_as("hartree/bohr") == pytest.approx(4.5e-4)
    assert final.force_transformation == "Negated Cartesian gradient"
    np.testing.assert_allclose(
        final.forces.m_as("hartree/bohr")[0], [0.0000674309, 0, 0.0000522122]
    )
    assert final.coords.m[1, 2] == pytest.approx(0.969040208532)
    assert final.coordinate_source == "observed" and job[-1].coordinate_source == "inherited"
    np.testing.assert_array_equal(job[-1].coords.m, final.coords.m)
    assert not any(f.vibrations for f in job[:-1])
    assert job[-1].geometry_optimization_status is job[-1].forces is None
    np.testing.assert_allclose(job[-1].vibrations.frequencies.m, [2170.0022, 4139.2196, 4390.1661])
    paired = AutoFileParser(OPT, sidecars=True)
    assert paired[-1].wavefunction.source_format == "molden"
    assert not any(f.sidecar_sources or f.wavefunction for f in paired[:-1])


def test_only_last_indexes_one_frame_even_when_its_coordinates_are_inherited(monkeypatch):
    seen = []
    locate = PySCFSections.locate

    def track(self):
        seen.append(self.text)
        locate(self)

    monkeypatch.setattr(PySCFSections, "locate", track)
    job = AutoFileParser(OPT, only_last_frame=True, sidecars=True, capture_source_evidence=True)
    (frame,) = job
    assert len(seen) == 1 and "Geometry optimization cycle" not in seen[0]
    assert frame.coords.m[1, 2] == pytest.approx(0.969040208532)
    assert frame.coordinate_source == "inherited"
    assert frame.wavefunction.source_format == "molden"
    assert job.temperature.m_as("K") == pytest.approx(298.15)


def test_berny_internal_coordinates_report_decisions_and_no_cartesian_threshold():
    job = AutoMemoryParser(_text("water_berny"))
    assert len(job) == 5
    status = job[-1].geometry_optimization_status
    assert status.geometry_optimized and all(status.source_converged.values())
    assert status.source_labels["max_displacement"] == "Step maximum"
    assert status.max_displacement_threshold is None


@pytest.mark.parametrize(
    "stem,frames", [("water_berny_limit", 2), ("water_opt_limit", 3), ("water_opt_only3", 4)]
)
def test_optimizer_limit_is_independent_of_scf_status(stem, frames):
    job = AutoMemoryParser(_text(stem), capture_source_evidence=True)
    assert len(job) == frames
    assert job[-1].geometry_optimization_status.geometry_optimized is False
    assert job[-1].status.scf_converged is True
    assert job.geometry_optimization_status.geometry_optimized is False
    if stem == "water_opt_only3":
        assert all(not f.atoms and f.energies.total_energy is not None for f in job)


def test_color_escapes_and_incomplete_optimizer_step():
    source = _text("water_opt_freq").partition("Converged!")[0]
    source = source.replace("6.261e-05", "\x1b[92m6.261e-05\x1b[0m")
    (frame,) = AutoMemoryParser(source, only_last_frame=True)
    status = frame.geometry_optimization_status
    assert status.rms_force.m_as("hartree/bohr") == pytest.approx(6.261e-5)
    assert status.geometry_optimized is None
    partial = AutoMemoryParser(
        source.partition("Geometry optimization cycle 3")[0]
        + "Geometry optimization cycle 3\nNew geometry\n"
    )
    assert len(partial) == 3 and partial[-1].forces is not None


def test_negative_gradient_modes_units_and_thermal_variants():
    (frame,) = AutoMemoryParser(_text("old_water_freq"), capture_source_evidence=True)
    assert frame.qm_software_version == "2.8.0"
    assert frame.forces_axis_order == ("atom", "cartesian")
    np.testing.assert_allclose(
        frame.forces.m_as("hartree/bohr")[1], [0.0100247567, 0, 0.0344088238]
    )
    vib = frame.vibrations
    assert vib.source_program == "PySCF" and vib.source_mode_indices == [0, 1, 2]
    np.testing.assert_allclose(vib.frequencies.m_as("1/cm"), [2048.8883, 4459.8908, 4761.7785])
    np.testing.assert_allclose(vib.reduced_masses.m_as("amu"), [1.0816, 1.0465, 1.0820])
    np.testing.assert_allclose(vib.force_constants.m_as("N/m"), [267.53, 1226.41, 1445.54])
    assert vib.normalization == "source_program" and vib.mass_weighting == "not_mass_weighted"
    np.testing.assert_allclose(vib.vibration_modes[0].m[1], [0.68, 0, 0])
    assert frame.hessian is None
    primary = frame.thermal_informations
    assert primary.entropy_model == "RRHO"
    assert primary.pressure.m_as("atm") == pytest.approx(1.0)
    assert primary.temperature.m_as("K") == pytest.approx(298.15)
    assert primary.rotational_symmetry_number == 2
    np.testing.assert_allclose(
        primary.rotational_constants.m_as("GHz"), [817.17374, 435.08288, 283.91809]
    )
    np.testing.assert_allclose(primary.vibrational_temperatures.m, [2947.8941, 6416.7898, 6851.139])
    for field, value in {
        "U_T": -74.93481,
        "H_T": -74.93387,
        "G_T": -74.95528,
        "ZPVE": 0.02568,
    }.items():
        assert getattr(primary, field).m_as("hartree/particle") == pytest.approx(value, abs=1e-8)
    for field, value in {
        "S": 188.590,
        "C_V": 24.985,
        "C_P": 33.299,
        "rotational_entropy": 43.781,
    }.items():
        assert getattr(primary, field).m_as("J/mol/K") == pytest.approx(value)
    assert primary.vibrational_enthalpy.m_as("J/mol") == pytest.approx(67414.15)
    (other,) = frame.thermal_variants
    assert other.temperature.m_as("K") == 350 and other.S.m_as("J/mol/K") == pytest.approx(193.935)


def test_multi_block_modes_negative_modes_and_qrrho():
    modes = AutoFileParser(DATA / "water_long_freq.out")[0].vibrations
    assert modes.source_mode_indices == list(range(9)) and len(modes.vibration_modes) == 9
    assert modes.vibration_modes[8].shape == (5, 3)
    assert modes.frequencies.m[-1] == pytest.approx(4791.9797)
    (linear,) = AutoMemoryParser(_text("h2_imag"))
    assert linear.vibrations.reported_imaginary == [True]
    assert linear.vibrations.frequencies.m[0] == pytest.approx(-1593.419)
    assert np.isinf(linear.rotation_constants.m[0])
    assert linear.thermal_informations.ZPVE.m == 0
    qrrho = AutoMemoryParser(_text("water_qrrho"))[0].thermal_informations
    assert qrrho.entropy_model == "QRRHO"
    assert qrrho.rotor_reference_frequency.m_as("1/cm") == 100


def test_partial_derivatives_do_not_shift_atoms_or_pad_missing_modes():
    (partial,) = AutoMemoryParser(_text("water_partialgrad"))
    assert partial.forces is None and partial.energies.total_energy is not None
    text = _text("old_water_freq")
    (cut,) = AutoMemoryParser(text.partition("       1   H")[0])
    assert len(cut.vibrations) == 3 and not cut.vibrations.vibration_modes
    assert cut.thermal_informations is None
    (missing,) = AutoMemoryParser(text.replace("Freq [cm^-1]", "unavailable"))
    assert missing.vibrations is None and missing.thermal_informations.G_T is not None


def test_transitions_use_length_gauge_and_native_root_numbering():
    (frame,) = AutoMemoryParser(_text("water_td_sym"))
    (request,) = frame.excited_state_requests
    assert request.family == "TDHF" and request.singlets and request.nroots == 3
    s1, s2, s3 = frame.electronic_states
    assert [s.irrep for s in (s1, s2, s3)] == ["B1", "A2", "A1"]
    assert (s1.state_index, s1.root, s1.multiplicity) == (0, 1, 1)
    assert s1.excitation_energy.m_as("eV") == pytest.approx(13.27448128, abs=1e-9)
    assert s1.oscillator_strength == 0.0033 and s1.properties["wavelength_nm"] == 93.40
    np.testing.assert_allclose(s1.transition_dipole.m_as("elementary_charge*bohr"), [0.1005, 0, 0])
    assert s3.configurations[0].orbital_indices == [2, 6]
    assert s3.configurations[0].coefficient == -0.14844
    assert s3.configurations[0].weight is None and s3.configurations[0].amplitude_type == "X"
    zero = AutoMemoryParser(_text("water_td0"))[0].electronic_states[0]
    assert zero.configurations[0].orbital_indices == [4, 5]


def test_tddft_versions_spin_channels_and_unconverged_zero_based_offsets():
    (legacy,) = AutoMemoryParser(_text("old_water_td"))
    assert legacy.excited_state_requests[0].family == "TDDFT"
    assert legacy.electronic_states[0].excitation_energy.m == pytest.approx(11.59732648, abs=1e-9)
    assert legacy.electronic_states[0].oscillator_strength == 0.0023
    (open_shell,) = AutoMemoryParser(_text("oh_td"))
    s1, _, s3 = open_shell.electronic_states
    assert s1.multiplicity is None
    assert s1.configurations[0].orbital_indices == [3, 4]
    assert s1.configurations[0].spin_channel == "beta"
    assert [c.spin_channel for c in s3.configurations] == ["alpha", "beta"]
    assert s1.configurations[0].coefficient == 2.34384
    (failed,) = AutoMemoryParser(_text("water_tdnc"))
    assert failed.status.scf_converged
    assert [s.properties["converged"] for s in failed.electronic_states] == [True, True, False]


def test_tda_without_analysis_and_multiple_manifolds():
    (plain,) = AutoMemoryParser(_text("water_tdaonly"))
    assert plain.excited_state_requests[0].options["tda"] is True
    assert len(plain.electronic_states) == 3
    assert plain.electronic_states[0].method == "TDA"
    assert plain.electronic_states[0].oscillator_strength is None
    assert not plain.electronic_states[0].configurations
    (both,) = AutoMemoryParser(_text("water_tddouble"))
    assert len(both.excited_state_requests) == 2
    assert both.excited_state_requests[1].triplets
    states = both.electronic_states
    assert [s.root for s in states] == [1, 2, 3] * 2
    assert [s.state_index for s in states] == list(range(6))
    assert [s.multiplicity for s in states] == [1] * 3 + [3] * 3
    assert states[0].oscillator_strength == 0.0035 and states[3].oscillator_strength == 0
    truncated = _text("water_tdaonly").partition("13.1235723")[0]
    assert AutoMemoryParser(truncated)[0].electronic_states is None


@pytest.mark.parametrize("stem", ["water_eom", "water_eom5"])
def test_neutral_eom_ccsd_roots(stem):
    (frame,) = AutoMemoryParser(_text(stem))
    a, b = frame.electronic_states
    assert frame.method == "CCSD" and a.method == "EOM-CCSD"
    assert (a.root, b.root) == (0, 1) and a.multiplicity == 1
    assert a.excitation_energy.m_as("hartree") == pytest.approx(0.454229527267446)
    assert a.properties == {"converged": True, "qpwt": 0.949834}
    assert (
        AutoMemoryParser(_text(stem).replace("EOMEESinglet", "EOMIP"))[0].electronic_states is None
    )


def test_pyscf_damaged_excited_state_does_not_move_configurations():
    text = _text("oh_td")
    broken = text.replace("5.81410 eV", "****** eV")
    first, second, third = AutoMemoryParser(broken)[0].electronic_states
    assert [len(state.configurations) for state in (first, second, third)] == [1, 0, 2]
    assert second.excitation_energy.m_as("eV") == pytest.approx(5.81410473)
    recovered = AutoMemoryParser(text.replace("5.81410473", "1e999"))[0].electronic_states
    assert [state.root for state in recovered] == [1, 2, 3]
    assert recovered[1].excitation_energy.m_as("eV") == pytest.approx(5.81410)


def test_pyscf_rotations_accept_d_exponents_and_reject_numeric_overflow():
    text = _text("water_qrrho")
    d = AutoMemoryParser(text.replace("817.17374", "8.1717374D+2"))[0]
    assert d.rotation_constants.m_as("GHz")[0] == pytest.approx(817.17374)
    invalid = text.replace("817.17374", "1e999").replace("freq0 = 100.0", "freq0 = 1e999")
    thermo = AutoMemoryParser(invalid)[0].thermal_informations
    assert thermo.rotational_constants is None
    assert thermo.rotor_reference_frequency is None
    assert thermo.entropy_model == "QRRHO" and thermo.ZPVE is not None
