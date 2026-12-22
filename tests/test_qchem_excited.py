"""Q-Chem CIS, TDA and full-response tables in the shared state model."""

from pathlib import Path

import numpy as np
import pytest

from molop import AutoFileParser, AutoMemoryParser


DATA = Path(__file__).parent / "test_files" / "qchem"
RPA = DATA / "qchem_tddft_rpa.out"
OPEN = DATA / "tddft.out"


def test_rpa_final_spectrum_and_preliminary_states_are_separate():
    job = AutoFileParser(RPA, capture_source_evidence=True)
    frame = job[0]
    (request,) = frame.excited_state_requests
    assert request.family == "TDDFT" and request.reference_method == "B3LYP"
    assert request.nroots == 5 and request.singlets and request.triplets
    assert request.options["rpa"] == 1 and "tda" not in request.properties
    assert frame.parse_presence["electronic_states"] == "parsed"
    states = frame.electronic_states
    assert states == job.electronic_states
    assert len(states) == len(states.preliminary_states) == 10
    assert all(s.method == "TDDFT" for s in states)
    assert all(s.method == "TDDFT/TDA" for s in states.preliminary_states)
    assert [s.multiplicity for s in states] == [3] * 5 + [1] * 5
    assert states[0].excitation_energy.m_as("eV") == 3.1318
    assert states[0].spin == 1 and states[0].oscillator_strength == 0.0
    assert states.preliminary_states[0].excitation_energy.m_as("eV") == 3.6052
    assert states.ground_state is None
    assert states[5].energy.m_as("hartree") == -382.0934411
    assert states[5].oscillator_strength == 0.0126525401
    np.testing.assert_allclose(
        states[5].transition_dipole.m_as("elementary_charge*bohr"), [-0.2989, 0.0490, 0]
    )
    assert frame.polarizability is None
    x, y = states[0].configurations[-2:]
    assert (x.amplitude_type, y.amplitude_type) == ("X", "Y")
    assert (x.coefficient, y.coefficient) == (0.9063, 0.1705)
    assert x.orbital_indices == y.orbital_indices == [34, 35]
    assert x.spin_channel is None and x.weight is None
    assert states[0].configurations[-3].coefficient == -0.1134
    assert states.preliminary_states[0].configurations[0].amplitude_type is None
    assert states.to_state_table().columns["root"] == list(range(1, 11))
    transitions = states.to_spectrum().transitions
    assert len(transitions) == 10 and transitions[5].final_state == 5
    assert transitions[5].properties["root"] == 6
    assert transitions[5].energy.m_as("eV") == 5.6306


def test_open_shell_keeps_printed_roots_spin_and_orbital_spaces():
    frame = AutoFileParser(OPEN)[0]
    (request,) = frame.excited_state_requests
    assert request.nroots == 10 and "tda" in request.properties
    assert not request.singlets and not request.triplets
    states = frame.electronic_states
    assert len(states) == 11 and not states.preliminary_states
    assert [s.root for s in states] == list(range(1, 12))
    assert [s.state_index for s in states] == list(range(11))
    assert states[0].excitation_energy == states[1].excitation_energy
    assert states[0].properties["spin_square"] == 2.0069
    assert states[0].multiplicity is states[0].spin is None
    assert states.to_transitions()[0].properties["spin_square"] == 2.0069
    assert frame.total_spin.spin_square == 2.003435729
    # Five alpha and three beta electrons give three D and two S orbitals.
    first = states[0].configurations[0]
    assert first.label == "D(3) --> S(1)" and first.spin_channel == "beta"
    assert first.coefficient == 0.9977 and first.orbital_indices == [2, 3]
    alpha, beta = states[-1].configurations
    assert alpha.orbital_indices == [4, 7] and alpha.spin_channel == "alpha"
    assert beta.orbital_indices == [2, 8] and beta.spin_channel == "beta"


@pytest.mark.parametrize("path", [RPA, OPEN])
def test_printed_transition_energies_and_strengths_match_independent_observables(path):
    frame = AutoFileParser(path)[0]
    ground = frame.energies.total_energy
    states = frame.electronic_states
    last = AutoMemoryParser(path.read_bytes(), only_last_frame=True)[0]
    assert last.electronic_states == states
    all_states = [*states.preliminary_states, *states]
    assert sum(len(s.configurations) for s in all_states) == path.read_text().count("amplitude =")
    for state in all_states:
        gap = state.energy - ground
        assert gap.m_as("eV") == pytest.approx(state.excitation_energy.m_as("eV"), abs=5.1e-5)
        moment = state.transition_dipole.m_as("bohr*elementary_charge")
        strength = 2 / 3 * gap.m_as("hartree") * np.dot(moment, moment)
        assert state.oscillator_strength == pytest.approx(strength, abs=5e-5)
    geometry = AutoFileParser(path, only_extract_structure=True)[0]
    assert geometry.electronic_states is geometry.energies is None
    assert geometry.excited_state_requests == frame.excited_state_requests


def test_unfinished_rpa_does_not_substitute_the_preliminary_spectrum():
    partial = RPA.read_text().split("TDDFT Excitation Energies")[0]
    job = AutoMemoryParser(partial + "Q-Chem fatal error\n")
    assert job.status.normal_terminated is False
    states = job[0].electronic_states
    assert len(states.preliminary_states) == 10 and len(states) == 0
    assert not states.to_spectrum().transitions
    # RPA=2 is a direct full solve and may have no TDA table at all.
    before, rest = RPA.read_text().split("TDDFT/TDA Excitation Energies")
    full = (
        before.replace("rpa = true", "rpa = 2")
        + "TDDFT Excitation Energies"
        + rest.split("TDDFT Excitation Energies")[1]
    )
    direct = AutoMemoryParser(full)[0]
    assert direct.excited_state_requests[0].options["rpa"] == 2
    assert len(direct.electronic_states) == 10 and not direct.electronic_states.preliminary_states


_HEADER = """Welcome to Q-Chem
Q-Chem 6.3
$molecule
0 1
H 0 0 0
H 0 0 0.7
$end
$rem
JOBTYPE FORCE
EXCHANGE HF
CORRELATION NONE
BASIS STO-3G
CIS_N_ROOTS 2
CIS_TRIPLETS false
CIS_STATE_DERIV 2
STATE_FOLLOW true
$end
Standard Nuclear Orientation (Angstroms)
 I Atom X Y Z
 -----------------
 1 H 0.0 0.0 0.0
 2 H 0.0 0.0 0.7
 -----------------
 There are 1 alpha and 1 beta electrons
 SCF energy in the final basis set = -1.123
"""

_CIS = """ CIS Excitation Energies
 -------------------
 Excited state 1: excitation energy (eV) = 1.23D+01
 Total energy for state 1: -0.671 au
    Multiplicity: Singlet
    Symmetry: A1
    Strength : 0.22
    D(1) --> V(1) amplitude = -9.9D-01
 Excited state 2: excitation energy (eV) = 13.0
"""


def test_cis_requests_and_missing_fields_stay_local_to_each_stage():
    log = _HEADER + _CIS + "\n" + _HEADER.replace("CIS_N_ROOTS 2", "CIS_N_ROOTS 0")
    job = AutoMemoryParser(log, capture_source_evidence=True)
    frame, following = job
    (request,) = frame.excited_state_requests
    assert request.family == "CIS" and request.singlets and not request.triplets
    assert request.root == frame.task_requests[0].target_state == 2
    assert request.follow_root
    one, two = frame.electronic_states
    assert one.method == "CIS" and one.irrep == "A1"
    assert one.excitation_energy.m_as("eV") == 12.3
    assert one.configurations[0].coefficient == -0.99
    assert one.configurations[0].orbital_indices == [0, 1]
    assert two.oscillator_strength is two.transition_dipole is two.energy is None
    assert following.electronic_states is None and not following.excited_state_requests
    assert AutoMemoryParser(log, only_last_frame=True)[0].electronic_states is None
    assert (
        AutoMemoryParser(_HEADER, capture_source_evidence=True)[0].parse_presence[
            "electronic_states"
        ]
        == "absent_in_source"
    )


def test_incomplete_or_unrelated_tables_do_not_lend_data_to_other_roots():
    partial = _HEADER.replace(" There are 1 alpha and 1 beta electrons", "") + _CIS
    partial += """ Total energy for state 1: -5.70 au
 Excited state 3: excitation energy (eV) = ****
 Strength : 0.23
 Excited state 4: excitation energy (eV) = 1E999
 Strength : 0.3
 --------------------
 EOM-CCSD Excitation Energies
 Excited state 5: excitation energy (eV) = 2.0
 Strength : 0.4
"""
    states = AutoMemoryParser(partial)[0].electronic_states
    assert [s.root for s in states] == [1, 2]
    assert states[1].energy is states[1].oscillator_strength is None
    c = states[0].configurations[0]
    assert c.label == "D(1) --> V(1)" and not c.orbital_indices
    assert "D(1)" in c.raw
    assert (
        AutoMemoryParser(_HEADER + _CIS.replace(" CIS Excitation", " EOM-CCSD Excitation"))[
            0
        ].electronic_states
        is None
    )


def test_scan_point_keeps_its_own_vertical_spectrum():
    source = (
        _HEADER.replace("FORCE", "PES_SCAN")
        .replace("EXCHANGE HF", "EXCHANGE B3LYP")
        .replace("CIS_TRIPLETS false", "SPIN_FLIP true")
        + _CIS.replace("CIS Excitation", "SF-TDDFT/TDA Excitation")
        + "\n PES scan, value: 0.7 energy: -1.123\n"
    )
    (frame,) = AutoMemoryParser(source).path_frames
    assert frame.excited_state_requests[0].spin_flip
    assert frame.path_point.energy.m_as("hartree") == -1.123
    assert frame.electronic_states[0].method == "SF-TDDFT/TDA"


def test_print_orbitals_preserves_the_printed_subset_and_complete_levels():
    frame = AutoFileParser(OPEN)[0]
    mo, wf = frame.molecular_orbitals, frame.wavefunction
    assert len(mo.alpha_energies) == len(mo.beta_energies) == 31
    assert (mo.HOMO_id, mo.beta_HOMO_id) == (4, 2)
    assert wf.basis is None and wf.spin_resolved and wf.electron_count == 8
    assert wf.coefficients.shape == (18, 31)
    assert wf.spins == ["alpha"] * 10 + ["beta"] * 8
    assert wf.source_indices == [*range(1, 11), *range(1, 9)]
    assert wf.ao_labels[-1] == "f 7" and wf.ao_center_indices == [0] * 31
    np.testing.assert_allclose(wf.coefficients[[0, 1, 10], 0], [0.43448, -0.11192, -0.43561])
    assert wf.energies.m_as("hartree")[0] == -19.2758
    assert wf.energies.m_as("hartree")[10] == -19.2244
    assert frame.charge_spin_populations["mulliken_spins"].values == [2.0]
    np.testing.assert_equal(frame.polarizability.dipole.m_as("debye"), [0, 0, 0])
    # If any AO row is cut off, keep the independent orbital energy table.
    for malformed in [
        OPEN.read_text().split("BETA  MOLECULAR")[0],
        OPEN.read_text().replace("-0.43561", "********"),
        OPEN.read_text().replace("31  O     f 7", "31  N     f 7"),
        OPEN.read_text().replace("31  O     f 7", "32  O     f 7"),
        OPEN.read_text().replace("eigenvalues:        -19.224", "eigenvalues:        -18.224"),
    ]:
        incomplete = AutoMemoryParser(malformed)[0]
        assert incomplete.wavefunction is None and incomplete.molecular_orbitals.HOMO_id == 4


_ANALYSIS = """
 -------------------
 Excited State Analysis
 Ground State (Reference) :
 Mulliken Population Analysis (State DM)
 Atom      Charge (e)
 --------------------
 1 H        0.1
 2 H       -0.1
 Dipole moment [D]: 0.20
 Cartesian components [D]: [ 0.00, 0.00, 0.20]
 Analysis of Unrelaxed Density Matrices
 Singlet 1 :
 Mulliken Population Analysis (State/Difference DM)
 Atom  Charge (e)   h+      e-    Del q
 --------------------
 1 H   0.4  0.5 -0.2  0.3
 2 H  -0.4  0.5 -0.8 -0.3
 Dipole moment [D]: 0.50
 Cartesian components [D]: [ 0.30, 0.40, 0.00]
 Excited State 2 :
 Mulliken Population Analysis
 Atom  Charge (e)  Spin (e)  h+ (alpha)  h+ (beta)  e- (alpha)  e- (beta)
 --------------------
 1 H   0.2   0.1  0.3  0.2  -0.2  -0.2
 2 H  -0.2  -0.1  0.2  0.3  -0.3  -0.3
 Transition Density Matrix Analysis
 Singlet 1 :
 Mulliken Population Analysis (Transition DM)
 Atom   Trans. (e)   h+     e-   Del q
 --------------------
 1 H    0.02 0.6  -0.3  0.3
 2 H   -0.02 0.4  -0.7 -0.3
 Trans. dipole moment [D]: 0.60
 Cartesian components [D]: [0.60, 0.0, 0.0]
"""


def test_state_populations_and_permanent_dipoles_do_not_replace_ground_or_transition_data():
    header = _HEADER.replace("STATE_FOLLOW true", "STATE_ANALYSIS true")
    cis = _CIS.replace("Multiplicity:", "Trans. Mom.: 1.0 X 0.0 Y 0.0 Z\n Multiplicity:")
    frame = AutoMemoryParser(header + cis + _ANALYSIS)[0]
    one, two = frame.electronic_states
    assert "state_analysis" in frame.excited_state_requests[0].properties
    assert frame.charge_spin_populations.population_names == ["mulliken_charges"]
    assert frame.charge_spin_populations["mulliken_charges"].values == [0.1, -0.1]
    np.testing.assert_equal(frame.polarizability.dipole.m_as("debye"), [0, 0, 0.2])
    np.testing.assert_equal(one.dipole.m_as("debye"), [0.3, 0.4, 0.0])
    np.testing.assert_allclose(one.transition_dipole.m_as("elementary_charge*bohr"), [1, 0, 0])
    pop = one.charge_spin_populations
    assert pop["mulliken_charges"].values == [0.4, -0.4]
    assert pop["mulliken_delta_charges"].values == [0.3, -0.3]
    assert pop["mulliken_transition_charges"].values == [0.02, -0.02]
    assert pop["mulliken_transition_charges"].quantity == "transition_charge"
    assert pop["mulliken_holes"].values == [0.5, 0.5]
    assert pop["mulliken_transition_holes"].values == [0.6, 0.4]
    assert two.dipole is two.transition_dipole is None
    pop = two.charge_spin_populations
    assert pop["mulliken_spins"].values == [0.1, -0.1]
    assert pop["mulliken_beta_electrons"].spin_channel == "beta"
    assert pop["mulliken_alpha_holes"].values == [0.3, 0.2]


def test_population_tables_require_a_matching_state_and_atom_order():
    unassigned = _ANALYSIS.replace("Singlet 1", "Triplet 1").replace("2 H  -0.2", "2 O  -0.2")
    frame = AutoMemoryParser(_HEADER + _CIS + unassigned)[0]
    assert all(s.charge_spin_populations is s.dipole is None for s in frame.electronic_states)
    assert len(frame.charge_spin_populations) == 1
    # Analysis located before the target table cannot refer to that table.
    other = AutoMemoryParser(_HEADER + _ANALYSIS + _CIS)[0]
    assert other.charge_spin_populations is other.polarizability is None
    assert all(s.charge_spin_populations is None for s in other.electronic_states)
