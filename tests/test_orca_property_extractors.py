"""Numerical contracts for ORCA electronic, thermal and spectroscopic results."""

import json
from pathlib import Path

import numpy as np
import pytest

from molop.io import AutoParser
from molop.io.base_models.DataClasses import Vibrations
from molop.io.logic.orca.log.frame_parsers._orca_extractors import (
    extract_orca_atomic_masses,
    extract_orca_bond_orders,
    extract_orca_coords,
    extract_orca_electronic_states,
    extract_orca_forces,
    extract_orca_geometry_optimization_status,
    extract_orca_nmr,
    extract_orca_orbitals,
    extract_orca_polarizability,
    extract_orca_populations,
    extract_orca_thermochemistry,
    extract_orca_total_spin,
    extract_orca_vibrations,
)
from molop.io.logic.orca.log.parsers.ORCALogFileParser import ORCALogFileParserMemory
from molop.unit import atom_ureg


CORPUS = Path(__file__).parent / "test_files" / "orca" / "output_files"


@pytest.fixture(params=["memory", "auto"])
def parse_orca(request):
    def parse(relative_path):
        path = CORPUS / relative_path
        if request.param == "memory":
            return ORCALogFileParserMemory().parse(path.read_text(encoding="utf-8"))[-1]
        batch = AutoParser(str(path), parser_detection="orcaout", n_jobs=1)
        assert len(batch) == 1
        return batch[0][-1]

    return parse


@pytest.mark.orca_output_corpus
def test_orca_water_orbitals_mayer_and_thermochemistry_are_numeric(parse_orca):
    frame = parse_orca("local/H2O_hess_orca.out")
    orbitals = frame.molecular_orbitals
    assert orbitals is not None
    assert len(orbitals) == 24
    assert orbitals.HOMO_id == 4
    assert orbitals.LUMO_id == 5
    assert sum(orbitals.alpha_occupancies) == 5
    assert sum(orbitals.beta_occupancies) == 5
    assert (
        sum(orbitals.alpha_occupancies) + sum(orbitals.beta_occupancies)
        == sum(frame.atoms) - frame.charge
    )
    assert orbitals.HOMO_energy.m_as("hartree") == pytest.approx(-0.299506)
    assert orbitals.LUMO_energy.m_as("hartree") == pytest.approx(0.058915)

    bonds = frame.bond_orders
    assert bonds is not None
    assert bonds["mayer_bond_order"].scheme == "mayer"
    assert bonds["mayer_bond_order"].print_threshold == pytest.approx(0.1)
    assert bonds["mayer_bond_order"].source_label.startswith("Mayer bond orders larger than")
    np.testing.assert_allclose(
        bonds["mayer_bond_order"].values,
        [[np.nan, 0.9893, 0.9885], [0.9893, np.nan, np.nan], [0.9885, np.nan, np.nan]],
    )
    assert frame.temperature.m_as("K") == pytest.approx(298.15)
    assert frame.pressure.m_as("atm") == pytest.approx(1)
    thermal = frame.thermal_informations
    assert thermal is not None
    for field, value in (
        ("ZPVE", 0.01978992),
        ("TCE", 0.02262617),
        ("TCH", 0.02357038),
        ("TCG", 0.00145673),
        ("U_0", -76.25286716),
        ("U_T", -76.25003091),
        ("H_T", -76.24908670),
        ("G_T", -76.27120035),
    ):
        assert getattr(thermal, field).m_as("hartree/particle") == pytest.approx(value)
    assert thermal.S.m_as("hartree/particle/K") == pytest.approx(0.02211365 / 298.15)
    assert thermal.molecular_mass.m_as("amu") == pytest.approx(18.02)
    expected_constants = (
        np.array([31.740488, 12.269240, 8.848763]) * atom_ureg.cm_1 * atom_ureg.speed_of_light
    ).m_as("GHz")
    np.testing.assert_allclose(thermal.rotational_constants.m_as("GHz"), expected_constants)
    assert thermal.rotational_symmetry_number == 1
    # Public exports must work after populating additional quantities.
    json.dumps(frame.to_unitless_dump_with_unit_keys(), allow_nan=False)
    mol = frame.qm_embedded_rdmol()
    assert mol.GetNumAtoms() == 3
    assert mol.GetNumBonds() == 2


@pytest.mark.orca_output_corpus
def test_orca_water_ir_and_normal_modes_align_with_source_indices(parse_orca):
    frame = parse_orca("local/H2O_hess_orca.out")
    vibrations = frame.vibrations
    assert vibrations is not None
    assert vibrations.mode_indices == [0, 1, 2]
    assert vibrations.source_mode_indices == [6, 7, 8]
    np.testing.assert_allclose(vibrations.frequencies.m_as("cm^-1"), [1567.61, 3467.7, 3651.46])
    np.testing.assert_allclose(
        vibrations.IR_intensities.m_as("km/mol"), [79.882633, 7.256436, 69.094092]
    )
    assert len(vibrations.vibration_modes) == 3
    assert all(mode.shape == (3, 3) for mode in vibrations.vibration_modes)
    np.testing.assert_allclose(
        vibrations.vibration_modes[0].magnitude,
        [[0.000188, -0.073304, 0], [-0.400098, 0.581752, 0], [0.397107, 0.581738, 0]],
    )
    assert vibrations.vibration_modes[2].magnitude[0, 0] == pytest.approx(0.073903)
    assert vibrations.axis_order == ("mode", "atom", "cartesian")
    assert vibrations.atom_order == "source"
    assert vibrations.normalization == "source_program"
    assert vibrations.mass_weighting == "not_mass_weighted"


@pytest.mark.orca_output_corpus
def test_orca_ts_keeps_imaginary_frequency_and_displacement(parse_orca):
    frame = parse_orca("local/test_ts_reopt_optts_orca.out")
    vibrations = frame.vibrations
    assert vibrations is not None
    assert vibrations.source_mode_indices == list(range(6, 18))
    assert vibrations.imaginary_idxs == [0]
    assert vibrations.frequencies.m_as("cm^-1")[0] == pytest.approx(-511.81)
    assert vibrations.vibration_modes[0].magnitude[0, 0] == pytest.approx(0.268035)
    # The IR table starts at mode 7. Never assign its intensity to mode 6.
    assert len(vibrations.IR_intensities) == 0
    assert vibrations[0].IR_intensity is None
    assert frame.is_TS


@pytest.mark.orca_output_corpus
@pytest.mark.parametrize("name", ["H2O_hess_orca", "test_ts_reopt_optts_orca"])
def test_orca_output_matches_independent_hessian_mode_columns(parse_orca, name):
    frame = parse_orca(f"local/{name}.out")
    vib = frame.vibrations
    # The paired .hess has more digits and includes all six external modes.
    lines = (CORPUS.parent / f"{name}.hess").read_text(encoding="utf-8").splitlines()
    start = lines.index("$vibrational_frequencies") + 1
    n = int(lines[start])
    frequencies = np.array([float(line.split()[1]) for line in lines[start + 1 : start + 1 + n]])
    indices = np.flatnonzero(frequencies)
    assert vib.source_mode_indices == indices.tolist()
    assert vib.imaginary_idxs == np.flatnonzero(frequencies[indices] < 0).tolist()
    np.testing.assert_allclose(
        vib.frequencies.m_as("cm^-1"), frequencies[indices], atol=0.005, rtol=0
    )

    matrix = np.full((n, n), np.nan)
    offset = lines.index("$normal_modes") + 2
    while lines[offset].strip():
        columns = [int(token) for token in lines[offset].split()]
        for row in lines[offset + 1 : offset + 1 + n]:
            index, *values = row.split()
            matrix[int(index), columns] = [float(value) for value in values]
        offset += n + 1
    actual = np.column_stack([mode.m.reshape(-1) for mode in vib.vibration_modes])
    np.testing.assert_allclose(actual, matrix[:, indices], atol=5.01e-7, rtol=0)


@pytest.mark.orca_output_corpus
def test_orca_imaginary_mode_survives_parallel_batch_filters(tmp_path):
    ts = CORPUS / "local/test_ts_reopt_optts_orca.out"
    water = CORPUS / "local/H2O_hess_orca.out"
    missing = tmp_path / "missing.out"
    report = AutoParser([water, ts, missing, ts], n_jobs=2, return_report=True)
    assert len(report.outcomes) == 3
    assert [(item.file_path, item.status) for item in report.failures] == [
        (str(missing), "missing")
    ]
    assert report.batch.filter_state("ts", n_jobs=2).file_names == [ts.name]
    assert report.batch.filter_state("no-img", n_jobs=2).file_names == [water.name]


@pytest.mark.orca_output_corpus
def test_orca_numbered_irreps_preserve_all_normal_mode_blocks(parse_orca):
    vibrations = parse_orca("cclib/basicORCA6.0/dvb_ir.out").vibrations
    assert vibrations is not None
    assert vibrations.source_mode_indices == list(range(6, 60))
    assert len(vibrations.vibration_modes) == 54
    assert vibrations.vibration_modes[0].magnitude[0, 2] == pytest.approx(0.078313)
    assert vibrations.vibration_modes[4].magnitude[0, 0] == pytest.approx(-0.042848)
    assert vibrations.vibration_modes[-1].magnitude[-1, 0] == pytest.approx(0.472581)
    np.testing.assert_allclose(vibrations.IR_intensities.m_as("km/mol")[:3], [0.03, 0, 0.36])


@pytest.mark.orca_output_corpus
def test_orca_raman_activities_depolarization_and_modern_ir_are_structured(parse_orca):
    vibrations = parse_orca("cclib/basicORCA6.0/dvb_raman.out").vibrations
    assert vibrations is not None
    assert len(vibrations) == len(vibrations.vibration_modes) == 54
    assert len(vibrations.raman_activities) == len(vibrations.raman_depolarization_ratios) == 54
    np.testing.assert_allclose(vibrations.IR_intensities.m_as("km/mol")[:4], [0.02, 0, 0.37, 0.13])
    np.testing.assert_allclose(
        vibrations.raman_activities.m_as("angstrom**4/amu")[:3], [0.000035, 2.788888, 0.000008]
    )
    np.testing.assert_allclose(
        vibrations.raman_depolarization_ratios.magnitude[:3], [0.749920, 0.750000, 0.443520]
    )
    assert vibrations[1].raman_activity.m_as("angstrom**4/amu") == pytest.approx(2.788888)
    spectrum = vibrations.to_raman_spectrum()
    assert len(spectrum.bands) == 54
    assert spectrum.bands[0].metadata["mode_index"] == 0
    assert spectrum.bands[0].metadata["source_mode_index"] == 6
    assert spectrum.bands[0].metadata["depolarization_ratio"] == pytest.approx(0.749920)


@pytest.mark.orca_output_corpus
def test_orca_rocis_spin_and_truncated_spin_channels_are_structured(parse_orca):
    frame = parse_orca("cclib/basicORCA6.0/dvb_rocis.out")
    assert frame.total_spin is not None
    assert frame.total_spin.spin_square == pytest.approx(1.346022)
    orbitals = frame.molecular_orbitals
    assert orbitals is not None
    assert sum(orbitals.alpha_occupancies) == 35
    assert sum(value for value in orbitals.beta_occupancies if value is not None) == 34
    assert len(orbitals.alpha_energies) == 46
    assert len(orbitals.beta_energies) == 46
    assert np.isnan(orbitals.beta_energies.m_as("hartree")[-1])
    assert orbitals.beta_occupancies[-1] is None
    assert orbitals[45].beta_energy is None
    assert orbitals[45].beta_occupancy is None
    assert orbitals[45].alpha_energy.m_as("hartree") == pytest.approx(0.467608)
    assert orbitals.SOMO_ids == [34]
    dumped = orbitals.to_unitless_dump_with_unit_keys()
    assert dumped["beta_energies (hartree)"][-1] is None
    assert dumped["beta_occupancies"][-1] is None
    assert json.loads(json.dumps(dumped, allow_nan=False))["beta_energies (hartree)"][-1] is None
    table = orbitals.to_orbital_table("beta")
    assert table.row(45)["energy"] is None
    assert table.row(45)["occupancy"] is None
    assert table.row(44)["energy"].m_as("hartree") == pytest.approx(0.468058)
    json.dumps(orbitals.to_property_bundle().to_unitless_dump_with_unit_keys(), allow_nan=False)


@pytest.mark.orca_output_corpus
@pytest.mark.parametrize(
    "relative_path, first_isotropic",
    [
        ("cclib/basicORCA6.0/dvb_nmr.out", 114.398),
        ("cclib/basicORCA6.1/dvb_coupling_nmr.out", 114.114),
    ],
)
def test_orca_nmr_shielding_and_coupling_tables_are_numeric(
    parse_orca, relative_path, first_isotropic
):
    frame = parse_orca(relative_path)
    nmr = frame.nmr
    assert nmr is not None
    assert nmr.gauge == "GIAO"
    assert [tensor.atom_index for tensor in nmr.shielding_tensors] == list(range(20))
    first = nmr.shielding_tensors[0]
    assert first.atom_symbol == "C"
    assert first.orientation == "source"
    assert first.isotropic.m_as("ppm") == pytest.approx(first_isotropic)
    for shielding in nmr.shielding_tensors:
        assert np.trace(shielding.shielding_tensor.m_as("ppm")) / 3 == pytest.approx(
            shielding.isotropic.m_as("ppm"), abs=1e-3
        )
    if "coupling" in relative_path:
        assert nmr.coupling_atom_indices == list(range(20))
        assert nmr.spin_spin_coupling_j.shape == (20, 20)
        assert nmr.spin_spin_coupling_j.m_as("Hz")[0, 1] == pytest.approx(9.485)
        assert nmr.spin_spin_coupling_j.m_as("Hz")[2, 6] == pytest.approx(133.980)
        np.testing.assert_allclose(
            nmr.spin_spin_coupling_j.magnitude, nmr.spin_spin_coupling_j.magnitude.T
        )
        assert nmr.spin_spin_coupling_j_components["FC"].m_as("Hz")[0, 1] == pytest.approx(7.440)
        orbitals = frame.molecular_orbitals
        assert orbitals is not None
        assert orbitals.alpha_symmetries[0] == "1-Bu"
        assert orbitals.beta_symmetries[0] == "1-Bu"
    else:
        np.testing.assert_allclose(
            first.shielding_tensor.m_as("ppm"),
            [[50.006, 4.530, 0], [6.563, 80.454, 0], [0, 0, 212.734]],
        )
        assert first.anisotropy.m_as("ppm") == pytest.approx(147.504)
        np.testing.assert_allclose(first.principal_values.m_as("ppm"), [49.029, 81.431, 212.734])
    json.dumps(nmr.to_unitless_dump_with_unit_keys(), allow_nan=False)


def test_orca_missing_property_sections_do_not_fabricate_results():
    assert extract_orca_orbitals("") is None
    assert extract_orca_bond_orders("", 3) is None
    assert extract_orca_total_spin("") is None
    assert extract_orca_thermochemistry("") == {}
    assert extract_orca_nmr("", 3) is None
    assert extract_orca_polarizability("") is None
    assert extract_orca_electronic_states("", None) is None


@pytest.mark.parametrize(
    "header,rows",
    [
        ("MULLIKEN ATOMIC CHARGES", ["0 O : -0.8", "1 H : 0.4", "2 H : 0.4"]),
        ("LOEWDIN ATOMIC CHARGES", ["0 O : -0.8", "1 H : 0.4", "2 H : 0.4"]),
        ("HIRSHFELD ANALYSIS", ["0 O -0.8 0.0", "1 H 0.4 0.0", "2 H 0.4 0.0"]),
    ],
)
@pytest.mark.parametrize("mutation", ["missing_atom", "wrong_index", "wrong_element"])
def test_orca_population_rows_must_match_source_atoms(header, rows, mutation):
    valid = extract_orca_populations(header + "\n" + "\n".join(rows), [8, 1, 1])
    assert valid is not None
    assert valid.population_items()[0][1].values == [-0.8, 0.4, 0.4]
    rows = list(rows)
    if mutation == "missing_atom":
        rows.pop(1)
    elif mutation == "wrong_index":
        rows[1] = rows[1].replace("1 H", "2 H")
    else:
        rows[1] = rows[1].replace("1 H", "1 O")
    assert extract_orca_populations(header + "\n" + "\n".join(rows), [8, 1, 1]) is None


@pytest.mark.parametrize("first", ["", "0 O : ****", "0 O : not-a-number"])
def test_empty_or_damaged_mulliken_table_cannot_borrow_lowdin_charges(first):
    text = f"""MULLIKEN ATOMIC CHARGES
------
{first}
LOEWDIN ATOMIC CHARGES
------
0 O : -0.4
"""
    values = extract_orca_populations(text, [8])
    assert values is not None
    assert values.population_names == ["lowdin_charges"]
    assert values["lowdin_charges"].values == [-0.4]


@pytest.mark.parametrize(
    "header,scheme,separator",
    [
        ("MULLIKEN ATOMIC CHARGES AND SPIN POPULATIONS", "mulliken", " : "),
        ("LOEWDIN ATOMIC CHARGES AND SPIN POPULATIONS", "lowdin", " : "),
        ("HIRSHFELD ANALYSIS", "hirshfeld", " "),
    ],
)
@pytest.mark.parametrize("missing", ["", "****", "2D+999"])
def test_orca_charge_and_spin_columns_are_validated_independently(
    header, scheme, separator, missing
):
    lines = [
        header,
        "------",
        f"0 O{separator}-0.8 0.1",
        f"1 H{separator}0.4 {missing}",
        f"2 H{separator}0.4 0.4",
    ]
    values = extract_orca_populations("\n".join(lines), [8, 1, 1])
    assert values is not None and values.population_names == [scheme + "_charges"]
    assert values[scheme + "_charges"].values == [-0.8, 0.4, 0.4]
    if missing:
        lines[3] = f"1 H{separator}{missing} -0.5"
        values = extract_orca_populations("\n".join(lines), [8, 1, 1])
        assert values is not None and values.population_names == [scheme + "_spins"]
        assert values[scheme + "_spins"].values == [0.1, -0.5, 0.4]


@pytest.mark.parametrize("bad", ["2e999", "1bad", "1.0 0.0"])
def test_bad_response_tensor_rows_do_not_shift_or_create_infinite_values(bad):
    text = f"""Isotropic polarizability :  1.0
Total Dipole Moment : 0.1 0.2 {bad}
The raw cartesian tensor (atomic units):
  1.0 0.0 0.0
  0.0 {bad} 0.0
  0.0 0.0 1.0
"""
    result = extract_orca_polarizability(text)
    assert result is not None and result.isotropic_polarizability.m_as("bohr**3") == 1
    assert result.polarizability_tensor is None
    assert result.dipole is None
    assert result.electric_dipole_moment is None


@pytest.mark.parametrize("mp2", [False, True])
def test_orca_gradient_rows_do_not_ignore_source_atom_indices(mp2):
    if mp2:
        text = "The final MP2 gradient\n0: 0.1 0.2 0.3\n1: -0.1 -0.2 -0.3\n"
        invalid = text.replace("1:", "0:")
    else:
        text = "------------------\nCARTESIAN GRADIENT\n------------------\n1 H : 0.1 0.2 0.3\n2 O : -0.1 -0.2 -0.3\n"
        invalid = text.replace("2 O", "1 O")
        assert extract_orca_forces(text.replace("2 O", "2 H"), 2, [1, 8]) is None
    forces = extract_orca_forces(text, 2, [1, 8])
    assert forces is not None
    np.testing.assert_allclose(forces.magnitude.sum(axis=0), 0)
    assert extract_orca_forces(invalid, 2, [1, 8]) is None
    assert extract_orca_forces(text.replace("0.2", "1D999"), 2, [1, 8]) is None
    assert extract_orca_forces(text.replace("-0.3", "*****"), None) is None
    lines = text.splitlines()
    unrelated = "\n".join([*lines[:-2], "ANOTHER TABLE", *lines[-2:]])
    assert extract_orca_forces(unrelated, 2, [1, 8]) is None


def test_orca_mass_rows_require_matching_source_atom_labels_and_zero_based_indices():
    text = "----------------------------\nCARTESIAN COORDINATES (A.U.)\n----------------------------\n0 H 1.0 0 1.008 0.0 0.0 0.0\n1 O 8.0 0 15.999 1.0 0.0 0.0\n"
    masses = extract_orca_atomic_masses(text, atoms=[1, 8])
    assert masses is not None
    np.testing.assert_allclose(masses.magnitude, [1.008, 15.999])
    assert extract_orca_atomic_masses(text, atoms=[8, 1]) is None
    assert extract_orca_atomic_masses(text.replace("1.008", "1e999"), atoms=[1, 8]) is None
    assert extract_orca_atomic_masses(text.replace("15.999", "*****")) is None
    assert extract_orca_atomic_masses(text.replace("0 H", "1 H").replace("1 O", "2 O")) is None


def test_orca_orbitals_preserve_fractional_occupations_and_latest_table():
    table = "Hartree-Fock type HFTyp .... RHF\nORBITAL ENERGIES\n NO OCC E(Eh) E(eV)\n 0 1.5 -1D+0 -27.2\n 1 0.5 0.2 5.44\n"
    orbitals = extract_orca_orbitals(table + table.replace("-1D+0", "-2D+0"))
    assert orbitals is not None
    np.testing.assert_allclose(orbitals.alpha_energies.m_as("hartree"), [-2, 0.2])
    assert orbitals.alpha_occupancies == orbitals.beta_occupancies == [0.75, 0.25]
    assert extract_orca_orbitals(table.replace(" 1 0.5", " 3 0.5")) is None


@pytest.mark.parametrize(
    "reference, evidence, expected_alpha, expected_beta",
    [
        ("ROHF", "ROHF_case HIGHSPIN", [1, 1, 0], [1, 0, 0]),
        ("ROHF", "Multiplicity Mult .... 2", [1, 1, 0], [1, 0, 0]),
        ("ROKS", "", [1, 1, 0], [1, 0, 0]),
        ("ROHF", "", [1, None, 0], [1, None, 0]),
        ("ROHF", "ROHF_case SAHF", [1, None, 0], [1, None, 0]),
        ("ROHF", "ROHF_case CAHF", [1, None, 0], [1, None, 0]),
        ("ROHF", "ROHF_case AF_CSF", [1, None, 0], [1, None, 0]),
        ("RHF", "Multiplicity Mult .... 2", [1, 0.5, 0], [1, 0.5, 0]),
    ],
)
def test_orca_restricted_spin_occupations_follow_reference_and_evidence(
    reference, evidence, expected_alpha, expected_beta
):
    orbitals = extract_orca_orbitals(f"""Hartree-Fock type HFTyp .... {reference}
{evidence}
ORBITAL ENERGIES
NO OCC E(Eh) E(eV)
0 2.0 -1.0 -27.2
1 1.0 -0.2 -5.4
2 0.0 0.1 2.7
""")
    assert orbitals is not None
    assert orbitals.alpha_occupancies == expected_alpha
    assert orbitals.beta_occupancies == expected_beta
    assert orbitals.SOMO_ids == ([1] if expected_beta[1] == 0 else [])
    np.testing.assert_allclose(orbitals.alpha_energies.magnitude, [-1, -0.2, 0.1])
    np.testing.assert_allclose(orbitals.beta_energies.magnitude, [-1, -0.2, 0.1])


@pytest.mark.orca_output_corpus
@pytest.mark.parametrize(
    "relative_path, vector_au, magnitude_debye",
    [
        ("cclib/basicORCA5.0/Trp_polar.out", [-0.47508, 0.37562, -0.87797], 2.71106),
        (
            "cclib/basicORCA6.0/Trp_polar.out",
            [-0.475081306, 0.375626728, -0.877962624],
            2.711058506,
        ),
        ("local/H2O_hess_orca.out", [0.00165, -0.74767, 0], 1.90043),
    ],
)
def test_orca_dipole_vector_converts_atomic_units_to_printed_debye(
    parse_orca, relative_path, vector_au, magnitude_debye
):
    polar = parse_orca(relative_path).polarizability
    assert polar is not None
    np.testing.assert_allclose(polar.dipole.m_as("elementary_charge * bohr"), vector_au)
    # ORCA's displayed conversion differs slightly from Pint's constants.
    assert np.linalg.norm(polar.dipole.m_as("debye")) == pytest.approx(magnitude_debye, rel=3e-5)
    np.testing.assert_allclose(polar.electric_dipole_moment.magnitude, polar.dipole.magnitude)


@pytest.mark.orca_output_corpus
def test_orca_td_states_are_not_matrix_rows_or_cd_velocity_observables(parse_orca):
    states = parse_orca("cclib/basicORCA6.0/dvb_td.out").electronic_states
    assert states is not None
    assert len(states) == 10
    assert [state.root for state in states] == list(range(1, 11))
    assert [state.multiplicity for state in states] == [1] * 5 + [3] * 5
    assert states[0].excitation_energy.m_as("eV") == pytest.approx(5.352)
    assert states[0].oscillator_strength == pytest.approx(0.005038390)
    assert states[1].oscillator_strength == pytest.approx(1.170940055)
    np.testing.assert_allclose(
        states[0].transition_dipole.m_as("elementary_charge * bohr"),
        [0.16288, 0.10906, 0],
    )
    assert states[5].excitation_energy.m_as("eV") == pytest.approx(3.129)
    assert states[5].oscillator_strength == 0
    assert states[5].properties["absorption_root"] == 1
    assert states[0].properties["absorption_root"] == 1


@pytest.mark.orca_output_corpus
@pytest.mark.parametrize(
    "filename, count, energy, strength, convention",
    [
        ("dvb_rocis.out", 4, 291.659506, 0.030923917, "electric_dipole"),
        ("dvb_adc2.log", 2, 5.554128, 0.001260182, "left-right"),
        ("dvb_eom_ccsd.log", 2, 5.471765, 0.000528270, "left-right"),
        ("dvb_steom_ccsd.log", 2, 4.690735, 0.000317410, "left-right"),
    ],
)
def test_orca_absorption_table_keeps_its_observable_and_convention(
    parse_orca, filename, count, energy, strength, convention
):
    states = parse_orca(f"cclib/basicORCA6.0/{filename}").electronic_states
    assert states is not None
    assert len(states) == count
    assert states[0].excitation_energy.m_as("eV") == pytest.approx(energy)
    assert states[0].oscillator_strength == pytest.approx(strength)
    assert states[0].properties["absorption_convention"] == convention


def test_orca_spectrum_requires_section_units_and_does_not_fabricate_roots():
    rows = "1 43168.0 231.7 0.005038390 0.03842 0.16288 0.10906 0.0\n"
    assert extract_orca_electronic_states("OVERLAP MATRIX\n" + rows, None) is None
    assert extract_orca_electronic_states("TD-DFT/TDA EXCITED STATES\n", None) is None
    heading = "ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS\n"
    assert extract_orca_electronic_states(heading + rows, None) is None
    legacy = (
        heading
        + "State Energy Wavelength fosc T2 TX TY TZ\n(cm-1) (nm) (au**2) (au) (au) (au)\n"
        + rows
    )
    states = extract_orca_electronic_states(legacy + "\n" + rows.replace("1 ", "99 ", 1), None)
    assert states is not None
    assert len(states) == 1
    assert states[0].root == 1
    assert states[0].excitation_energy.m_as("eV") == pytest.approx(5.352149878)
    np.testing.assert_allclose(
        states[0].transition_dipole.m_as("elementary_charge * bohr"), [0.16288, 0.10906, 0]
    )


@pytest.mark.parametrize("extra", ["B(1-H,0-O): 0.2", "B(0-O,2-H): 1e999", "B(0-O,2-H): 0.2bad"])
def test_orca_mayer_rejects_conflicting_or_invalid_cells(extra):
    table = f"Mayer bond orders larger than 0.1\nB(0-O,1-H): 0.7 {extra}\n"
    assert extract_orca_bond_orders(table, 3) is None


def test_orca_mayer_cross_checks_atom_labels():
    table = "Mayer bond orders larger than 0.1\nB(0-O,1-H): 0.7\n"
    assert extract_orca_bond_orders(table, 2, atoms=[8, 1]) is not None
    assert extract_orca_bond_orders(table, 2, atoms=[1, 8]) is None


def test_orca_coupling_summary_cannot_replace_direct_pair_values():
    block = """J[0,1](Total) 1 1 1 iso= 9.48517
SUMMARY OF ISOTROPIC COUPLING CONSTANTS J (Hz)
  0 C  1 C
0 C   0.000  9.485
1 C   9.485  0.000
"""
    nmr = extract_orca_nmr(block, 2)
    np.testing.assert_allclose(nmr.spin_spin_coupling_j.m_as("Hz"), [[0, 9.48517], [9.48517, 0]])


def test_orca_coupling_summary_respects_atom_labels_and_sparse_indices():
    text = """SUMMARY OF ISOTROPIC COUPLING CONSTANTS J (Hz)
    0 C   2 H
0 C 0.000 7.125
2 H 7.125 0.000
"""
    nmr = extract_orca_nmr(text, 3, atoms=[6, 8, 1])
    assert nmr.coupling_atom_indices == [0, 2]
    np.testing.assert_allclose(nmr.spin_spin_coupling_j.m_as("Hz"), [[0, 7.125], [7.125, 0]])
    assert extract_orca_nmr(text, 3, atoms=[6, 8, 8]) is None
    assert extract_orca_nmr(text.replace("2 H", "0 C"), 3, atoms=[6, 8, 1]) is None
    assert extract_orca_nmr("J[0,1](Total) 1 1 1 iso= 2.1bad", 2) is None


def test_orca_shielding_keeps_tensor_when_a_summary_is_invalid():
    text = """Nucleus 0C :
Total shielding tensor (ppm):
1 0 0
0 2 0
0 0 3
Total 1 2 1e999 iso= 1e999
CHEMICAL SHIELDING SUMMARY (ppm)
0 C 1e999 1e999
"""
    nmr = extract_orca_nmr(text, 1, atoms=[6])
    tensor = nmr.shielding_tensors[0]
    assert tensor.isotropic.m_as("ppm") == pytest.approx(2.0)
    np.testing.assert_allclose(tensor.principal_values.m_as("ppm"), [1, 2, 3])
    assert tensor.anisotropy_convention == "Haeberlen"
    json.dumps(nmr.to_unitless_dump_with_unit_keys(), allow_nan=False)
    assert extract_orca_nmr(text, 1, atoms=[1]) is None


def test_orca_mayer_validates_atom_indices_and_uses_latest_table():
    table = "Mayer bond orders larger than 0.1\nB( 0-O , 1-H ) : 0.9 B( 0-O , 2-H ) : 8D-1\n\n"
    bonds = extract_orca_bond_orders(table + table.replace("0.9", "0.7"), 3)
    assert bonds is not None
    assert bonds["mayer_bond_order"].values[0, 1] == pytest.approx(0.7)
    assert bonds["mayer_bond_order"].values[2, 0] == pytest.approx(0.8)
    assert extract_orca_bond_orders(table, 2) is None
    assert extract_orca_bond_orders(table, None) is None


def test_orca_incomplete_unrestricted_table_does_not_become_restricted():
    orbitals = extract_orca_orbitals(
        "ORBITAL ENERGIES\nSPIN UP ORBITALS\nNO OCC E(Eh) E(eV)\n0 1.0 -0.5 -13.6\n"
    )
    assert orbitals is not None
    assert orbitals.alpha_occupancies == [1]
    assert orbitals.beta_occupancies == [None]
    assert np.isnan(orbitals.beta_energies.m_as("hartree")).all()
    assert orbitals.beta_HOMO_id is None
    assert orbitals.beta_LUMO_id is None
    assert orbitals.beta_HOMO_LUMO_gap is None
    assert orbitals.SOMO_ids == []
    assert orbitals.to_unitless_dump_with_unit_keys()["beta_energies (hartree)"] == [None]


@pytest.mark.parametrize(
    "row",
    [
        "1 0.0 0.1",
        "1 1.0 ****** 2.7",
        "1 0.0 1.0E+999 2.7",
        "1 0.0 0.1 1E999",
        "1 -0.1 0.1 2.7",
        "1 2.1 0.1 2.7",
        "1x 0.0 0.1 2.7",
        "* 0.0 0.1 2.7",
    ],
)
def test_orca_corrupt_orbital_rows_do_not_leave_a_plausible_prefix(row):
    text = f"ORBITAL ENERGIES\n NO OCC E(Eh) E(eV)\n0 2.0 -0.5 -13.6\n{row}\n2 0.0 0.2 5.4"
    assert extract_orca_orbitals(text) is None


def test_orca_rejects_total_occupancy_in_a_single_spin_column():
    text = "ORBITAL ENERGIES\nSPIN UP ORBITALS\n0 2.0 -0.5 -13.6"
    assert extract_orca_orbitals(text) is None


@pytest.mark.parametrize(
    "table",
    [
        "0 2.0 -0.4 -10.8\nSPIN DOWN ORBITALS\n0 1.0 -0.3 -8.1",
        "SPIN UP ORBITALS\nSPIN UP ORBITALS\n0 1.0 -0.4 -10.8",
        "SPIN UP ORBITALS\n0 1.0 -0.4 -10.8\nSPIN DOWN ORBITALS\nSPIN DOWN ORBITALS",
        "NO OCC E(Eh) E(eV)\n---\n",
    ],
)
def test_orca_missing_or_duplicate_spin_headers_do_not_mix_channels(table):
    assert extract_orca_orbitals(f"ORBITAL ENERGIES\n{table}") is None


def test_orca_separators_do_not_hide_beta_orbitals():
    orbitals = extract_orca_orbitals(
        "ORBITAL ENERGIES\nSPIN UP ORBITALS\n0 1.0 -.4 -10.8\n"
        "-----\nSPIN  DOWN ORBITALS\n----\n0 1.0 -.3 -8.1\n"
        "*Only the first 10 virtual orbitals were printed.\n"
    )
    assert orbitals is not None
    assert orbitals.beta_energies.m_as("hartree") == pytest.approx([-0.3])


def test_orca_external_modes_alone_do_not_make_a_vibration_table():
    zeros = "".join(f"{i}: 0.00 cm**-1\n" for i in range(6))
    assert extract_orca_vibrations("VIBRATIONAL FREQUENCIES\n" + zeros, 3) is None


def test_orca_pads_shorter_alpha_channel_and_its_symmetries():
    orbitals = extract_orca_orbitals("""ORBITAL ENERGIES
SPIN UP ORBITALS
NO OCC E(Eh) E(eV) Irrep
0 1.0 -0.5 -13.6 1-Ag
SPIN DOWN ORBITALS
NO OCC E(Eh) E(eV) Irrep
0 1.0 -0.6 -16.3 1-Ag
1 0.0 0.1 2.7 1-Bu
""")
    assert orbitals is not None
    assert len(orbitals.alpha_energies) == len(orbitals.beta_energies) == 2
    assert np.isnan(orbitals.alpha_energies.m_as("hartree")[1])
    assert orbitals.alpha_occupancies == [1, None]
    assert orbitals.alpha_symmetries == ["1-Ag", None]
    assert orbitals.beta_symmetries == ["1-Ag", "1-Bu"]
    assert orbitals.SOMO_ids == []


@pytest.mark.parametrize("bad_row", ["H 0 1 ****", "H 0 1 1e999", "H 0 1", "Xx 0 1 2", "-0.1 0 1"])
@pytest.mark.parametrize("first", [True, False])
def test_orca_coordinate_errors_do_not_silently_shorten_a_molecule(bad_row, first):
    header = "-----\nCARTESIAN COORDINATES (ANGSTROEM)\n-----\n"
    rows = ["O 0 0 0", "H 1 0 0"]
    rows.insert(0 if first else 1, bad_row)
    with pytest.raises(ValueError, match="coordinate"):
        extract_orca_coords(header + "\n".join(rows))


@pytest.mark.parametrize("bad_row", ["6: ****", "6: -1e999", "5: -10.0", "7: -10.0"])
def test_orca_invalid_frequency_does_not_shift_a_zero_into_the_vibrations(bad_row):
    text = "VIBRATIONAL FREQUENCIES\n" + "".join(f"{i}: 0.0 cm**-1\n" for i in range(6))
    text += f"{bad_row} cm**-1 ***imaginary mode***\n7: 5.0 cm**-1\n8: 10.0 cm**-1\n"
    assert extract_orca_vibrations(text, 3) is None


def test_orca_marked_imaginary_modes_survive_zero_trimming():
    text = """VIBRATIONAL FREQUENCIES
   0:         0.00 cm**-1
   1:         0.00 cm**-1
   2:         0.00 cm**-1
   3:         0.00 cm**-1
   4:         0.00 cm**-1
   5:         0.00 cm**-1
   6:      -511.81 cm**-1 ***imaginary mode***
   7:       -12.34 cm**-1    1-Bu  ***imaginary mode***
   8:       234.80 cm**-1    2-Ag
"""
    vibrations = extract_orca_vibrations(text, 3)
    assert vibrations is not None
    np.testing.assert_allclose(vibrations.frequencies.m_as("cm^-1"), [-511.81, -12.34, 234.8])
    assert vibrations.source_mode_indices == [6, 7, 8]
    assert vibrations.imaginary_idxs == [0, 1]


@pytest.mark.parametrize(
    ("tiny", "suffix"),
    [
        ("-1.0D-7", ""),
        ("-1.0D-7", " ***imaginary mode***"),
        ("-1.0D-7", " 1-Au  *** imaginary  mode ***"),
        ("1.0e-7", " 1-Au"),
    ],
)
def test_orca_linear_small_nonzero_mode_is_not_an_external_zero(tiny, suffix):
    rows = ["0.00"] * 5 + [tiny, "21", "24", "48"]
    text = "VIBRATIONAL FREQUENCIES\n" + "".join(
        f"{i}: {freq} cm**-1{suffix if i == 5 else ''}\n" for i, freq in enumerate(rows)
    )
    text += "NORMAL MODES\n5 6 7 8\n" + "".join(f"{i} 0.{i} 0.0 0.0 0.0\n" for i in range(9))
    vibrations = extract_orca_vibrations(text, 3)
    assert vibrations is not None
    assert vibrations.source_mode_indices == [5, 6, 7, 8]
    assert vibrations.num_imaginary == int(tiny.startswith("-"))
    assert vibrations.frequencies.magnitude[0] == pytest.approx(float(tiny.replace("D", "e")))
    np.testing.assert_allclose(vibrations.vibration_modes[0].magnitude.ravel(), np.arange(9) / 10)


def test_orca_truncated_frequency_table_does_not_promote_an_external_mode():
    text = "VIBRATIONAL FREQUENCIES\n" + "".join(f"{i}: 0.0 cm**-1\n" for i in range(6))
    text += "6: -121.0 cm**-1 ***imaginary mode***\n7: 234 cm**-1\n"
    vibrations = extract_orca_vibrations(text, 3)
    assert vibrations is not None
    assert vibrations.source_mode_indices == [6, 7]
    assert vibrations.imaginary_idxs == [0]


@pytest.mark.parametrize("labels", [("Ag", "Bu"), ("1-Ag", "2-Bu")])
def test_orca_symmetry_labels_in_normal_mode_blocks(labels):
    text = f"""VIBRATIONAL FREQUENCIES
0: 10.0 cm**-1
1: 20.0 cm**-1
NORMAL MODES
------------
0
{labels[0]}
0 0.1
1 0.2
2 0.3
1
{labels[1]}
0 0.4
1 0.5
2 0.6
"""
    vibrations = extract_orca_vibrations(text, 1)
    assert vibrations is not None
    assert len(vibrations.vibration_modes) == 2
    np.testing.assert_allclose(vibrations.vibration_modes[1].magnitude, [[0.4, 0.5, 0.6]])


@pytest.mark.parametrize("extra_row", ["1 0.7", "0\n0 0.7"])
def test_orca_duplicate_displacements_do_not_overwrite_a_mode(extra_row):
    text = f"""VIBRATIONAL FREQUENCIES
0: -12.0 cm**-1 ***imaginary mode***
NORMAL MODES
0
0 0.1
1 0.2
{extra_row}
2 0.3
"""
    vibrations = extract_orca_vibrations(text, 1)
    assert vibrations is not None
    assert vibrations.num_imaginary == 1
    assert vibrations.vibration_modes == []


@pytest.mark.parametrize(
    "extra",
    [
        "0: 100 1.5\n1: 200 2",
        "1: 200 1e999",
        "1: 100 1.0",
        "1: 1e999 2",
        "1: 200 2.3BAD",
        "1: 200 2.3 4.0 ****",
    ],
)
def test_orca_rejects_bad_spectrum_but_keeps_valid_displacements(extra):
    text = f"""VIBRATIONAL FREQUENCIES
0: 100 cm**-1
1: 200 cm**-1
NORMAL MODES
0 1
0 1 0
1 0 1
2 0 0
IR SPECTRUM
-----------
Mode freq Int
0: 100 1
{extra}
"""
    vibrations = extract_orca_vibrations(text, 1)
    assert vibrations is not None
    assert len(vibrations.IR_intensities) == 0
    np.testing.assert_equal(vibrations.vibration_modes[1].magnitude, [[0, 1, 0]])


def test_orca_last_temperature_block_and_entropy_energy_semantics():
    block = """THERMOCHEMISTRY AT 300K
Temperature ... 300 K
Pressure ... 1 atm
Electronic energy ... -10 Eh
Zero point energy ... 0.1 Eh
Total thermal energy -9.8 Eh
Total Enthalpy ... -9.7 Eh
Final entropy term ... 0.03 Eh
Final Gibbs free energy ... -9.73 Eh
"""
    result = extract_orca_thermochemistry(block + block.replace("300", "600"))
    assert result["temperature"].m_as("K") == 600
    thermal = result["thermal_informations"]
    assert thermal.TCE.m_as("hartree/particle") == pytest.approx(0.2)
    assert thermal.S.m_as("hartree/particle/K") == pytest.approx(0.03 / 600)


@pytest.mark.parametrize("rule", ["--------------", ""])
def test_orca_partial_ir_does_not_consume_following_raman_table(rule):
    text = """VIBRATIONAL FREQUENCIES
 0: 100.0 cm**-1
 1: 200.0 cm**-1
IR SPECTRUM
-----------
Mode freq Int
RAMAN SPECTRUM
--------------
Mode freq Activity Depolarization
 0: 100.0 1.2 0.5
 1: 200.0 2.3 0.7
"""
    text = text.replace("--------------", rule)
    vibrations = extract_orca_vibrations(text, None)
    assert vibrations is not None
    assert len(vibrations.IR_intensities) == 0
    np.testing.assert_allclose(vibrations.raman_activities.magnitude, [1.2, 2.3])


@pytest.mark.parametrize("newline", ["\n", "\r\n", "\r"])
@pytest.mark.parametrize("following", ["CARTESIAN HESSIAN", "UNRELATED MATRIX"])
def test_orca_empty_modes_cannot_borrow_another_matrix(newline, following):
    text = f"""VIBRATIONAL FREQUENCIES
6: -51.0 cm**-1 ***imaginary mode***
7: 25.0 cm**-1
8: 32.0 cm**-1
NORMAL MODES
------------

{following}
-----------------
6 7 8
""" + "".join(f"{i} 0.1 0.2 0.3\n" for i in range(9))
    modes = extract_orca_vibrations(text.replace("\n", newline), 3)
    assert modes.imaginary_idxs == [0]
    assert modes.vibration_modes == []


@pytest.mark.parametrize("first", [True, False])
def test_corrupt_duplicate_displacement_row_invalidates_only_normal_modes(first):
    rows = [f"{i} 0.3 0.4 0.5" for i in range(9)]
    rows.insert(0 if first else len(rows), "0 **** 0.2 0.5")
    text = (
        "VIBRATIONAL FREQUENCIES\n6: -51.0 cm**-1 ***imaginary mode***\n"
        "7: 25.0 cm**-1\n8: 32.0 cm**-1\nNORMAL MODES\n6 7 8\n"
        + "\n".join(rows)
        + "\nIR SPECTRUM\nMode freq Int\n6: -51 1\n7: 25 2\n8: 32 3\n"
    )
    modes = extract_orca_vibrations(text, 3)
    assert modes.source_mode_indices == [6, 7, 8]
    assert modes.vibration_modes == []
    np.testing.assert_array_equal(modes.IR_intensities.m, [1, 2, 3])


@pytest.mark.parametrize("value", ["-0.00", "-51.23"])
def test_orca_full_translation_only_projection_keeps_marked_fourth_mode(value):
    text = """* O   R   C   A *
Program Version 6.0.0
--------------------
CARTESIAN COORDINATES (ANGSTROEM)
--------------------
O 0 0 0
H 0.96 0 0
H -0.24 0.93 0

VIBRATIONAL FREQUENCIES
"""
    text += "".join(f"{i}: 0.00 cm**-1\n" for i in range(3))
    text += f"3: {value} cm**-1 ***imaginary mode***\n"
    text += "".join(f"{i}: {i}.0 cm**-1\n" for i in range(4, 9))
    text += "NORMAL MODES\n3 4 5 6 7 8\n"
    text += "".join(f"{i} -0.15 0.2 0.3 0.4 0.5 0.6\n" for i in range(9))
    text += "****ORCA TERMINATED NORMALLY****\n"
    frame = ORCALogFileParserMemory().parse(text)[0]
    assert frame.vibrations is not None
    assert frame.vibrations.source_mode_indices == [3, 4, 5, 6, 7, 8]
    assert frame.vibrations.imaginary_idxs == [0]
    assert frame.vibrations[0].frequency.m == float(value)
    np.testing.assert_allclose(frame.vibrations.vibration_modes[0].m, -0.15)


def test_orca_short_frequency_table_does_not_imply_translation_only_projection():
    values = [0, 0, 0, -12, 45, 67]
    text = "VIBRATIONAL FREQUENCIES\n" + "".join(f"{i}: {v} cm**-1\n" for i, v in enumerate(values))
    text += "IR SPECTRUM\nMODE FREQ INT\n---------------\n" + "".join(
        f"{i}: {v} {i + 1}\n" for i, v in enumerate(values)
    )
    modes = extract_orca_vibrations(text, 3)
    assert modes.source_mode_indices == list(range(6))
    assert modes.imaginary_idxs == [3]
    np.testing.assert_array_equal(modes.IR_intensities.m, np.arange(1, 7))


def test_orca_spaced_banner_suffices_when_output_stops_before_termination(tmp_path):
    from molop import AutoBytesParser, AutoTextParser
    from molop.io.codec_exceptions import FormatMismatchError

    text = """* O   R   C   A *
Program Version 6.0.0
--------------------
CARTESIAN COORDINATES (ANGSTROEM)
--------------------
H 0 0 0
H 0.8 0 0

VIBRATIONAL FREQUENCIES
5: -123.45 cm**-1 ***imaginary mode***
"""
    assert "ORCA" not in text
    path = tmp_path / "interrupted.out"
    path.write_text(text)
    disk = AutoParser(path, n_jobs=1)[0]
    assert disk.detected_format_id == "orcaout"
    for parsed in (AutoTextParser(text), AutoBytesParser(text.encode()), disk):
        assert parsed.qm_software == "ORCA"
        assert parsed.qm_software_version == "6.0.0"
        assert parsed[0].vibrations.imaginary_idxs == [0]
        assert parsed[0].vibrations.source_mode_indices == [5]
    for invalid in (text.replace("* O   R   C   A *", "ORCA"), text.replace("Program Version", "")):
        with pytest.raises(FormatMismatchError):
            ORCALogFileParserMemory().parse(invalid)


def test_orca_ir_follows_intensity_header_and_skips_misaligned_raman():
    text = """VIBRATIONAL FREQUENCIES
 6: 100.0042 cm**-1
 7: 200.0 cm**-1
IR SPECTRUM
-----------
 Mode freq Int T**2
     cm**-1 km/mol a.u.
 6: 100.00 3.1 0.025 ( 0.05 0.15 0.0)
 7: 200.00 2.4 0.010 ( 0.10 0.0 0.0)
RAMAN SPECTRUM
--------------
 Mode freq Activity Depolarization
 6: 100.00 1.2 0.5
 7: 100.00 2.3 0.7
"""
    vibrations = extract_orca_vibrations(text, None)
    np.testing.assert_allclose(vibrations.IR_intensities.m_as("km/mol"), [3.1, 2.4])
    assert not len(vibrations.raman_activities)


def test_orca_partial_normal_modes_and_incomplete_spectra_do_not_misalign():
    text = """VIBRATIONAL FREQUENCIES
 6: 100.0 cm**-1
 7: 200.0 cm**-1
NORMAL MODES
------------
 6 7
 0 0.1 0.2
IR SPECTRUM
-----------
 Mode freq Int
 7: 200 5.0
"""
    vibrations = extract_orca_vibrations(text, 3)
    assert vibrations is not None
    assert vibrations.vibration_modes == []
    assert len(vibrations.IR_intensities) == 0


def test_orca_coupling_only_output_preserves_sparse_source_atom_indices():
    nmr = extract_orca_nmr("J[2,5](FC) 1 1 1 iso= 2D+1\nJ[2,5](Total) 1 1 1 iso= 21.5", 6)
    assert nmr is not None
    assert nmr.coupling_atom_indices == [2, 5]
    np.testing.assert_allclose(
        nmr.spin_spin_coupling_j.m_as("Hz"), [[np.nan, 21.5], [21.5, np.nan]]
    )
    assert nmr.spin_spin_coupling_j_components["FC"].m_as("Hz")[1, 0] == 20
    assert extract_orca_nmr("Nucleus 0C :\nTotal shielding tensor (ppm):\n1 0 0\n", 1) is None


def test_raman_fields_survive_iteration_filtering_and_public_export():
    vibrations = Vibrations(
        frequencies=np.array([-10, 20]) * atom_ureg.cm_1,
        mode_indices=[6, 7],
        raman_activities=np.array([2, 3]) * atom_ureg.angstrom**4 / atom_ureg.amu,
        raman_depolarization_ratios=np.array([0.5, 0.7]) * atom_ureg.dimensionless,
    )
    imaginary = vibrations.imaginary_vibrations
    assert imaginary.mode_indices == [6]
    assert imaginary[0].raman_activity.magnitude == 2
    assert imaginary[0].raman_depolarization_ratio.magnitude == 0.5
    dumped = vibrations.to_unitless_dump_with_unit_keys()
    assert any(key.startswith("raman_activities (") for key in dumped)
    json.dumps(dumped, allow_nan=False)
    with pytest.raises(ValueError, match="raman_activities must match frequencies"):
        vibrations.model_copy(
            update={"raman_activities": np.array([1]) * atom_ureg.angstrom**4 / atom_ureg.amu}
        ).validate_mode_metadata()


@pytest.mark.orca_output_corpus
def test_orca_structure_only_skips_additional_properties():
    path = CORPUS / "local/H2O_hess_orca.out"
    frame = ORCALogFileParserMemory(only_extract_structure=True).parse(
        path.read_text(encoding="utf-8")
    )[-1]
    assert len(frame.atoms) == 3
    for name in (
        "energies",
        "forces",
        "molecular_orbitals",
        "bond_orders",
        "thermal_informations",
        "vibrations",
        "nmr",
        "total_spin",
    ):
        assert getattr(frame, name) is None


def test_optimization_failed_despite_run_done_marker():
    status = extract_orca_geometry_optimization_status(
        "THE OPTIMIZATION DID NOT CONVERGE\nOPTIMIZATION RUN DONE"
    )
    assert status is not None and status.geometry_optimized is False


@pytest.mark.parametrize("value", ["1D+999", "3bad", "1.0d+"])
def test_invalid_expectation_values_do_not_create_spin(value):
    assert extract_orca_total_spin("Expectation value of <S**2> : " + value) is None


def test_invalid_thermal_units_and_overflows_leave_other_terms_intact():
    data = extract_orca_thermochemistry(
        """Scaling factor for frequencies = 1e999
THERMOCHEMISTRY AT 298.15K
Temperature ... 298.15 Eh
Pressure ... 1 K
Electronic energy ... -21.00 Eh
Zero point energy ... 1D999 Eh
Total correction ... 0.13 AMU
Total Enthalpy ... -20.99 Eh
Final Gibbs free energy ... -20.98 K
Final entropy term ... 0.01 Eh
Total Mass ... 44 K
G-E(el) ... 1D999 Eh
Rotational constants in cm-1: 1.2 1D999 1.4
Cut-Off Frequency ... 2D999 cm^-1
"""
    )
    assert set(data) == {"thermal_informations"}
    info = data["thermal_informations"]
    assert info.H_T.m_as("hartree/particle") == pytest.approx(-20.99)
    assert info.TCH.m_as("hartree/particle") == pytest.approx(0.01)
    for field in (
        "temperature",
        "pressure",
        "ZPVE",
        "U_0",
        "S",
        "TCE",
        "G_T",
        "TCG",
        "molecular_mass",
        "rotational_constants",
        "frequency_scale_factor",
        "low_frequency_cutoff",
    ):
        assert getattr(info, field) is None, field


@pytest.mark.orca_output_corpus
@pytest.mark.parametrize("only_last", [False, True])
def test_orca_each_optimization_step_uses_its_own_imaginary_mode(only_last):
    path = CORPUS / "local/test_ts_reopt_optts_orca.out"
    parsed = ORCALogFileParserMemory(only_last_frame=only_last, capture_source_evidence=True).parse(
        path.read_text()
    )
    expected = [(-178.90, 0.274859), None, (-511.81, 0.268035)]
    # The last geometry is marked converged, without a new table of metrics.
    # The preceding step still reports a failed energy-change criterion.
    assert parsed.closest_optimized_frame is parsed.sort_by_optimization[0] is parsed[-1]
    if only_last:
        expected = expected[-1:]
    for frame, pair in zip(parsed, expected, strict=True):
        if pair is None:
            assert frame.vibrations is None and not frame.is_TS
            continue
        frequency, dx = pair
        assert frame.is_TS
        imaginary = frame.vibrations.imaginary_vibrations
        assert imaginary.source_mode_indices == [6]
        assert imaginary.frequencies.m_as("cm**-1").tolist() == pytest.approx([frequency])
        assert imaginary.vibration_modes[0].magnitude[0, 0] == pytest.approx(dx)


@pytest.mark.parametrize(
    "suffix",
    [
        "***imaginary mode***",
        " ***IMAGINARY MODE***",
        " ***imaginary mode***   1-Bu",
        " 1-Bu  *** imaginary mode ***",
        " 1-Bu***imaginary mode***",
        " ***imaginary mode***1-Bu",
    ],
)
def test_orca_imaginary_marker_next_to_symmetry_label_or_unit(suffix):
    text = (
        f"VIBRATIONAL FREQUENCIES\n6: -11.9 cm**-1{suffix}\n7: 100.1 cm**-1 1-Ag\n8: 241.1 cm**-1\n"
    )
    modes = extract_orca_vibrations(text, 3)
    assert modes is not None
    assert modes.reported_imaginary == [True, False, False]
    assert modes.imaginary_idxs == [0]
    assert modes.source_mode_indices == [6, 7, 8]


@pytest.mark.parametrize("first", [True, False])
@pytest.mark.parametrize(
    "row",
    [
        "{i}: -12.3 ***imaginary mode***",
        "{i}: **** CM**-1 ***IMAGINARY MODE***",
        "{i}: -12.3 cm**",
        "{i}: -12.3",
        "{i} -12.3 cm**-1",
        "{i}; -12.3 cm**-1",
        "x: -12.3 cm**-1 ***imaginary mode***",
    ],
)
def test_corrupt_external_rows_cannot_turn_an_imaginary_mode_into_a_minimum(first, row):
    rows = [f"{i}: 12.50 cm**-1" for i in range(6, 9)]
    rows.insert(0 if first else len(rows), row.format(i=5 if first else 9))
    assert extract_orca_vibrations("VIBRATIONAL FREQUENCIES\n" + "\n".join(rows), 3) is None


def test_explicit_imaginary_marker_survives_rounding_to_zero_and_batch_filters(tmp_path):
    from molop.io.logic.gaussian.log.parsers.G16LogFileParser import G16LogFileParserMemory

    source = (CORPUS / "local" / "test_ts_reopt_optts_orca.out").read_text()
    text = source.replace(
        "-178.90 cm**-1 ***imaginary mode***", "-0.00 cm**-1 ***imaginary mode***"
    )
    text = text.replace("-511.81 cm**-1 ***imaginary mode***", "0.00 cm**-1 ***imaginary mode***")
    path = tmp_path / "marked.out"
    path.write_text(text)
    batch = AutoParser(path, n_jobs=1)
    assert len(batch) == 1
    assert len(batch.filter_state("no-img", n_jobs=1)) == 0
    assert len(batch.filter_state("ts", n_jobs=1)) == 1
    model = batch[0]
    for frame in (model[0], model[2]):
        modes = frame.vibrations
        assert frame.is_TS
        assert modes[0].frequency.m_as("cm^-1") == 0
        assert modes[0].is_imaginary and modes[0].reported_imaginary
        assert modes.imaginary_idxs == [0]
        assert modes.source_mode_indices[0] == 6
        assert modes.to_ir_spectrum().bands[0].metadata["reported_imaginary"] is True
        subset = modes.imaginary_vibrations
        assert subset.reported_imaginary == [True]
        assert Vibrations.model_validate(modes.model_dump()).imaginary_idxs == [0]
        assert len(frame.get_QRC(ratio=0.1)) == 2
    generated = model.format_transform("fakeg", frame="all")
    reparsed = G16LogFileParserMemory().parse(generated)
    for idx in [0, 2]:
        assert reparsed[idx].vibrations.frequencies.magnitude[0] == 0
        assert reparsed[idx].vibrations.imaginary_idxs == [0]
    assert generated.count("MolOP imaginary modes: 1\n") == 2
    corrupt = generated.replace("MolOP imaginary modes: 1", "MolOP imaginary modes: 0", 1)
    rejected = G16LogFileParserMemory().parse(corrupt)
    assert rejected[0].vibrations is None
    assert rejected[2].vibrations.imaginary_idxs == [0]


def test_reported_imaginary_flags_are_aligned_with_each_mode():
    modes = extract_orca_vibrations(
        "VIBRATIONAL FREQUENCIES\n6: -0.00 cm**-1\n7: 0.00 cm**-1***imaginary mode***1-Bu\n8: -19.45 cm**-1\n",
        3,
    )
    assert modes is not None
    assert modes.reported_imaginary == [False, True, False]
    assert modes.imaginary_idxs == [1, 2]
    assert [v.is_imaginary for v in modes] == [False, True, True]
    assert modes.imaginary_vibrations.reported_imaginary == [True, False]
    with pytest.raises(ValueError, match="reported_imaginary"):
        Vibrations(frequencies=modes.frequencies, reported_imaginary=[True])


_ABSORPTION = (
    "ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS\n"
    "Transition Energy Energy Wavelength fosc(D2) D2 DX DY DZ\n"
    "(eV) (cm-1) (nm) (au**2) (au) (au) (au)\n"
)
_TRANSITION = "0-1Ag -> 1-1Bu 5.352001 43168.0 231.7 0.15 0.01 0.1 0.0 0.0\n"


@pytest.mark.parametrize("source_roots", [[], [1], [2], [1, 2], [2, 1]])
@pytest.mark.parametrize("reverse", [False, True])
def test_orca_degenerate_absorption_roots_keep_individual_strengths(source_roots, reverse):
    header = "".join(
        f"STATE {root}: E= 0.196688 au 5.352 eV Sym: Bu Mult 1\n" for root in source_roots
    )
    rows = [
        _TRANSITION,
        _TRANSITION.replace("1-1Bu", "2-1Bu")
        .replace("0.15", "0.25")
        .replace("0.1 0.0 0.0", "0.0 0.1 0.0"),
    ]
    if reverse:
        rows.reverse()
    states = extract_orca_electronic_states(header + _ABSORPTION + "".join(rows), "TDDFT")
    assert states is not None
    assert len(states) == 2
    by_root = {state.root: state for state in states}
    assert [by_root[r].oscillator_strength for r in [1, 2]] == pytest.approx([0.15, 0.25])
    for r, state in by_root.items():
        assert state.properties["absorption_root"] == r
        assert state.transition_dipole.units == atom_ureg.debye
        np.testing.assert_allclose(
            state.transition_dipole.m_as("elementary_charge * bohr"), np.eye(3)[r - 1] * 0.1
        )
    bundle = states.to_property_bundle()
    assert len(bundle.transitions["electronic"]) == len(bundle.tables["electronic_states"]) == 2
    json.dumps(bundle.to_unitless_dump_with_unit_keys(), allow_nan=False)


@pytest.mark.parametrize("token", ["5.352001", "43168.0", "231.7", "0.15", "0.01", "0.1 "])
def test_orca_absorption_overflow_never_exports_nonfinite_values(token):
    row = _TRANSITION.replace(token, "1D+999 ", 1)
    assert extract_orca_electronic_states(_ABSORPTION + row, None) is None


@pytest.mark.parametrize(
    "line",
    [
        "STATE 1: E= 0.196688 au 1D+999 eV",
        "STATE 1: E= 1E999 au 5.352 eV",
        "STATE 1: E= 0.196688 au\n5.352 eV",
        "STATE 1: E= 0.196688 au 5.352 eVbad",
        "IGNORED STATE 1: E= 0.196688 au 5.352 eV",
    ],
)
def test_orca_state_requires_one_complete_finite_row(line):
    assert extract_orca_electronic_states(line + "\n", None) is None


def test_orca_absorption_handles_scientific_notation_in_rounded_state_energy():
    state = "STATE 1: E= 0.196688 au 0.5352D+01 eV Sym: Bu Mult 1\n"
    states = extract_orca_electronic_states(
        state + _ABSORPTION + _TRANSITION.replace("5.352001", "5.352410"), None
    )
    assert states is not None and len(states) == 1
    assert states[0].oscillator_strength == pytest.approx(0.15)


@pytest.mark.parametrize(
    ("eps", "expected"),
    [
        ("7.83550D+01", 78.355),
        ("+78.355", 78.355),
        ("7.8D-", None),
        ("1e999", None),
        ("7.8bad", None),
        ("", None),
    ],
)
def test_orca_cpcm_uses_only_complete_final_dielectric_values(eps, expected):
    from molop.io.logic.orca.log.frame_parsers._orca_extractors import extract_orca_solvent

    solvent = extract_orca_solvent(
        "CPCM SOLVATION MODEL\n  Epsilon ... 2.0\n"
        f"  Epsilon ... {eps}\n  Epsilon function type ... CPCM\nSolvent: ... WATER\n"
    )
    assert solvent.solvent_model == "CPCM" and solvent.solvent == "water"
    assert solvent.solvent_epsilon == expected


@pytest.mark.orca_output_corpus
@pytest.mark.parametrize(
    ("filename", "name", "model", "epsilon"),
    [
        ("local/opt_orca.out", "water", "CPCM", 80.4000),
        ("cclib/basicORCA6.0/water_hf_solvent_cpcm.log", "custom", "CPCM", 2.3741),
        ("cclib/basicORCA6.0/water_hf_solvent_smd.log", "toluene", "SMD", 2.3741),
    ],
)
def test_orca_printed_input_cannot_erase_observed_solvent_parameters(
    filename, name, model, epsilon
):
    parsed = ORCALogFileParserMemory().parse((CORPUS / filename).read_text())
    for source in (parsed, parsed[0], parsed[-1]):
        assert source.solvent.solvent_epsilon == pytest.approx(epsilon)
        assert source.solvent.solvent == name
        assert source.solvent.solvent_model == model
    assert parsed.solvent is not parsed[0].solvent
    if len(parsed) > 1:
        assert parsed[0].solvent is not parsed[-1].solvent


@pytest.mark.orca_output_corpus
def test_orca_solvent_constants_are_observed_per_step():
    text = (
        (CORPUS / "local/opt_orca.out")
        .read_text()
        .replace("...      80.4000", "...      79.8000", 1)
    )
    parsed = ORCALogFileParserMemory().parse(text)
    last = ORCALogFileParserMemory(only_last_frame=True).parse(text)
    assert parsed[0].solvent.solvent_epsilon == 79.8
    assert parsed[-1].solvent.solvent_epsilon == last[0].solvent.solvent_epsilon == 80.4
    assert parsed[0].solvent.solvent == last[0].solvent.solvent == "water"


def test_orca_coordinate_gaps_do_not_silently_drop_remaining_atoms():
    text = "-----\nCARTESIAN COORDINATES (ANGSTROEM)\n-----\nO 0 0 0\n\nH 0 0 1\nH 0 1 0\n\n"
    atoms, coords, _ = extract_orca_coords(text + "FINAL SINGLE POINT ENERGY -76.0")
    assert atoms == [8, 1, 1]
    np.testing.assert_allclose(coords.m_as("angstrom")[-1], [0, 1, 0])


@pytest.mark.parametrize("row", ["H 0 0", "H 0 1.0E 0", "H 0 nan 0", "H 0 1 0 1"])
def test_orca_damaged_continuation_after_blank_does_not_shorten_coordinates(row):
    text = "-----\nCARTESIAN COORDINATES (ANGSTROEM)\n-----\nO 0 0 0\n\n" + row
    with pytest.raises(ValueError, match="coordinate row"):
        extract_orca_coords(text)


@pytest.mark.parametrize(
    "title, rows",
    [
        ("CARTESIAN GRADIENT", "1 H : +1D-2 2 3\n\n2 O : 4 5 6"),
        ("CARTESIAN GRADIENT (NUMERICAL)", "1 H : 1d-2 2 3\n\n2 O : 4 5 6"),
        ("CARTESIAN GRADIENT (ANALYTIC)", "0: .01 2 3\n\n1: 4 5 6"),
    ],
)
def test_orca_indented_tables_keep_forces_and_energy_on_the_right_frame(title, rows):
    base = "-----\nCARTESIAN COORDINATES (ANGSTROEM)\n-----\nH 0 0 0\nO 0 0 1\n\n"
    current = (
        "   -----\n\tCARTESIAN COORDINATES (ANGSTROEM)\n  -----\nH 0 0 0\nO 0 0 2\n\n"
        f"  -----\n   {title}\n \t-----\n{rows}\n\nFINAL SINGLE POINT ENERGY -75.0"
    )
    text = ("* O   R   C   A *\nProgram Version 6.0.1\n" + base + current).replace("\n", "\r\n")
    first, second = ORCALogFileParserMemory(capture_source_evidence=True).parse(text)
    assert first.frame_content + second.frame_content == text
    assert first.forces is None and first.energies is None
    for frame in (second, ORCALogFileParserMemory(only_last_frame=True).parse(text)[0]):
        assert frame.coords.m[1, 2] == 2
        assert frame.energies.total_energy.m_as("hartree") == -75
        np.testing.assert_allclose(
            frame.forces.m_as("hartree/bohr"), [[-0.01, -2, -3], [-4, -5, -6]]
        )
    assert extract_orca_forces(text.replace("4 5 6", "4 5"), 2, [1, 8]) is None


@pytest.mark.parametrize("last", [True, False])
def test_orca_truncated_optimization_respects_the_printed_atom_count(last):
    text = (CORPUS / "local/h2o_orca_v5_charges.out").read_text()
    text += "\n-----\nCARTESIAN COORDINATES (ANGSTROEM)\n-----\nO 0 0 0\nH 0 0 1"
    with pytest.raises(ValueError, match="atom count"):
        ORCALogFileParserMemory(only_last_frame=last).parse(text)


@pytest.mark.parametrize("mass", ["-1.008", "0.0"])
def test_orca_invalid_masses_are_not_preserved(mass):
    text = f"-----\nCARTESIAN COORDINATES (A.U.)\n-----\n0 H 1.0 0 {mass} 0.0 0.0 0.0\n"
    assert extract_orca_atomic_masses(text) is None
