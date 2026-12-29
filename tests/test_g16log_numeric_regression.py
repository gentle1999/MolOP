from pathlib import Path

import numpy as np
import pytest

from molop import AutoFileParser, AutoParser
from molop.io.logic.gaussian.log.frame_parsers._g16_extractors import (
    ParseState,
    extract_archive_tail_payload_from_state,
    extract_electric_dipole_and_polarizability_from_state,
    extract_energies_and_total_spin_from_state,
    extract_forces_from_state,
    extract_hessian_from_state,
    extract_populations_from_state,
    extract_thermal_infos_from_state,
    extract_vibrations_from_state,
)
from molop.io.logic.gaussian.log.frame_parsers._g16_shared import _extract_labeled_float_tokens
from molop.io.logic.gaussian.log.locators import (
    LocatedTextBlock,
    locate_g16_section_frames,
    locate_g16_sections,
)
from molop.io.logic.gaussian.log.parsers._g16_log_patterns import g16_log_patterns
from molop.io.logic.gaussian.log.parsers._g16log_archive_tail import (
    parse_archive_tail_energies,
    parse_archive_tail_hessian,
    parse_archive_tail_polarizability,
    parse_archive_tail_thermal_infos,
)
from molop.io.logic.gaussian.log.parsers.G16LogFileParser import G16LogFileParserMemory


MERGED_FREQUENCY_FIXTURE = (
    Path(__file__).resolve().parent / "test_files" / "g16log" / "3-m-Py_anion_Opt.log"
)
TERMINAL_ARCHIVE_ENERGY_FIXTURE = (
    Path(__file__).resolve().parent
    / "test_files"
    / "g16log"
    / "000000000000_000016928457_00_conf_01_ts.107c60f3cfcb.log"
)
LINEAR_ROTATIONAL_CONSTANT_FIXTURE = (
    Path(__file__).resolve().parent / "test_files" / "g16log" / "109920.log"
)
THERMOCHEMISTRY_LINEAR_FIXTURE = (
    Path(__file__).resolve().parent / "test_files" / "g16log" / "dsgdb9nsd_000484-1+.log"
)


def _located_frame_texts(file_content: str) -> list[str]:
    return [
        frame.text(file_content)
        for section in locate_g16_sections(file_content)
        for frame in locate_g16_section_frames(file_content, section)
    ]


def test_g16log_patterns_expose_named_groups_for_parser_fields() -> None:
    keywords_match = g16_log_patterns.KEYWORDS.search("#p hf/sto-3g\n -----")
    title_match = g16_log_patterns.TITLE.search("----\nwater\n----")
    polar_match = g16_log_patterns.EXACT_POLARIZABILITY.search(
        "Exact polarizability: 1.000 2.000 3.000 4.000 5.000 6.000"
    )
    before_force_match = g16_log_patterns.DIPOLE_BEFORE_FORCE.search(" 1.00000000D+00")

    assert keywords_match is not None
    assert keywords_match.group("keywords") == "#p hf/sto-3g"
    assert title_match is not None
    assert title_match.group("title") == "water"
    assert polar_match is not None
    assert polar_match.group("xx").strip() == "1.000"
    assert polar_match.group("zz").strip() == "6.000"
    assert before_force_match is not None
    assert before_force_match.group("value").strip() == "1.00000000D+00"


@pytest.mark.parametrize("only_last_frame", [False, True])
def test_scan_archive_energy_matches_final_geometry(only_last_frame: bool) -> None:
    path = MERGED_FREQUENCY_FIXTURE.with_name("TEST-2H2O-SCAN.log")
    frames = G16LogFileParserMemory(
        only_last_frame=only_last_frame, capture_source_evidence=True
    ).parse(path.read_text(encoding="utf-8"))
    frame = frames[-1]
    coords = frame.coords.m_as("angstrom")
    assert np.linalg.norm(coords[1] - coords[0]) == pytest.approx(1.036634, abs=1e-6)
    assert frame.energies.reference_energy.m_as("hartree") == pytest.approx(-176.6835373, abs=1e-9)
    assert frame.energies.total_energy.m_as("hartree") == pytest.approx(-176.6835373, abs=1e-9)
    if not only_last_frame:
        np.testing.assert_allclose(frames[-2].coords.m_as("angstrom"), coords, atol=1e-6)
        assert frames[-2].energies.reference_energy.m_as("hartree") == pytest.approx(
            -176.6835373, abs=1e-7
        )


def test_archive_energy_vectors_require_a_recognized_job_type_and_complete_values() -> None:
    fields = "HF=-2.1,\r\n -2.2D+00\\MP2=-2.20, -2.31\\"
    energies = parse_archive_tail_energies("1\\1\\GINC-TEST\\Scan\\" + fields)
    assert energies is not None
    assert energies["reference_energy"].m_as("hartree") == pytest.approx(-2.2)
    assert energies["mp2_energy"].m_as("hartree") == pytest.approx(-2.31)
    assert parse_archive_tail_energies("1\\1\\GINC-TEST\\Other\\" + fields) is None
    assert parse_archive_tail_energies("1\\1\\GINC-TEST\\Scan\\HF=-2.1,****\\") is None


def test_default_g16log_parser_handles_concatenated_frequency_values() -> None:
    batch = AutoParser(str(MERGED_FREQUENCY_FIXTURE), n_jobs=1)
    frame = batch[0][-1]
    vibrations = frame.vibrations

    assert vibrations is not None
    assert len(vibrations.frequencies) == 51
    assert len(vibrations.reduced_masses) == 51
    assert len(vibrations.force_constants) == 51
    assert len(vibrations.IR_intensities) == 51
    assert vibrations.axis_order == ("mode", "atom", "cartesian")
    assert vibrations.atom_order == "source"
    assert vibrations.normalization == "unknown"
    assert vibrations.mass_weighting == "unknown"


def test_linear_rotational_constant_overflow_marker_maps_to_infinity() -> None:
    file_model = AutoParser(
        str(LINEAR_ROTATIONAL_CONSTANT_FIXTURE),
        parser_detection="g16log",
        n_jobs=1,
    )[0]

    marked_frame = next(
        frame
        for frame in file_model
        if frame.rotation_constants is not None
        and np.isinf(frame.rotation_constants.to("GHz").magnitude).any()
    )
    constants = marked_frame.rotation_constants.to("GHz").magnitude

    assert constants.tolist() == pytest.approx([np.inf, 19.4684817, 19.4684613])
    dump = marked_frame.to_unitless_dump_with_unit_keys(include={"rotation_constants"})
    values = dump["rotation_constants (gigahertz)"]
    assert values[0] is None
    assert values[1:] == pytest.approx([19.4684817, 19.4684613])
    array = marked_frame.to_unitless_dump_with_unit_keys(
        include={"rotation_constants"}, array_mode="ndarray"
    )["rotation_constants (gigahertz)"]
    assert np.isnan(array[0])
    assert array[1:].tolist() == pytest.approx(values[1:])
    assert np.isposinf(marked_frame.rotation_constants.magnitude[0])


def test_thermochemistry_rotational_constant_overflow_marker_maps_to_infinity() -> None:
    file_model = AutoParser(
        str(THERMOCHEMISTRY_LINEAR_FIXTURE),
        parser_detection="g16log",
        n_jobs=1,
    )[0]
    thermal = next(
        frame.thermal_informations
        for frame in file_model
        if frame.thermal_informations is not None
        and frame.thermal_informations.rotational_constants is not None
    )

    constants = thermal.rotational_constants.to("GHz").magnitude
    assert constants.tolist() == pytest.approx([np.inf, 1.38922, 1.38922])
    dumped = thermal.to_unitless_dump_with_unit_keys()
    values = dumped["rotational_constants (gigahertz)"]
    assert values[0] is None
    assert values[1:] == pytest.approx([1.38922, 1.38922])
    assert np.isposinf(thermal.rotational_constants.magnitude[0])
    np.testing.assert_allclose(
        thermal.rotational_temperatures.m_as("K"), [np.inf, 0.06667, 0.06667]
    )
    assert dumped["rotational_temperatures (kelvin)"][0] is None
    np.testing.assert_allclose(
        thermal.moments_of_inertia.m_as("amu*bohr**2"), [0.00005, 1299.10068, 1299.10073]
    )


def test_principal_moments_keep_each_fixed_width_axis_and_match_the_geometry():
    model = G16LogFileParserMemory().parse(TERMINAL_ARCHIVE_ENERGY_FIXTURE.read_text())
    frame = next(
        f
        for f in model
        if f.thermal_informations and f.thermal_informations.moments_of_inertia is not None
    )
    printed = frame.thermal_informations.moments_of_inertia.m_as("amu*bohr**2")
    np.testing.assert_allclose(printed, [1758.88741, 2332.37495, 2632.79392])
    xyz = frame.coords.m_as("bohr")
    masses = frame.atomic_masses.m_as("amu")
    centered = xyz - np.average(xyz, weights=masses, axis=0)
    second_moment = (centered.T * masses) @ centered
    inertia = np.eye(3) * np.trace(second_moment) - second_moment
    np.testing.assert_allclose(printed, np.linalg.eigvalsh(inertia), rtol=2e-5)


@pytest.mark.parametrize(
    "raw,expected",
    [
        ("5108.995428740.60139**********", [5108.99542, 8740.60139, np.inf]),
        ("6151.26199********************", [6151.26199, np.inf, np.inf]),
        ("******************************", [np.inf, np.inf, np.inf]),
        ("0.1 2.0 3.00", [0.1, 2.0, 3.0]),
        ("1.0 2.0", None),
        ("123456789012345678901234567890", None),
        ("*********8xxx10.5 4.0", None),
    ],
)
def test_principal_moments_represent_each_overflow_marker_without_shifting_columns(raw, expected):
    block = f"""
 - Thermochemistry -
 Principal axes and moments of inertia in atomic units:
                           1         2         3
     Eigenvalues --  {raw}
 Zero-point correction= 0.001
 Rotational           0.000000D+00    0.0000    0.0000
"""
    thermal = extract_thermal_infos_from_state(ParseState(block))
    if expected is None:
        assert "moments_of_inertia" not in thermal
    else:
        np.testing.assert_allclose(thermal["moments_of_inertia"].m_as("amu * bohr**2"), expected)


def test_g16log_vibrational_temperatures_reference_frequency_mode_indices() -> None:
    frame = AutoParser(
        str(TERMINAL_ARCHIVE_ENERGY_FIXTURE),
        parser_detection="g16log",
        n_jobs=1,
    )[0][-1]

    assert frame.vibrations is not None
    assert frame.thermal_informations is not None
    temperatures = frame.thermal_informations.vibrational_temperatures
    mode_indices = frame.thermal_informations.vibrational_temperature_mode_indices
    assert temperatures is not None
    assert mode_indices is not None
    expected_indices = [
        mode_index
        for mode_index, frequency in enumerate(frame.vibrations.frequencies)
        if frequency.magnitude > 0
    ]
    assert mode_indices == expected_indices
    assert len(mode_indices) == len(temperatures)


def test_extract_labeled_float_tokens_handles_concatenated_polarizability_values() -> None:
    approx_line = "Approx polarizability: 907.677  15.5261217.377 -79.003-102.3351272.481"
    before_force_line = "Polarizability= 7.08599298D+00-1.00725577D+00 6.37248853D+00"

    assert _extract_labeled_float_tokens(
        approx_line, "Approx polarizability:", expected_count=6, decimal_places=3
    ) == [
        907.677,
        15.526,
        1217.377,
        -79.003,
        -102.335,
        1272.481,
    ]
    assert _extract_labeled_float_tokens(
        before_force_line, "Polarizability=", expected_count=3, decimal_places=8
    ) == [
        7.08599298,
        -1.00725577,
        6.37248853,
    ]


def test_g16log_file_running_time_is_accumulated_into_model_field() -> None:
    fixture = Path(__file__).resolve().parent / "test_files" / "g16log" / "H2O.log"
    parser = G16LogFileParserMemory()
    parsed = parser.parse(fixture.read_text(encoding="utf-8"))

    assert parsed.running_time is not None
    assert parsed.running_time.to("second").m == pytest.approx(5.8)
    assert parsed.wall_time.to("second").m == pytest.approx(5.8)
    assert parsed.cpu_time.to("second").m == pytest.approx(96.7)


def test_g16log_thermochemistry_cv_and_entropy_follow_gaussian_header() -> None:
    fixture = Path(__file__).resolve().parent / "test_files" / "g16log" / "H2O.log"
    frame = AutoParser(str(fixture), parser_detection="g16log", n_jobs=1)[0][-1]

    assert frame.thermal_informations is not None
    assert frame.thermal_informations.C_V.to("cal/mol/K").m == pytest.approx(5.998)
    assert frame.thermal_informations.S.to("cal/mol/K").m == pytest.approx(46.532)


def test_default_g16log_parser_uses_archive_energy_for_terminal_frequency_frame() -> None:
    batch = AutoParser(str(TERMINAL_ARCHIVE_ENERGY_FIXTURE), parser_detection="g16log", n_jobs=1)
    file_model = batch[0]
    last_frame = file_model[-1]

    assert file_model.is_error is False
    assert last_frame.status is None
    assert last_frame.is_error is None
    assert last_frame.energies is not None
    assert last_frame.energies.reference_energy is not None
    assert last_frame.energies.reference_energy.to("hartree").m == pytest.approx(-502.1233491)


def test_g16log_archive_tail_payload_extracts_thermal_and_polar_fields() -> None:
    frames = _located_frame_texts(TERMINAL_ARCHIVE_ENERGY_FIXTURE.read_text(encoding="utf-8"))

    optimization_tail = extract_archive_tail_payload_from_state(ParseState(frames[25]))
    optimization_polar = optimization_tail["polarizability"]
    assert optimization_polar["dipole"].m_as("elementary_charge * bohr").tolist() == pytest.approx(
        [-0.9067916, 0.1321581, -0.9767749]
    )
    assert optimization_polar["traceless_quadrupole"].m_as(
        "elementary_charge * bohr**2"
    ).tolist() == (
        pytest.approx([-1.3650278, 3.8055608, -2.4405331, -0.0883569, -4.3998293, -0.0069285])
    )

    frequency_tail = extract_archive_tail_payload_from_state(ParseState(frames[-1]))
    frequency_thermal = frequency_tail["thermal_informations"]
    assert frequency_thermal["ZPVE"].to("hartree / particle").magnitude == pytest.approx(0.2847577)
    assert frequency_thermal["TCE"].to("hartree / particle").magnitude == pytest.approx(0.2990909)

    frequency_polar = frequency_tail["polarizability"]
    assert frequency_polar["dipole"].m_as("elementary_charge * bohr").tolist() == pytest.approx(
        [-0.6597763, -0.0350057, -1.2277048]
    )
    assert frequency_polar["polarizability_tensor"].to("bohr ** 3").magnitude.tolist() == (
        pytest.approx([127.3525155, -2.1083289, 150.7303896, -6.5742126, 3.3900566, 119.0969191])
    )


def test_gaussian_response_uses_the_debye_column_and_named_components():
    block = """
 Electric dipole moment (input orientation):
                (au)            (Debye)          (10**-30 SI)
   Tot        0.672513D+00      0.170936D+01      0.570180D+01
   z          0.411724D+00      0.104650D+01      0.349074D+01
   x          0.531749D+00      0.135157D+01      0.450836D+01
   y          0.000000D+00      0.000000D+00      0.000000D+00
 Dipole polarizability, Alpha (input orientation).
   iso        0.270380D+01      0.400662D+00      0.445797D+00
 --------------------
"""
    response = extract_electric_dipole_and_polarizability_from_state(ParseState(block))
    np.testing.assert_allclose(response["dipole"].m_as("debye"), [1.35157, 0, 1.04650])
    assert response["isotropic_polarizability"].m_as("bohr**3") == pytest.approx(2.7038)
    assert "polarizability_tensor" not in response
    bad = block.replace("   y ", "   x ")
    response = extract_electric_dipole_and_polarizability_from_state(ParseState(bad))
    assert "dipole" not in response


def test_numerical_derivatives_retain_the_reference_dipole():
    source = (MERGED_FREQUENCY_FIXTURE.parent / "test_ccsd.log").read_text()
    assert "Re-enter D2Numr:" in source and "Tot=              0.0048" in source
    frames = G16LogFileParserMemory().parse(source)
    assert len(frames) == 3
    for frame in frames:
        np.testing.assert_allclose(frame.polarizability.dipole.m_as("debye"), np.zeros(3))


def test_gaussian_archive_only_accepts_complete_numeric_fields():
    source = r"\Dipole=1.D-1,0,2.5E+0\Polar=1.,2.,3.,4.,5.,6.\Quadrupole=1.,2.,-3.,0.,0.,1.D-2\End"
    polar = parse_archive_tail_polarizability(source)
    np.testing.assert_allclose(polar["dipole"].m_as("elementary_charge * bohr"), [0.1, 0, 2.5])
    assert "quadrupole" not in polar
    assert polar["traceless_quadrupole"].m_as("elementary_charge * bohr**2")[-1] == pytest.approx(
        0.01
    )
    assert "polarizability_tensor" not in parse_archive_tail_polarizability(
        source.replace("6.", "6.XXX")
    )


def test_gaussian_archive_hessian_checks_every_value_and_the_cartesian_shape():
    text = r"NImag=1\\1.D-1,-.2,+0.3,0,0.,-2e-1\\0.,0.,0.\\"
    matrix = parse_archive_tail_hessian(text)
    np.testing.assert_allclose(matrix.magnitude, [[0.1, -0.2, 0], [-0.2, 0.3, 0], [0, 0, -0.2]])
    assert parse_archive_tail_hessian(text, num_atoms=2) is None
    for invalid in ("0.0bad", "", "nan", "1e999", "1_2"):
        assert parse_archive_tail_hessian(text.replace("+0.3", invalid)) is None
    assert parse_archive_tail_hessian(r"NImag=1\\1.,0.,1.\\") is None


def test_gaussian_wrong_size_archive_hessian_does_not_discard_the_frame():
    source = (MERGED_FREQUENCY_FIXTURE.parent / "water_raman_hf_sto3g.log").read_text()
    source = source.replace("Force constants in Cartesian coordinates:", "Matrix omitted:")
    before, tail = source.split(r"NImag=0\\")
    _, after = tail.split("\\\\", 1)
    # Six values are a valid packed 3 x 3 matrix, but water requires 9 x 9.
    block = before + r"NImag=0\\1.,0.,1.,0.,0.,1.\\" + after
    frame = G16LogFileParserMemory().parse(block)[-1]
    assert frame.hessian is None and frame.hessian_axis_order is None
    assert frame.atoms == [8, 1, 1] and len(frame.vibrations) == 3


@pytest.mark.parametrize("ending", ["", "\n", "\n - Thermochemistry -\n", "\n --------------\n"])
def test_gaussian_vibration_block_can_end_without_the_usual_separator(ending):
    block = (
        " Harmonic frequencies (cm**-1), IR intensities (KM/Mole), Raman scattering\n"
        "      1\n"
        " Frequencies -- -2.5D-1\n"
        " IR Inten    -- 0.00\n"
        " Atom  AN      X      Y      Z\n"
        " 1 1  0 0 0.1\n"
        " 2 1  0 0 -0.1" + ending
    )
    state = ParseState(block)
    result = extract_vibrations_from_state(state, atoms=[1, 1])
    assert result is not None
    np.testing.assert_equal(result["frequencies"].m, [-0.25])
    np.testing.assert_equal(result["IR_intensities"].m, [0.0])
    np.testing.assert_equal(result["vibration_modes"][0].m[:, 2], [0.1, -0.1])
    if "Thermochemistry" in ending:
        assert "Thermochemistry" in state.remaining_content


@pytest.mark.parametrize("reader", ["auto", "g16log", "memory"])
def test_gaussian_reader_recovers_xtb_g98_modes_without_placeholder_columns(reader):
    path = MERGED_FREQUENCY_FIXTURE.parents[1] / "xtbout" / "water_raman_ptb_6_7_1.g98"
    if reader == "memory":
        parsed = G16LogFileParserMemory().parse(path.read_text(encoding="utf-8").rstrip())
    else:
        parsed = AutoFileParser(path, parser_detection=reader)
        assert parsed.source_format == "g16log"
    frame = parsed[-1]
    modes = frame.vibrations
    assert modes is not None and modes.source_program == "xTB"
    assert modes.source_mode_indices == [1, 2, 3]
    np.testing.assert_allclose(modes.frequencies.m_as("cm^-1"), [1538.3367, 3645.6173, 3659.4061])
    np.testing.assert_allclose(modes.reduced_masses.m_as("amu"), [2.1457, 1.6673, 2.0204])
    np.testing.assert_allclose(modes.IR_intensities.m_as("km/mol"), [78.7142, 67.0486, 126.1004])
    np.testing.assert_allclose(modes.vibration_modes[2].m[2], [-0.29, 0.0, 0.06])
    assert len(modes.force_constants) == 0
    assert len(modes.raman_activities) == len(modes.raman_depolarization_ratios) == 0


def test_mode_rows_preserve_integer_zeroes_and_fortran_exponents():
    block = (
        " Harmonic frequencies (cm**-1), IR intensities (KM/Mole), Raman scattering\n"
        "                      1\n"
        " Frequencies -- 1.25D+02\n"
        " Red. masses -- 2\n"
        " Frc consts  -- .5\n"
        " IR Inten    -- 0\n"
        " Atom  AN      X      Y      Z\n"
        "   1   1   0     .1  -1D-1\n"
        "   2   1   0    -.1   1d-1\n"
        " -------------------\n"
    )
    result = extract_vibrations_from_state(ParseState(block), atoms=[1, 1])
    assert result is not None
    assert result["frequencies"].magnitude.tolist() == [125.0]
    assert result["IR_intensities"].magnitude.tolist() == [0.0]
    np.testing.assert_allclose(
        result["vibration_modes"][0].magnitude, [[0, 0.1, -0.1], [0, -0.1, 0.1]]
    )


def test_signed_adjacent_mode_values_retain_ir_and_displacement_alignment():
    block = """ Harmonic frequencies (cm**-1), IR intensities (KM/Mole), Raman scattering
                      1       2
 Frequencies -- -1.25D+02-12.5
 Red. masses -- 2 3
 Frc consts  -- -0.12-0.03
 IR Inten    -- 0 5
 Atom  AN      X      Y      Z         X     Y     Z
   1   1   0     .1-1D-1      0.2  0.0  0.1
   2   1   0    -.1 1d-1     -0.2  0.0 -0.1
 -------------------
"""
    result = extract_vibrations_from_state(ParseState(block), atoms=[1, 1])
    assert result is not None
    np.testing.assert_allclose(result["frequencies"].magnitude, [-125, -12.5])
    assert result["source_mode_indices"] == [1, 2]
    np.testing.assert_allclose(result["force_constants"].magnitude, [-0.12, -0.03])
    np.testing.assert_allclose(result["IR_intensities"].magnitude, [0, 5])
    np.testing.assert_allclose(result["vibration_modes"][1].magnitude[1], [-0.2, 0, -0.1])


@pytest.mark.parametrize("bad", ["*****", "1D+400", "-311.45bad"])
def test_invalid_gaussian_frequency_cannot_hide_an_imaginary_mode(bad):
    block = f""" Harmonic frequencies (cm**-1), IR intensities (KM/Mole), Raman scattering
 Frequencies -- {bad}
 Frequencies -- 120.0
 -------------------
"""
    assert extract_vibrations_from_state(ParseState(block)) is None


def test_gaussian_spectral_columns_must_match_each_frequency_group():
    block = """ Harmonic frequencies (cm**-1), IR intensities (KM/Mole), Raman scattering
 1 2
 Frequencies -- -24.0 120.0
 Red. masses -- 1.0 2.0
 Frc consts  -- 1.0 1e400
 IR Inten    -- 12
 1 8 1D400 0 0 0 0 1
 3
 Frequencies -- 220.0
 Red. masses -- 3.0
 Frc consts  -- 0.5
 IR Inten    -- 14 15
 1 8 0 1 0
 -------------------
"""
    result = extract_vibrations_from_state(ParseState(block), atoms=[8])
    assert result is not None
    np.testing.assert_equal(result["frequencies"].magnitude, [-24, 120, 220])
    np.testing.assert_equal(result["reduced_masses"].magnitude, [1, 2, 3])
    assert "IR_intensities" not in result
    assert "force_constants" not in result
    assert "vibration_modes" not in result


def _force_table(row):
    return f""" Center     Atomic                   Forces (Hartrees/Bohr)
 Number     Number              X              Y              Z
 -------------------------------------------------------------------
 1 8 -0.002 -0.003  0.004
 {row}
 -------------------------------------------------------------------
"""


@pytest.mark.parametrize("row", ["2 1  0.002  0.003 -0.004", "2 1  +2D-3  3e-3-4.0D-03"])
def test_cartesian_forces_preserve_signed_components(row):
    block = _force_table(row)
    forces = extract_forces_from_state(ParseState(block))
    assert forces is not None
    np.testing.assert_allclose(forces.magnitude, [[-0.002, -0.003, 0.004], [0.002, 0.003, -0.004]])
    assert extract_forces_from_state(ParseState(block), atoms=[1, 8]) is None
    assert extract_forces_from_state(ParseState(block), atoms=[8, 1, 1]) is None


@pytest.mark.parametrize(
    "row", ["1 1  0.002 0.003 -0.004", "2 1  0.002 0.003 ****", "2 1  0.002 0.003 1D400"]
)
def test_broken_force_rows_do_not_return_a_shifted_or_partial_array(row):
    block = _force_table(row)
    assert extract_forces_from_state(ParseState(block)) is None


def test_hessian_uses_printed_block_indices_and_requires_a_complete_triangle():
    block = """ Force constants in Cartesian coordinates:
                1             2
      1  0.100000D+00
      2 -0.200000D+00  0.300000D+00
      3  0.400000D+00  0.500000D+00

                3
      3  0.600000D+00
 FormGI is forming the generalized inverse
"""
    hessian = extract_hessian_from_state(ParseState(block))
    assert hessian is not None
    assert extract_hessian_from_state(ParseState(block), num_atoms=2) is None
    np.testing.assert_allclose(
        hessian.magnitude, [[0.1, -0.2, 0.4], [-0.2, 0.3, 0.5], [0.4, 0.5, 0.6]]
    )
    for bad in (
        block.replace("                3", "                2"),
        block.replace("3  0.600000", "2  0.600000"),
        block.replace("0.500000D+00", "************"),
        block.replace("0.500000D+00", ""),
        block.replace("0.500000D+00", "1.000000D+400"),
        block.replace("      3  0.600000D+00\n", ""),
    ):
        assert extract_hessian_from_state(ParseState(bad)) is None


@pytest.mark.parametrize("with_header", [True, False])
def test_vibrational_temperatures_only_include_contiguous_labeled_rows(with_header):
    text = MERGED_FREQUENCY_FIXTURE.with_name("H2O.log").read_text(encoding="utf-8")
    end = text[text.index("Zero-point correction=") :]
    header = " Vibrational temperatures:    1.00   2.00\n" if with_header else ""
    block = (
        " 1234.56\n" + header + " (Kelvin)     3.0D+00  4.00\n"
        "              5.00  6.00\n"
        " \n"
        " 9876.54\n" + end
    )
    result = extract_thermal_infos_from_state(ParseState(block))
    assert result is not None
    if with_header:
        assert result["vibrational_temperatures"].magnitude.tolist() == [1, 2, 3, 4, 5, 6]
    else:
        assert "vibrational_temperatures" not in result


@pytest.mark.parametrize("invalid", ["****", "1D999", "1.0D", ""])
def test_incomplete_multipoles_do_not_borrow_numeric_fields_from_a_later_tensor(invalid):
    block = f""" Population analysis using the SCF Density.
 Dipole moment (field-independent basis, Debye):
   X= 1.0  Y= 2.0  Z= {invalid}
 Quadrupole moment (field-independent basis, Debye-Ang):
   XX= 1.0 YY= 2.0 ZZ= 3.0
   XY= 4.0 XZ= 5.0 YZ= {invalid}
 Traceless Quadrupole moment (field-independent basis, Debye-Ang):
   XX= 11.0 YY= 22.0 ZZ= 33.0
   XY= 44.0 XZ= 55.0 YZ= 66.0
 N-N= 0.0
"""
    values = extract_populations_from_state(ParseState(block))["polarizability"]
    assert set(values) == {"traceless_quadrupole"}
    np.testing.assert_equal(
        values["traceless_quadrupole"].m_as("debye * angstrom"), [11, 22, 33, 44, 55, 66]
    )


def test_multipoles_use_labels_and_require_one_component_per_axis():
    block = """ Population analysis using the SCF Density.
 Dipole moment (field-independent basis, Debye):
   Z=+.3d+1 Y= +2 X=1D0 Tot= 3.74166
 Traceless Quadrupole moment (field-independent basis, Debye-Ang):
   XX= 11.0 ZZ= 33.0 YY= 22.0
   XY= 44.0 XZ= 55.0 YZ= 66.0
 N-N= 0.0
"""
    for text in (block, block.replace("\n", "\r\n")):
        values = extract_populations_from_state(ParseState(text))["polarizability"]
        assert set(values) == {"dipole", "traceless_quadrupole"}
        np.testing.assert_equal(values["dipole"].m_as("debye"), [1, 2, 3])
        np.testing.assert_equal(
            values["traceless_quadrupole"].m_as("debye * angstrom"), [11, 22, 33, 44, 55, 66]
        )
    duplicate = block.replace("YZ= 66", "YY= 66")
    assert set(extract_populations_from_state(ParseState(duplicate))["polarizability"]) == {
        "dipole"
    }


@pytest.mark.parametrize("ending", ["", "   ", " \n", "\r\n"])
def test_archive_terminator_can_end_the_last_line(ending):
    text = MERGED_FREQUENCY_FIXTURE.with_name("TEST-2H2O-SCAN.log").read_text()
    body = text[: text.rindex("@") + 1]
    parsed = G16LogFileParserMemory(only_last_frame=True).parse(body + ending)
    assert parsed[-1].energies.reference_energy.m_as("hartree") == pytest.approx(-176.6835373)
    assert not extract_archive_tail_payload_from_state(ParseState(body[:-1]))


@pytest.mark.parametrize("marker", ["D", "d", "E", "e"])
def test_energy_and_spin_columns_consume_complete_fortran_numbers(marker):
    body = (
        (
            " SCF Done: E(UB3LYP) = -1.2345D+02 A.U. after 9 cycles\n"
            " <S**2>=+7.501D-01 S= .5001D0\n"
            " E2= -.3D-01 EUMP2= -1.2348D+02\n"
            " E3= -.2D-01 EUMP3= -1.2350D+02\n"
            " E4(DQ)= -.1D-01 UMP4(DQ)= -1.2351D+02\n"
            " E4(SDQ)= -.2D-01 UMP4(SDQ)= -1.2352D+02\n"
            " Wavefunction amplitudes converged. E(Corr)= -1.2354D+02\n"
            " CCSD(T)= -1.2355D+02\n"
        )
        .replace("D+", marker + "+")
        .replace("D-", marker + "-")
        .replace("D0", marker + "0")
    )
    energies, spin = extract_energies_and_total_spin_from_state(
        ParseState(body), capture_source_evidence=True
    )
    assert energies["reference_energy"].m_as("hartree") == pytest.approx(-123.45)
    for method, value in [
        ("mp2", -123.48),
        ("mp3", -123.5),
        ("mp4", -123.52),
        ("ccsd", -123.54),
        ("ccsd_t", -123.55),
    ]:
        assert energies[f"{method}_energy"].m_as("hartree") == pytest.approx(value)
    assert len(energies["observations"]) == 6
    assert spin == pytest.approx({"spin_square": 0.7501, "spin_quantum_number": 0.5001})
    archive = f"ZeroPoint=.1{marker}-01\\Thermal=+1.3{marker}-02\\ETot=-1.234{marker}+\r\n 02\\"
    thermal = parse_archive_tail_thermal_infos(archive)
    np.testing.assert_allclose(
        [thermal[k].m_as("hartree/particle") for k in ("ZPVE", "TCE", "U_T")], [0.01, 0.013, -123.4]
    )


@pytest.mark.parametrize("bad", ["-1.20d+", "1.2D309", ".21junk", "-0.2.3", "-0x45D+01", "****"])
def test_malformed_energies_are_not_truncated_to_numeric_prefixes(bad):
    text = (
        f" SCF Done: E(UHF) = {bad} A.U.\n <S**2>= {bad} S= .5\n"
        f" E2= -1.00D-01 EUMP2= {bad}\n"
        f" Wavefunction amplitudes converged. E(Corr)= {bad}\n CCSD(T)= {bad}\n"
    )
    assert extract_energies_and_total_spin_from_state(ParseState(text)) == (None, None)
    assert not parse_archive_tail_energies(f"HF={bad}\\MP2={bad}\\")
    assert not parse_archive_tail_thermal_infos(f"ETot={bad}\\ZeroPoint={bad}\\")


def test_projected_energies_do_not_overwrite_unprojected_archive_fields():
    block = MERGED_FREQUENCY_FIXTURE.with_name("CH3-ccsd-sp.log").read_text()
    archive = extract_archive_tail_payload_from_state(ParseState(block))
    assert archive["energies"]["reference_energy"].m_as("hartree") == pytest.approx(-39.5670271)
    assert parse_archive_tail_energies("PUHF=-2.3\\PMP2=-2.4\\") is None
    assert parse_archive_tail_thermal_infos("OtherETot=-2.3\\") is None


def test_displaced_mp_energies_do_not_replace_reference_values():
    block = (
        " SCF Done: E(RHF) = -2.0 A.U.\n E2= -0.1D+00 EUMP2= -2.1D+00\n"
        " Re-enter D2Numr: atom 1 IXYZ=1 step-up number 1\n"
        " SCF Done: E(RHF) = -1.1 A.U.\n E2= -0.1D+00 EUMP2= -1.2D+00\n"
    )
    payload, _ = extract_energies_and_total_spin_from_state(ParseState(block))
    assert payload["mp2_energy"].m_as("hartree") == pytest.approx(-2.1)


def test_section_headers_keep_source_order_and_leading_blank_lines():
    sections = [
        " Gaussian 16: Test\r\n SCF Done: first\r\n",
        "\r\n\tEntering Gaussian System, Link 0=g16\r\n Entering Link 1 = /g16/l1.exe\r\n"
        " Gaussian 16: Test\r\n SCF Done: second\r\n",
        "\tLink1:  Proceeding to internal job step number  2.\r\n SCF Done: third\r\n",
        " Gaussian fakeG generated by MolOP\r\n title mentioning Gaussian 16: Test\r\n",
    ]
    text = "".join(sections)
    assert [block.text(text) for block in locate_g16_sections(text)] == sections


def test_geometry_locator_scans_only_the_requested_section_without_copying_it():
    class WholeLog(str):
        def __getitem__(self, index):
            assert not isinstance(index, slice)
            return super().__getitem__(index)

    header = "   Input orientation:\r\n  -----\r\n Center Atomic\r\n"
    text = header * 4
    size = len(header)
    section = LocatedTextBlock(size, 3 * size)
    frames = locate_g16_section_frames(WholeLog(text), section)
    assert [frame.text(text) for frame in frames] == [header, header]
    # Callers can also supply a block that begins in the middle of a line.
    partial = "prefix" + header
    section = LocatedTextBlock(6, len(partial))
    assert locate_g16_section_frames(partial, section) == (section,)
    with pytest.raises(ValueError, match="exceeds"):
        locate_g16_section_frames(header, section)


def test_spin_columns_keep_line_boundaries_and_skip_unrelated_mentions():
    body = (
        "\t SCF Done: E(UHF) = -1.25 A.U.\r\n"
        " diagnostic <S**2>=0.1\r\n"
        "\t <Sx>=0 <Sy>=0 <Sz>=0.5 <S**2>=0.75 S=0.5\r\n"
        " S**2=3.0\r\n"
    )
    energy, spin = extract_energies_and_total_spin_from_state(ParseState(body))
    assert energy["reference_energy"].m_as("hartree") == pytest.approx(-1.25)
    assert spin == {"spin_square": 0.75, "spin_quantum_number": 0.5}


def test_fakeg_reparse_retains_total_spin_and_skips_initial_guess():
    parsed = G16LogFileParserMemory().parse(LINEAR_ROTATIONAL_CONSTANT_FIXTURE.read_text())
    out = parsed.format_transform("fakeg", frame=0)
    result = G16LogFileParserMemory().parse(out)[-1]
    assert result.total_spin == parsed[0].total_spin
    assert result.total_spin.spin_square == pytest.approx(0.7814)


@pytest.mark.parametrize("with_s", [False, True])
def test_fakeg_spin_does_not_depend_on_scf_energy(with_s):
    parsed = G16LogFileParserMemory().parse(LINEAR_ROTATIONAL_CONSTANT_FIXTURE.read_text())
    source = parsed[0]
    source.energies = None
    if not with_s:
        source.total_spin.spin_quantum_number = None
    text = parsed.format_transform("fakeg", frame=0)
    assert "SCF Done" not in text
    result = G16LogFileParserMemory().parse(text)[0]
    assert result.total_spin == source.total_spin
    assert result.energies is None


@pytest.mark.parametrize(
    ("eps", "expected"),
    [
        ("7.83553D+01", 78.3553),
        ("+78.3553", 78.3553),
        (".783553e2", 78.3553),
        ("80", 80.0),
        ("7.8D-", None),
        ("7x8", None),
        ("1e999", None),
        ("7.8bad", None),
        ("", None),
    ],
)
def test_gaussian_pcm_only_accepts_complete_dielectric_values(eps, expected):
    from molop.io.base_models.ParseContainers import TextParseContext
    from molop.io.logic.gaussian.log.parsers._g16_log_file_extractors import extract_g16_solvent

    block = (
        " Polarizable Continuum Model (PCM)\n"
        " Model                : PCM.\n"
        " Atomic radii         : SMD-Coulomb.\n"
        f" Solvent   : n,n-DiMethylFormamide, Eps= {eps}, Eps(inf)= 2.04633d0\n"
        " -----------------------------------------------------------\n"
    )
    solvent = extract_g16_solvent(TextParseContext(block))
    assert solvent.solvent == "n,n-DiMethylFormamide"
    assert solvent.solvent_model == "PCM"
    assert solvent.atomic_radii == "SMD-Coulomb"
    assert solvent.solvent_epsilon == expected
    assert solvent.solvent_epsilon_infinite == pytest.approx(2.04633)
