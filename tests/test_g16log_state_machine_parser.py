import json
from pathlib import Path

import numpy as np
import pytest

from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.logic.gaussian.log.frame_models.G16LogFileFrame import G16LogFileFrameMemory
from molop.io.logic.gaussian.log.frame_parsers._g16_extractors import (
    ParseState,
    extract_berny_from_state,
    extract_populations_from_state,
)
from molop.io.logic.gaussian.log.frame_parsers.G16LogFileFrameParser import (
    G16LogFileFrameParserMemory,
)
from molop.io.logic.gaussian.log.locators import (
    locate_g16_section_frames,
    locate_g16_sections,
)
from molop.io.logic.gaussian.log.models.G16LogFile import G16LogFileMemory
from molop.io.logic.gaussian.log.parsers._g16_log_file_extractors import (
    extract_g16_atomic_masses,
)
from molop.io.logic.gaussian.log.parsers._g16_log_patterns import g16_log_patterns
from molop.io.logic.gaussian.log.parsers.G16LogFileParser import G16LogFileParserMemory
from molop.unit import atom_ureg


FIXTURES = [
    Path(__file__).resolve().parent / "test_files" / "g16log" / "3-m-Py_anion_Opt.log",
    Path(__file__).resolve().parent / "test_files" / "g16log" / "1-INT1-Sp.log",
]

ARCHIVE_ONLY_FIXTURE = Path(__file__).resolve().parent / "test_files" / "g16log" / "1.log"
CCSD_FIXTURE = Path(__file__).resolve().parent / "test_files" / "g16log" / "CH3-ccsd-sp.log"
OPEN_SHELL_NPA_FIXTURE = (
    Path(__file__).resolve().parent / "test_files" / "g16log" / "dsgdb9nsd_130472-1.log"
)
ATOMIC_MASS_FIXTURE = (
    Path(__file__).resolve().parent / "test_files" / "g16log" / "dsgdb9nsd_000180-9-.log"
)


def _last_frame_block(fixture: Path) -> str:
    file_content = fixture.read_text(encoding="utf-8")
    frame_blocks = [
        frame
        for section in locate_g16_sections(file_content)
        for frame in locate_g16_section_frames(file_content, section)
    ]
    return frame_blocks[-1].text(file_content)


@pytest.mark.parametrize("last_only", [False, True])
def test_structure_only_and_full_parse_use_the_same_archive_geometry(last_only):
    text = FIXTURES[0].read_text(encoding="utf-8")
    full = G16LogFileParserMemory(only_last_frame=last_only).parse(text)
    structures = G16LogFileParserMemory(
        only_last_frame=last_only, only_extract_structure=True
    ).parse(text)
    assert not np.allclose(full[-1].coords.m, full[-1].standard_coords.m)
    for frame, ref in zip(structures.frames, full.frames, strict=True):
        assert frame.atoms == ref.atoms
        assert frame.charge == ref.charge and frame.multiplicity == ref.multiplicity
        np.testing.assert_array_equal(frame.coords.m, ref.coords.m)
        assert frame.energies is None or frame.energies.total_energy is None
        assert frame.vibrations is None


def test_g16_rejects_different_atom_order_between_orientation_tables():
    def table(title, first, second):
        return (
            f"{title} orientation:\n -----\n Center Atomic Atomic Coordinates (Angstroms)\n"
            f" Number Number Type X Y Z\n -----\n 1 {first} 0 0 0 0\n 2 {second} 0 0 0 1\n -----\n"
        )

    text = table("Input", 1, 8) + table("Standard", 8, 1)
    with pytest.raises(ValueError, match="atom sequences differ"):
        G16LogFileFrameParserMemory().parse(text)


@pytest.mark.parametrize("structure_only", [False, True])
def test_orientation_tables_take_precedence_over_symbolic_geometry(structure_only):
    text = FIXTURES[0].with_name("1-isoquin_anion_Opt.log").read_text(encoding="utf-8")
    # Exaggerate the rounding present in the lower-precision symbolic template.
    text = text.replace("-1.91412 ", "-1.91 ", 1)
    parsed = G16LogFileParserMemory(only_extract_structure=structure_only).parse(text)
    assert np.max(np.abs(parsed.standard_orientation_transformation_matrix - np.eye(4))) > 1e-5
    np.testing.assert_array_equal(parsed[0].coords.m, parsed[0].standard_coords.m)
    np.testing.assert_array_equal(parsed[0].standard_orientation_transformation_matrix, np.eye(4))

    standard_only = G16LogFileParserMemory(only_extract_structure=structure_only).parse(
        text.replace("Input orientation:", "Input geometry omitted:")
    )
    for frame in standard_only.frames[:2]:
        np.testing.assert_array_equal(
            frame.standard_orientation_transformation_matrix,
            standard_only.standard_orientation_transformation_matrix,
        )
    standard_only[0].standard_orientation_transformation_matrix[0, 3] += 1
    np.testing.assert_array_equal(
        standard_only[1].standard_orientation_transformation_matrix,
        standard_only.standard_orientation_transformation_matrix,
    )


@pytest.mark.parametrize("only_last", [False, True])
def test_gaussian_mixed_orientation_tables_follow_each_geometry(only_last):
    def table(title, x):
        return (
            f" {title} orientation:\n -----\n Center Atomic Atomic Coordinates (Angstroms)\n"
            f" Number Number Type X Y Z\n -----\n 1 2 0 {x} 0 0\n -----\n"
        )

    text = (
        " Gaussian 16:\n A title mentioning Input orientation: and Standard orientation:\n"
        + table("Standard", 1)
        + table("Input", 2)
        + table("Standard", 2)
        + table("Input", 3)
        + " SCF Done:  E(RHF) =  -2.7     A.U. after  1 cycles\n"
        + table("Standard", 4)
        + table("Input", 5)
        + table("Standard", 5)
        + table("Standard", 6)
    )
    parsed = G16LogFileParserMemory(only_last_frame=only_last, capture_source_evidence=True).parse(
        text
    )
    assert [frame.coords.m[0, 0] for frame in parsed] == ([6] if only_last else list(range(1, 7)))
    assert parsed.source_segments[0].frame_count == 6
    if not only_last:
        assert "".join(frame.frame_content for frame in parsed) == text
        assert parsed[2].energies.total_energy.m == pytest.approx(-2.7)


def test_g16log_locator_lifecycle_retains_a_zero_frame_segment() -> None:
    source = "Gaussian 16:\n Error termination via Lnk1e.\n"

    parsed = G16LogFileParserMemory(capture_source_evidence=True).parse(source)

    assert len(parsed) == 0
    assert parsed.parse_completeness == "partial"
    assert len(parsed.source_segments) == 1
    segment = parsed.source_segments[0]
    assert segment.frame_count == 0
    assert segment.captured_frame_indices == []
    assert segment.parse_presence["geometry"] == "absent_in_source"
    assert segment.parse_completeness == "partial"


def test_g16log_zero_frame_segment_retains_portable_protocol_evidence() -> None:
    source = (
        FIXTURES[0]
        .read_text(encoding="utf-8")
        .replace("Input orientation:", "Input geometry omitted:")
        .replace("Standard orientation:", "Standard geometry omitted:")
    )

    parsed = G16LogFileParserMemory(capture_source_evidence=True).parse(source)

    assert len(parsed) == 0
    assert all(segment.frame_count == 0 for segment in parsed.source_segments)
    segment = next(segment for segment in parsed.source_segments if segment.protocol is not None)
    assert segment.protocol is not None
    assert segment.protocol["method_family"]
    assert segment.task_requests
    dump = parsed.to_unitless_dump_with_unit_keys(exclude_none=True)
    dumped_segment = next(
        segment for segment in dump["source_segments"] if segment.get("protocol") is not None
    )
    assert isinstance(dumped_segment["protocol"], dict)
    assert isinstance(dumped_segment["task_requests"], list)
    json.dumps(dumped_segment)


def test_g16log_state_machine_frame_parser_matches_file_parser_frames():
    for fixture in FIXTURES:
        block = _last_frame_block(fixture)
        direct_frame = G16LogFileFrameParserMemory().parse(block)
        file_frame = G16LogFileParserMemory().parse(fixture.read_text(encoding="utf-8"))[-1]

        assert direct_frame.atoms == file_frame.atoms
        assert direct_frame.coords is not None
        assert file_frame.coords is not None
        assert direct_frame.standard_coords is not None or file_frame.standard_coords is None
        assert direct_frame.energies is not None
        assert file_frame.energies is not None
        assert direct_frame.energies.reference_energy is not None
        assert file_frame.energies.reference_energy is not None
        assert direct_frame.energies.reference_energy.to("hartree").m == pytest.approx(
            file_frame.energies.reference_energy.to("hartree").m
        )
        assert bool(direct_frame.vibrations) == bool(file_frame.vibrations)
        assert bool(direct_frame.molecular_orbitals) == bool(file_frame.molecular_orbitals)
        assert bool(direct_frame.charge_spin_populations) == bool(
            file_frame.charge_spin_populations
        )
        assert bool(direct_frame.polarizability) == bool(file_frame.polarizability)
        assert bool(direct_frame.hessian is not None) == bool(file_frame.hessian is not None)
        assert bool(direct_frame.forces is not None) == bool(file_frame.forces is not None)
        assert bool(direct_frame.geometry_optimization_status) == bool(
            file_frame.geometry_optimization_status
        )


def test_g16log_parses_atmwgt_masses_for_every_geometry_frame() -> None:
    parsed = G16LogFileParserMemory().parse(ATOMIC_MASS_FIXTURE.read_text(encoding="utf-8"))

    assert len(parsed.frames) == 18
    expected_masses = [
        12.0,
        12.0,
        12.0,
        12.0,
        14.003074,
        15.9949146,
        *([1.007825] * 8),
    ]
    for frame in parsed.frames:
        assert frame.atomic_masses_source == "gaussian_atmwgt"
        assert frame.atomic_masses is not None
        np.testing.assert_allclose(frame.atomic_masses.m_as("amu"), expected_masses)


def test_g16log_only_last_frame_keeps_masses_on_frame_only() -> None:
    parsed = G16LogFileParserMemory(only_last_frame=True).parse(
        ATOMIC_MASS_FIXTURE.read_text(encoding="utf-8")
    )

    assert len(parsed.frames) == 1
    frame = parsed.frames[0]
    assert frame.atomic_masses_source == "gaussian_atmwgt"
    assert frame.atomic_masses is not None
    assert frame.atomic_masses.shape == (14,)
    assert "atomic_masses" not in parsed.model_dump()


def test_g16log_backfills_thermochemistry_masses_to_matching_frames() -> None:
    parsed = G16LogFileParserMemory().parse(FIXTURES[0].read_text(encoding="utf-8"))

    expected_masses = [
        12.0,
        12.0,
        12.0,
        12.0,
        1.00783,
        12.0,
        1.00783,
        12.0,
        1.00783,
        1.00783,
        14.00307,
        12.0,
        1.00783,
        1.00783,
        1.00783,
        12.0,
        1.00783,
        1.00783,
        1.00783,
    ]
    assert parsed.frames
    for frame in parsed.frames:
        assert frame.atomic_masses_source == "gaussian_thermochemistry"
        assert frame.atomic_masses is not None
        np.testing.assert_allclose(frame.atomic_masses.m_as("amu"), expected_masses)
    assert "atomic_masses" not in parsed.model_dump()
    assert "atomic_masses_source" not in parsed.model_dump()


def test_extract_g16_atomic_masses_uses_latest_atmwgt_group_and_supports_d_notation() -> None:
    source = """
 Isotopes and Nuclear Properties:
 AtmWgt=  99.0000000
 Isotopes and Nuclear Properties:
 AtmWgt=  12.0000000  1.007825D+00
 - Thermochemistry -
 Atom     1 has atomic number  6 and mass  12.00000
 Atom     2 has atomic number  1 and mass   1.00783
 """

    masses, source_name = extract_g16_atomic_masses(source, expected_atom_count=2)

    assert source_name == "gaussian_atmwgt"
    assert masses is not None
    np.testing.assert_allclose(masses.m_as("amu"), [12.0, 1.007825])


def test_extract_g16_atomic_masses_skips_invalid_thermochemistry_group() -> None:
    source = """
 - Thermochemistry -
 Atom     1 has atomic number  6 and mass  12.00000
 Atom     2 has atomic number  1 and mass   1.00783
 - Thermochemistry -
 Atom     1 has atomic number  6 and mass  13.00000
 Atom     3 has atomic number  1 and mass   1.00783
 """

    masses, source_name = extract_g16_atomic_masses(source, expected_atom_count=2)

    assert source_name == "gaussian_thermochemistry"
    assert masses is not None
    np.testing.assert_allclose(masses.m_as("amu"), [12.0, 1.00783])

    assert extract_g16_atomic_masses("AtmWgt= 12.0000000", expected_atom_count=2) == (None, None)


def _g16_mass_frame(
    masses: list[float] | None,
    source: str | None,
) -> G16LogFileFrameMemory:
    return G16LogFileFrameMemory(
        atoms=[6, 1],
        coords=np.zeros((2, 3)) * atom_ureg.angstrom,
        atomic_masses=None if masses is None else np.asarray(masses) * atom_ureg.amu,
        atomic_masses_source=source,
    )


def test_g16log_mass_backfill_prefers_atmwgt_over_thermochemistry() -> None:
    chem_file = G16LogFileMemory()
    thermochemistry_frame = _g16_mass_frame([12.0, 1.00783], "gaussian_thermochemistry")
    missing_frame = _g16_mass_frame(None, None)
    atmwgt_frame = _g16_mass_frame([12.0, 1.007825], "gaussian_atmwgt")
    for frame in (thermochemistry_frame, missing_frame, atmwgt_frame):
        chem_file.append(frame)

    G16LogFileParserMemory()._update_file_metadata_from_frames(chem_file, {})

    assert thermochemistry_frame.atomic_masses_source == "gaussian_thermochemistry"
    assert missing_frame.atomic_masses_source == "gaussian_atmwgt"
    assert missing_frame.atomic_masses is not None
    np.testing.assert_allclose(missing_frame.atomic_masses.m_as("amu"), [12.0, 1.007825])


def test_g16log_mass_backfill_does_not_resolve_conflicting_equal_priority_masses() -> None:
    chem_file = G16LogFileMemory()
    first_frame = _g16_mass_frame([12.0, 1.007825], "gaussian_atmwgt")
    second_frame = _g16_mass_frame([13.0, 1.007825], "gaussian_atmwgt")
    missing_frame = _g16_mass_frame(None, None)
    for frame in (first_frame, second_frame, missing_frame):
        chem_file.append(frame)

    G16LogFileParserMemory()._update_file_metadata_from_frames(chem_file, {})

    assert missing_frame.atomic_masses is None
    assert missing_frame.atomic_masses_source is None


def test_g16log_open_shell_mulliken_and_npa_populations_are_both_retained() -> None:
    parsed = G16LogFileParserMemory().parse(OPEN_SHELL_NPA_FIXTURE.read_text(encoding="utf-8"))
    populations = parsed[-1].charge_spin_populations

    assert populations is not None
    assert len(populations["mulliken_charges"].values) == 11
    assert len(populations["mulliken_spins"].values) == 11
    assert len(populations["npa_charges"].values) == 11
    assert sum(populations["mulliken_charges"].values) == pytest.approx(0.0, abs=1.0e-5)
    assert sum(populations["mulliken_spins"].values) == pytest.approx(1.0, abs=1.0e-5)
    total = populations["npa_charges"]
    alpha = populations["npa_charges_for_alpha_spin"]
    beta = populations["npa_charges_for_beta_spin"]
    assert (total.spin_channel, alpha.spin_channel, beta.spin_channel) == ("total", "alpha", "beta")
    assert [series.values[0] for series in (total, alpha, beta)] == pytest.approx(
        [-0.33046, -0.15374, -0.17671]
    )
    assert sum(total.values) == pytest.approx(parsed[-1].charge, abs=6.0e-5)
    np.testing.assert_allclose(total.values, np.add(alpha.values, beta.values), atol=1.1e-5)


@pytest.mark.parametrize("replacement", ["O    2", "C    1", "X    1", "O   -1"])
def test_invalid_npa_atom_does_not_promote_a_spin_channel_to_total(replacement):
    block = _last_frame_block(OPEN_SHELL_NPA_FIXTURE)
    marker = "O    1   -0.33046"
    assert block.count(marker) == 1
    frame = (
        G16LogFileFrameParserMemory()
        ._parse_block_to_result(block.replace(marker, f"{replacement}   -0.33046"))
        .model_data()
    )
    populations = frame["charge_spin_populations"]["populations"]
    assert "npa_charges" not in populations
    assert "npa_charges_for_beta_spin" in populations
    assert "mulliken_charges" in populations


def test_gaussian_population_rows_cannot_shift_or_cross_atom_boundaries():
    source = """
 Population analysis using the SCF Density.
 Mulliken charges and spin densities:
     1  C   -0.100000  +0.800000
     2  H   +0.100000  +0.200000
 Sum of Mulliken charges = 0.00000 1.00000
 N-N= 1.0 E-N=-2.0 KE= 1.0
 ESP charges:
     1  C  -0.250000
     1  H   0.250000
 Sum of ESP charges = 0.00000
"""
    populations = extract_populations_from_state(ParseState(source), [6, 1])[
        "charge_spin_populations"
    ]["populations"]
    assert populations["mulliken_charges"]["values"] == [-0.1, 0.1]
    assert populations["mulliken_spins"]["values"] == [0.8, 0.2]
    assert "esp_charges" not in populations


def test_g16log_esp_population_uses_extensible_series() -> None:
    source = """
 Population analysis using the SCF Density.
 Mulliken charges:
     1  C   -0.100000
     2  H    0.100000
 Sum of Mulliken charges =   0.00000
 N-N= 1.0 E-N=-2.0 KE= 1.0
 ESP charges:
     1  C   -0.250000
     2  H    0.250000
 Sum of ESP charges =   0.00000
"""

    payload = extract_populations_from_state(ParseState(source))
    populations = payload["charge_spin_populations"]

    assert populations["populations"]["mulliken_charges"]["values"] == [-0.1, 0.1]
    assert populations["populations"]["esp_charges"]["values"] == [-0.25, 0.25]


def test_g16log_state_machine_result_is_canonical_model_data():
    block = _last_frame_block(FIXTURES[0])
    result = G16LogFileFrameParserMemory()._parse_block_to_result(block)
    model_data = result.model_data()

    assert isinstance(result, ModelParseResult)
    assert model_data["qm_software"] == "Gaussian"
    assert "component_tree" not in model_data
    assert "_component_tree" not in model_data
    assert "component_tree_input" not in model_data
    assert model_data["energies"]["reference_energy"] is not None
    assert model_data["vibrations"]["frequencies"] is not None
    assert model_data["thermal_informations"]["ZPVE"] is not None

    mutated = result.model_data()
    mutated["qm_software"] = "Mutated"
    assert result.model_data()["qm_software"] == "Gaussian"

    frame = G16LogFileFrameMemory.model_validate({"frame_content": block, **model_data})
    assert frame.energies is not None
    assert frame.vibrations is not None
    assert frame.component_tree is not None


def test_g16log_state_machine_uses_archive_energies_without_inventing_live_status():
    frame = G16LogFileFrameParserMemory().parse(_last_frame_block(ARCHIVE_ONLY_FIXTURE))

    assert frame.energies is not None
    assert frame.energies.reference_energy is not None
    assert frame.energies.reference_energy.to("hartree").m == pytest.approx(-1.1330046)
    assert frame.energies.ccsd_energy is not None
    assert frame.energies.ccsd_energy.to("hartree").m == pytest.approx(-1.1726356)
    assert frame.status is None
    assert frame.temperature is None
    assert frame.pressure is None


def test_g16log_state_machine_preserves_live_reference_energy_over_archive_value():
    frame = G16LogFileFrameParserMemory().parse(_last_frame_block(CCSD_FIXTURE))
    parsed_frame = G16LogFileParserMemory().parse(CCSD_FIXTURE.read_text(encoding="utf-8"))[-1]

    assert frame.energies is not None
    assert parsed_frame.energies is not None
    assert frame.energies.reference_energy is not None
    assert parsed_frame.energies.reference_energy is not None
    assert frame.energies.reference_energy.to("hartree").m == pytest.approx(
        parsed_frame.energies.reference_energy.to("hartree").m
    )


def test_g16log_state_machine_parses_external_energy_and_status() -> None:
    block = _last_frame_block(FIXTURES[0])
    matched = g16_log_patterns.SCF_ENERGY_AND_FUNCTIONAL.search(block)
    assert matched is not None
    block = (
        block[: matched.start()]
        + " External calculation of energy and first derivatives.\n"
        + ' Running external command "calculator input.json R"\n'
        + " Energy=    -123.456789     NIter=   0.\n"
        + block[matched.end() :]
    )

    frame = G16LogFileFrameParserMemory(capture_source_evidence=True).parse(block)

    assert frame.energies is not None
    assert frame.energies.reference_energy is not None
    assert frame.energies.reference_energy.to("hartree").m == pytest.approx(-123.456789)
    assert frame.status is not None
    assert frame.status.scf_converged is True
    assert frame.is_error is False
    assert any(
        observation.source_label == "Gaussian External Energy"
        for observation in frame.energies.observations
    )


def test_g16log_external_archive_frame_uses_archive_energy_as_success_evidence() -> None:
    block = _last_frame_block(ARCHIVE_ONLY_FIXTURE)
    archive_start = block.find("1\\1\\GINC")
    assert archive_start >= 0
    functional_start = block.find("\\RCCSD-FC\\", archive_start)
    assert functional_start >= 0
    block = (
        block[:functional_start]
        + "\\RExternal='calculator input.json'\\"
        + block[functional_start + len("\\RCCSD-FC\\") :]
    )

    frame = G16LogFileFrameParserMemory().parse(block)

    assert frame.energies is not None
    assert frame.energies.reference_energy is not None
    assert frame.status is not None
    assert frame.status.scf_converged is True
    assert frame.is_error is False


def test_g16log_component_tree_is_model_derived_view():
    frame = G16LogFileFrameParserMemory().parse(_last_frame_block(FIXTURES[0]))
    tree = frame.component_tree

    assert tree is not None
    assert tree.source_text == ""
    assert tree.validate_contracts() == []

    component_names = set(tree.component_names(include_synthetic=True))
    assert "l502.cycle" in component_names
    assert "l601.popanal" in component_names
    assert "l716.freq" in component_names
    assert "l716.thermochemistry" in component_names
    assert "l716.thermochemistry.mass" in component_names
    assert "l9999.archive" in component_names
    assert all(
        component.raw_text == "" for component in tree.iter_components(include_synthetic=True)
    )


def test_g16log_file_parser_frames_expose_model_derived_component_tree():
    parsed = G16LogFileParserMemory().parse(FIXTURES[0].read_text(encoding="utf-8"))

    assert parsed[0].component_tree is not None
    assert "l1.header" in parsed[0].component_tree.component_names()
    assert parsed[0].component_tree.source_text == ""


def test_g16log_frame_model_no_longer_accepts_component_tree_input_field():
    assert "component_tree_input" not in G16LogFileFrameMemory.model_fields


def test_g16log_state_machine_rejects_unexpected_phase(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    parser = G16LogFileFrameParserMemory()

    monkeypatch.setattr(parser, "_run_header_phase", lambda _block, _result: object())

    with pytest.raises(AssertionError, match="Unexpected G16 frame parse phase"):
        parser._parse_block_to_result("")


def test_g16log_segment_metadata_state_machine_rejects_unexpected_phase(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    parser = G16LogFileParserMemory()

    monkeypatch.setattr(parser, "_run_route_metadata_phase", lambda _context, _result: object())

    with pytest.raises(AssertionError, match="Unexpected G16 metadata parse phase"):
        parser._parse_segment_metadata_result("")


def test_berny_does_not_infer_success_from_small_force_after_stop():
    source = (
        "         Item               Value     Threshold  Converged?\n"
        " Maximum Force            0.000001     0.000450     YES\n"
        " Optimization stopped.\n" + "Grad" * 18 + "\n"
    )
    result = extract_berny_from_state(ParseState(source))
    assert result is not None and result["geometry_optimized"] is False
    assert "max_force" in result


def _helium_orientation(kind="Input", xyz="1 0 0", unit="Angstroms"):
    return (
        f" {kind} orientation:\n -----\n Center Atomic Atomic Coordinates ({unit})\n"
        f" Number Number Type X Y Z\n -----\n 1 2 0 {xyz}\n -----\n"
    )


@pytest.mark.parametrize("structure_only", [True, False])
@pytest.mark.parametrize(
    "row, expected",
    [
        ("He +1.0D+01 -2.0d-01 +.03", [10, -0.2, 0.03]),
        ("He 3.0 4.0 5.0D+01", [3, 4, 50]),
        ("He 3.0 4.0 5.0D+", [1, 0, 0]),
        ("He 3.0 4.0 5.0D999", [1, 0, 0]),
        ("O 3.0 4.0 5.0", [1, 0, 0]),
        ("H 2 1\nHe 3.0 4.0 5.0", [1, 0, 0]),
    ],
)
def test_g16_standard_only_transform_requires_complete_matching_symbolic_atoms(
    row, expected, structure_only
):
    text = (
        " Gaussian 16: Test\n Symbolic Z-matrix:\n Charge = 0 Multiplicity = 1\n"
        f" {row}\n\n" + _helium_orientation("Standard")
    )
    frame = G16LogFileParserMemory(only_extract_structure=structure_only).parse(
        text.replace("\n", "\r\n")
    )[0]
    np.testing.assert_allclose(frame.standard_coords.m, [[1, 0, 0]])
    np.testing.assert_allclose(frame.coords.m, [expected])
    assert frame.atoms == [2]


@pytest.mark.parametrize("last", [True, False])
@pytest.mark.parametrize("has_frame", [True, False])
@pytest.mark.parametrize(
    "header",
    [
        " Gaussian 16: Test\n",
        " Entering Gaussian System, Link 0=g16\n Entering Link 1 = /g16/l1.exe PID= 3.\n"
        " Gaussian 16: Test\n",
    ],
)
def test_g16_concatenated_runs_after_missing_initial_link_have_separate_status(
    header, last, has_frame
):
    first = " Gaussian 16: Test\n" + _helium_orientation()
    first += " Normal termination of Gaussian 16 at Mon Jan  1 00:00:00 2024.\n"
    second = header + (
        " Charge = -1 Multiplicity = 2\n" + _helium_orientation() if has_frame else ""
    )
    text = first + second
    assert [segment.text(text) for segment in locate_g16_sections(text)] == [first, second]
    parsed = G16LogFileParserMemory(only_last_frame=last, capture_source_evidence=True).parse(text)
    assert parsed.status.normal_terminated is None
    assert parsed[-1].segment_index == int(has_frame)
    assert parsed[-1].charge == (-1 if has_frame else 0)


def test_g16_quoted_termination_before_geometry_is_not_a_result():
    text = (
        " Gaussian 16: Test\n -----\n #p HF\n -----\n -----\n"
        " Normal termination of Gaussian 16 at Mon Jan  1 00:00:00 2024.\n -----\n"
    ) + _helium_orientation()
    parsed = G16LogFileParserMemory().parse(text)
    assert parsed.status.normal_terminated is None


@pytest.mark.parametrize("structure_only", [True, False])
def test_gaussian_orientation_never_returns_a_partial_molecule(structure_only):
    parser = G16LogFileParserMemory(only_last_frame=True, only_extract_structure=structure_only)
    header = " Gaussian 16: Test\n"
    geometry = _helium_orientation()
    for invalid in (
        geometry.removesuffix(" -----\n"),
        geometry.replace(" 1 2 0 1 0 0\n", ""),
        geometry + _helium_orientation("Standard").removesuffix(" -----\n"),
        " NAtoms= 2 NActive= 2\n" + geometry + geometry,
        _helium_orientation(unit="pm"),
    ):
        with pytest.raises(ValueError, match="orientation"):
            parser.parse(header + invalid)
    parsed = parser.parse(header + _helium_orientation(xyz="1.0D-2-2.0+0.1", unit="Bohr"))
    np.testing.assert_allclose(parsed[0].coords.m_as("bohr"), [[0.01, -2, 0.1]])


@pytest.mark.parametrize(
    ("original", "replacement"),
    [
        ("(Hartrees/Bohr)", "(Hartrees/Bohr)garbage"),
        ("X Y Z", "X Z Y"),
        ("-----\n 1", "-----garbage\n 1"),
        ("-.3\n -----", "-.3\n -----garbage"),
        ("-.3\n -----", "-.3"),
    ],
)
def test_gaussian_damaged_force_table_does_not_attach_to_complete_step(original, replacement):
    block = (
        " Center Atomic Forces (Hartrees/Bohr)\n Number Number X Y Z\n"
        " -----\n 1 2 .1 .2 -.3\n -----\n"
    )
    header = " Gaussian 16: Test\n" + _helium_orientation()
    parsed = G16LogFileParserMemory().parse(header + block.replace(original, replacement))
    assert parsed[0].atoms == [2]
    assert parsed[0].forces is None


@pytest.mark.parametrize("newline", ["\n", "\r\n"])
@pytest.mark.parametrize("external", [True, False])
def test_gaussian_force_only_and_external_steps_stay_with_their_own_geometry(external, newline):
    text = " Gaussian 16: Test\n" + _helium_orientation()
    if external:
        text += (
            " External calculation of energy and first derivatives.\n Energy= -1.982 NIter= 1.\n"
        )
    text += """ Center   Atomic     Forces (Hartrees/Bohr)
 Number   Number        X     Y      Z
 ---------------------------------------
 1 2 0.1 0.2 -0.3
 ---------------------------------------
"""
    text += _helium_orientation("Standard", "2 0 0")
    text += " SCF Done:  E(RHF) = -2.7 A.U. after 1 cycles\n"
    text = text.replace("\n", newline)
    parsed = G16LogFileParserMemory(capture_source_evidence=True).parse(text)
    assert len(parsed) == 2
    first, second = parsed
    assert first.frame_content + second.frame_content == text
    np.testing.assert_allclose(first.forces.m_as("hartree/bohr"), [[0.1, 0.2, -0.3]])
    if external:
        assert first.energies.reference_energy.m_as("hartree") == pytest.approx(-1.982)
    else:
        assert first.energies is None
    assert second.forces is second.hessian is None
    assert second.energies.reference_energy.m_as("hartree") == pytest.approx(-2.7)
    last = G16LogFileParserMemory(only_last_frame=True, capture_source_evidence=True).parse(text)
    assert last[0].source_span == second.source_span
    assert last[0].forces is None and last[0].coords.m[0, 0] == 2


@pytest.mark.parametrize("energy", ["-1.0D+999", "-1.0D-3junk", "-1x0D-1", "*****"])
def test_berny_whitespace_and_malformed_values_do_not_affect_neighboring_rows(energy):
    block = (
        " Item   Value   Threshold   Converged?\n"
        " Maximum Force   1.0D999    0.1     NO\n"
        " RMS Force       1.23D-04   2.e-04  YES\n"
        " RMS Displacement 0.04      ******** NO\n"
        f" Predicted change in Energy={energy}"
    )
    metrics = extract_berny_from_state(ParseState(block), capture_source_evidence=True)
    assert metrics is not None
    assert "energy_change" not in metrics and "max_force" not in metrics
    assert "rms_displacement_threshold" not in metrics
    assert metrics["rms_force"].m_as("hartree/bohr") == pytest.approx(0.000123)
    assert metrics["rms_force_threshold"].m_as("hartree/bohr") == pytest.approx(0.0002)
    assert metrics["rms_displacement"].m_as("bohr") == 0.04
    assert metrics["source_converged"] == {"rms_force": True, "rms_displacement": False}
