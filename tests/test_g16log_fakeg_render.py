from pathlib import Path
from types import SimpleNamespace
from typing import cast

import numpy as np
import pytest
from _helpers_export import Frame as _Frame

from molop import AutoFileParser, AutoTextParser
from molop.io.base_models.DataClasses import Energies, ThermalInformations
from molop.io.codec_registry import write_frame
from molop.io.logic.gaussian.log.frame_models.G16Components import G16L716ThermochemistryComponent
from molop.io.logic.gaussian.log.frame_models.G16LogFileFrame import G16LogFileFrameMemory
from molop.io.logic.gaussian.log.frame_parsers._g16_extractors import (
    ParseState,
    extract_thermal_infos_from_state,
)
from molop.io.logic.gaussian.log.models.G16LogFile import G16LogFileMemory
from molop.io.logic.gaussian.log.parsers.G16LogFileParser import G16LogFileParserMemory
from molop.unit import atom_ureg


FIXTURE = Path(__file__).resolve().parent / "test_files" / "g16log" / "3-m-Py_anion_Opt.log"


@pytest.fixture(scope="module")
def parsed_file():
    return G16LogFileParserMemory().parse(FIXTURE.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def rendered_file(parsed_file):
    return cast(str, parsed_file.render_fakeg())


@pytest.mark.parametrize("path", ["xtbaux/standalone/stdout.out", "xtbout/6-6-1-hess.out"])
def test_fakeg_geometry_free_vibrations_report_missing_centers(path, tmp_path):
    source = AutoFileParser(FIXTURE.parents[1] / path)
    assert source[-1].vibrations is not None and not source[-1].atoms
    assert source[-1].check_export("fakeg").missing == ("atoms", "coords")
    for embed in (True, False):
        options = {"file_path": tmp_path / "job", "embed_in_one_file": embed, "write_to_disk": True}
        check = source.check_export("fakeg", **options)
        assert check.missing == ("atoms", "coords")
        assert check == source.format_transform("fakeg", return_report=True, **options)
    assert not list(tmp_path.iterdir())


def test_fakeg_with_companion_coordinates_and_source_labeled_energies(tmp_path):
    path = FIXTURE.parents[1] / "xtbaux/standalone/stdout.out"
    source = AutoFileParser(path, sidecars=True, capture_source_evidence=True)
    frame = source[-1]
    assert frame.energies.observations and frame.energies.reference_energy is None
    original = frame.energies.observations[0].model_copy(deep=True)
    dest = tmp_path / "modes.fakeg"
    kwargs = {"file_path": dest, "write_to_disk": True}
    check = source.check_export("fakeg", **kwargs)
    assert check.ok and not dest.exists()
    actual = source.format_transform("fakeg", return_report=True, **kwargs)
    assert actual.ok and actual.warnings == check.warnings
    standalone = frame.format_transform("fakeg", return_report=True)
    assert standalone.ok and standalone.value == actual.value
    assert standalone.warnings == actual.warnings
    assert "SCF Done" not in actual.value
    assert any("energies.observations" in warning.fields for warning in actual.warnings)
    assert frame.energies.observations[0] == original
    restored = AutoFileParser(dest)[0]
    assert restored.atoms == frame.atoms
    np.testing.assert_allclose(restored.coords.m, frame.coords.m, atol=5.1e-7)
    np.testing.assert_allclose(
        restored.vibrations.frequencies.m, frame.vibrations.frequencies.m, atol=5.1e-5
    )
    assert len(restored.vibrations.vibration_modes) == len(frame.vibrations.vibration_modes)


def test_fakeg_keeps_scf_reference_when_energy_observations_are_present():
    source = AutoFileParser(
        FIXTURE.parents[1] / "wavefunction/ion.fchk", capture_source_evidence=True
    )
    energies = source[0].energies
    assert energies.observations and energies.reference_energy is not None
    result = source.format_transform("fakeg", return_report=True)
    assert result.ok and "SCF Done" in result.value
    assert source[0].format_transform("fakeg") == result.value
    restored = AutoTextParser(result.value)[0]
    assert restored.energies.reference_energy.m_as("hartree") == pytest.approx(
        energies.reference_energy.m_as("hartree"), rel=0, abs=5.1e-10
    )


def test_g16log_fakeg_render_contains_expected_gaussian_sections(parsed_file):
    frame = parsed_file[-1]
    rendered = frame.render_fakeg()

    assert "orientation" in rendered.lower()
    assert "scf done" in rendered.lower()
    assert "frequencies --" in rendered.lower()
    assert "zero-point correction" in rendered.lower()
    assert "- thermochemistry -" in rendered.lower()
    assert "e (thermal)             cv                s" in rendered.lower()
    assert "                      1                      2                      3" in rendered
    assert "                      A                      A                      A" in rendered


def test_g16log_fakeg_can_render_specific_l716_child_nodes(parsed_file):
    frame = parsed_file[-1]
    tree = frame.component_tree

    assert tree is not None

    force_render = tree.render_node("l716.forceconstants")
    mode_render = tree.render_node("l716.vibration.mode[0]")
    temp_render = tree.render_node("l716.thermochemistry.temperature")

    assert "frc consts" in force_render.lower()
    assert "frequencies --" in mode_render.lower()
    assert "red. masses --" in mode_render.lower()
    assert "temperature" in temp_render.lower()


@pytest.mark.parametrize(
    "file",
    [
        "g16log/hydrogen_raman_hf_sto3g.log",
        "g16log/water_raman_hf_sto3g.log",
        "g16fchk/water_raman_hf_sto3g.fchk",
        "orca/output_files/cclib/basicORCA6.0/dvb_raman.out",
        "xtbout/water_raman_ptb_6_7_1.out",
    ],
)
def test_fakeg_raman_values_keep_the_printed_polarization(file):
    model = AutoFileParser(FIXTURE.parents[1] / file)
    original = model[-1].vibrations
    assert len(original.raman_activities)
    text = model.format_transform("fakeg")
    parsed = G16LogFileParserMemory().parse(text)[-1].vibrations
    for field in (
        "raman_activities",
        "raman_depolarization_ratios",
        "raman_depolarization_ratios_polarized",
        "raman_depolarization_ratios_unpolarized",
    ):
        expected = getattr(original, field)
        np.testing.assert_allclose(
            getattr(parsed, field).m_as(expected.units), expected.m, rtol=0, atol=5.1e-9
        )


def test_fakeg_child_modes_use_every_atom_and_the_same_axes_as_the_full_block():
    model = AutoFileParser(FIXTURE.parent / "water_raman_hf_sto3g.log")
    tree = model[-1].component_tree
    complete = tree.render_node("l716.freq")
    displacements = tree.render_node("l716.diagvib")
    assert displacements.strip() in complete
    for mode in range(3):
        text = tree.render_node(f"l716.vibration.mode[{mode}]")
        assert "Raman Activ" in text and "Depolar (P)" in text and "Depolar (U)" in text
        lines = text.split("Atom  AN")[-1].splitlines()[1:]
        assert [int(row.split()[1]) for row in lines] == model[-1].atoms
        for line, row in zip(lines, displacements.splitlines()[1:], strict=True):
            assert line.split()[2:] == row.split()[2 + mode * 3 : 5 + mode * 3]


def test_fakeg_tiny_negative_frequency_does_not_round_to_negative_zero():
    model = AutoFileParser(FIXTURE.parent / "water_raman_hf_sto3g.log")
    model[-1].vibrations.frequencies.m[0] = -0.0000123
    parsed = G16LogFileParserMemory().parse(model.format_transform("fakeg"))[-1]
    assert parsed.vibrations.num_imaginary == 1
    assert parsed.vibrations[0].frequency.m_as("cm^-1") == pytest.approx(-0.0000123)


def test_g16log_file_model_can_render_fakeg_for_all_frames(rendered_file):
    rendered = rendered_file

    assert "gaussian 16:" in rendered.lower()
    assert "symbolic z-matrix:" in rendered.lower()
    assert "charge =" in rendered.lower()
    assert "alpha electrons" not in rendered
    assert "beta electrons" not in rendered
    assert "orientation" in rendered.lower()
    assert "scf done" in rendered.lower()
    assert "- thermochemistry -" in rendered.lower()
    assert "e (thermal)             cv                s" in rendered.lower()
    assert "normal termination of gaussian" in rendered.lower()
    assert rendered.count("Standard orientation:") == 5
    assert rendered.count("Step number") == 5
    assert rendered.count("Item               Value     Threshold  Converged?") == 5
    assert rendered.count("Frequencies --") >= 1
    assert rendered.count("Normal termination of Gaussian") == 2
    assert "Job cpu time:" not in rendered


def test_g16log_fakeg_header_uses_shared_link0_cpu_projection() -> None:
    rendered = G16LogFileMemory.model_validate(
        {
            "qm_software_version": "Gaussian 16",
            "options": "%nprocshared=4\n%mem=1GB",
            "keywords": "#p hf/sto-3g sp",
            "title_card": "water",
        }
    )._render_fakeg_header()

    assert "%nprocshared=4" in rendered
    assert "Will use up to    4 processors via shared memory." in rendered


@pytest.mark.parametrize("index", [0, -1])
def test_g16log_frame_and_file_writers_render_the_same_standalone_fakeg(
    parsed_file, index, tmp_path
):
    source = parsed_file[index]
    path = tmp_path / "step.fakeg"
    expected = parsed_file.format_transform("fakeg", frame=index)
    check = source.check_export("fakeg", file_path=path)
    assert check.ok and not path.exists()
    actual = source.format_transform(
        "fakeg", file_path=path, write_to_disk=True, return_report=True
    )
    assert actual.ok and actual.warnings == check.warnings
    assert actual.value == expected == path.read_text(encoding="utf-8")
    assert "Symbolic Z-matrix:" in expected and "Symbolic Z-matrix:" not in source.render_fakeg()
    assert ("Frequencies --" in expected) == (source.vibrations is not None)
    restored = AutoFileParser(path)
    assert restored.source_format == "g16log" and len(restored) == 1
    frame = restored[0]
    assert frame.atoms == source.atoms
    assert (frame.charge, frame.multiplicity) == (source.charge, source.multiplicity)
    np.testing.assert_allclose(frame.coords.m, source.coords.m, atol=5.1e-7, rtol=0)
    assert frame.energies.reference_energy.m_as("hartree") == pytest.approx(
        source.energies.reference_energy.m_as("hartree"), abs=5.01e-10
    )


def test_fakeg_standalone_accepts_geometry_and_state_without_a_source_model():
    class NoOrbitalAccess(_Frame):
        @property
        def wavefunction(self):
            raise AssertionError("fakeG should never load the orbital table")

    source = NoOrbitalAccess(atoms=["O"], coords=[[0.5, 1, 1.5]], charge=-1, multiplicity=2)
    text = write_frame("fakeg", source)
    assert source.format_transform("fakeg") == text
    assert "Symbolic Z-matrix:" in text and "SCF Done:" not in text
    restored = AutoTextParser(text)[0]
    assert restored.atoms == [8] and (restored.charge, restored.multiplicity) == (-1, 2)
    np.testing.assert_array_equal(restored.coords.m, source.coords)
    standard = _Frame(atoms=[8], standard_coords=source.coords, charge=-1, multiplicity=2)
    assert standard.check_export("fakeg").ok
    copy = AutoTextParser(standard.format_transform("fakeg"))[0]
    np.testing.assert_array_equal(copy.standard_coords.m, source.coords)


@pytest.mark.parametrize("energy_type", [Energies, SimpleNamespace])
def test_fakeg_accepts_reference_energy_from_native_or_minimal_attributes(energy_type):
    energy = -2.861 * atom_ureg.hartree
    frame = _Frame(
        atoms=["He"],
        coords=[[0.0, 0.0, 0.0]],
        charge=0,
        multiplicity=1,
        energies=energy_type(reference_energy=energy.to("eV")),
    )
    assert frame.check_export("fakeg").ok
    text = write_frame("fakeg", frame)
    assert text == frame.format_transform("fakeg")
    restored = AutoTextParser(text)[0]
    assert restored.energies.reference_energy.m_as("hartree") == pytest.approx(
        energy.m, rel=0, abs=5.1e-10
    )
    frame.energies = SimpleNamespace(reference_energy=1 * atom_ureg.angstrom)
    assert not frame.check_export("fakeg").ok


def test_fakeg_standalone_reports_missing_geometry_before_missing_state():
    frame = _Frame(atoms=[8])
    assert frame.check_export("fakeg").missing == ("coords",)
    frame.coords = np.empty((0, 3)) * atom_ureg.angstrom
    assert frame.check_export("fakeg").missing == ("coords",)
    frame.coords = np.zeros((1, 3))
    assert frame.check_export("fakeg").missing == ("charge", "multiplicity")
    frame.charge = -1
    assert frame.check_export("fakeg").missing == ("multiplicity",)
    frame.multiplicity = 0
    assert not frame.check_export("fakeg").ok
    frame.multiplicity = 2
    assert frame.check_export("fakeg").ok


def test_g16log_rendered_fakeg_can_be_reparsed_with_frequency_and_thermochemistry(rendered_file):
    reparsed = G16LogFileParserMemory().parse(rendered_file)

    assert len(reparsed.frames) == 5
    assert reparsed.charge == -1
    assert reparsed.multiplicity == 1
    assert reparsed.frames[0].geometry_optimization_status is not None
    assert reparsed.frames[-1].vibrations is not None
    assert reparsed.frames[-1].thermal_informations is not None


def test_fakeg_thermal_energies_roundtrip_in_gaussian_units_including_child_components():
    model = G16LogFileParserMemory().parse(
        (FIXTURE.parent / "water_raman_hf_sto3g.log").read_text()
    )
    frame = model[-1]
    thermal = frame.thermal_informations
    text = model.format_transform("fakeg")
    assert "Zero-point correction= 0.024385" in text
    assert "Thermal correction to Energy= 0.027217" in text
    assert "Total       17.079" in text
    reread = G16LogFileParserMemory().parse(text)[-1].thermal_informations
    for node, fields in {
        "zpe": ["ZPVE"],
        "energy": ["TCE", "U_0", "U_T"],
        "enthalpy": ["TCH", "H_T"],
        "gibbs": ["TCG", "G_T"],
    }.items():
        fragment = frame.component_tree.render_node(f"l716.thermochemistry.{node}")
        for field in fields:
            expected = getattr(thermal, field).m_as("hartree/particle")
            assert f"{expected:.6f}" in fragment
            assert getattr(reread, field).m_as("hartree/particle") == pytest.approx(
                expected, rel=0, abs=5.1e-7
            )
    for field in (
        "S",
        "C_V",
        "temperature",
        "pressure",
        "molecular_mass",
        "moments_of_inertia",
        "rotational_temperatures",
        "rotational_constants",
        "vibrational_temperatures",
    ):
        expected = getattr(thermal, field)
        assert expected is not None, field
        np.testing.assert_allclose(
            getattr(reread, field).m_as(expected.units), expected.m, rtol=0, atol=0.00051
        )
    assert reread.rotational_symmetry_number == thermal.rotational_symmetry_number
    assert (
        reread.vibrational_temperature_mode_indices == thermal.vibrational_temperature_mode_indices
    )


@pytest.mark.parametrize("present,absent", [("C_V", "S"), ("S", "C_V")])
def test_missing_thermal_values_are_not_synthetic_zeroes(present, absent):
    thermal = ThermalInformations.model_validate(
        {present: 0 * atom_ureg.Unit("cal/mol/K"), "TCH": 0.25 * atom_ureg.Unit("hartree/particle")}
    )
    component = G16L716ThermochemistryComponent(payload={"thermal_informations": thermal})
    block = component.render_fakeg()
    parsed = extract_thermal_infos_from_state(ParseState(block))
    assert parsed["TCH"].m_as("hartree/particle") == pytest.approx(0.25)
    assert parsed[present].m_as("cal/mol/K") == 0
    assert absent not in parsed and "TCE" not in parsed


@pytest.mark.parametrize(
    "file",
    [
        "g16fchk/water_raman_hf_sto3g.fchk",
        "orca/H2O_hess_orca.out",
        "xtbout/water_raman_ptb_6_7_1.out",
    ],
)
def test_fakeg_thermal_output_preserves_partial_tables_from_other_formats(file):
    model = AutoFileParser(FIXTURE.parents[1] / file)
    original = model[-1].thermal_informations
    parsed = G16LogFileParserMemory().parse(model.format_transform("fakeg"))[-1]
    after = parsed.thermal_informations
    assert after is not None
    for name in (
        "ZPVE",
        "U_0",
        "TCE",
        "TCH",
        "TCG",
        "U_T",
        "H_T",
        "G_T",
        "S",
        "C_V",
        "temperature",
        "pressure",
    ):
        expected = getattr(original, name)
        value = getattr(after, name)
        if expected is None:
            assert value is None, name
        else:
            assert value.m_as(expected.units) == pytest.approx(expected.m, rel=0, abs=0.00051), name


def test_linear_molecule_overflow_marker_survives_fakeg_export():
    model = AutoFileParser(FIXTURE.parent / "dsgdb9nsd_000484-1+.log")
    index = next(
        i
        for i, frame in enumerate(model)
        if frame.thermal_informations
        and frame.thermal_informations.rotational_constants is not None
    )
    text = model.format_transform("fakeg", frame=index)
    assert "Rotational constants (GHZ):" in text
    parsed = G16LogFileParserMemory().parse(text)[-1]
    np.testing.assert_allclose(
        parsed.thermal_informations.rotational_constants.m_as("GHz"), [np.inf, 1.38922, 1.38922]
    )
    np.testing.assert_allclose(
        parsed.thermal_informations.rotational_temperatures.m_as("K"), [np.inf, 0.06667, 0.06667]
    )


def test_thermal_energies_use_whole_numeric_fields_and_recognized_labels_only():
    block = """
 Zero-point correction= 1.0D-02 (Hartree/Particle)
 Thermal correction to Energy= 2.0D-02
 Thermal correction to Unknown= 1
 Thermal correction to Enthalpy= 2.0error
 Thermal correction to Gibbs Free Energy= 1.0D999
 Sum of electronic and thermal Energies= -7.49D+01
 Sum of electronic and thermal Enthalpies= -7.49xxx
 Rotational           0.000000D+00    0.0000    0.0000
"""
    parsed = extract_thermal_infos_from_state(ParseState(block))
    assert parsed["ZPVE"].m_as("hartree/particle") == pytest.approx(0.01)
    assert parsed["TCE"].m_as("hartree/particle") == pytest.approx(0.02)
    assert parsed["U_T"].m_as("hartree/particle") == pytest.approx(-74.9)
    assert {"TCH", "TCG", "H_T"}.isdisjoint(parsed)


def test_separate_fakeg_frames_follow_selection_order_and_repetitions(parsed_file):
    blocks = parsed_file.render_fakeg(frame=[1, 0, 1], embed_in_one_file=False)
    assert blocks == [parsed_file[index].render_fakeg() for index in (1, 0, 1)]


def test_fakeg_coordinate_only_frames_keep_order_state_and_last_row_at_eof():
    source = AutoTextParser(
        "1\ncharge 0 multiplicity 1\nHe 0 0 0\n1\ncharge -1 multiplicity 2\nO 0 0 1\n",
        parser_detection="xyz",
    )
    ids = [1, 0, 1]
    text = source.format_transform("fakeg", frame=ids)
    assert "Normal termination" not in text
    result = G16LogFileParserMemory().parse(text.rstrip("\n"))
    assert len(result.frames) == len(ids)
    for record, index in zip(result.frames, ids, strict=True):
        orig = source[index]
        assert record.atoms == orig.atoms
        assert (record.charge, record.multiplicity) == (orig.charge, orig.multiplicity)
        np.testing.assert_allclose(record.coords.m, orig.coords.m)
        assert record.title_card.strip() == f"charge {orig.charge} multiplicity {orig.multiplicity}"
    selected = result.render_fakeg(frame=1)
    assert "He " in selected
    assert "O " not in selected
    assert G16LogFileParserMemory().parse(selected)[0].charge == 0

    untitled = AutoTextParser("1\n\nHe 0 0 1\n", parser_detection="xyz")
    single = G16LogFileParserMemory().parse(untitled.format_transform("fakeg"))
    assert not single[0].title_card
    assert single[0].atoms == [2]


def test_fakeg_small_coordinates_and_sub_microangstrom_steps_survive_both_tables():
    source = AutoTextParser(
        "1\nfirst\nHe 1.4e-10 -1.0e-7 1.23456789\n1\nsecond\nHe 1.5e-10 -1.0e-7 1.23456791\n",
        parser_detection="xyz",
    )
    text = source.format_transform("fakeg", frame="all")
    assert text.count("0.00000000014") == text.count("0.00000000015") == 2
    copy = G16LogFileParserMemory().parse(text)
    for before, after in zip(source, copy, strict=True):
        np.testing.assert_array_equal(before.coords.m, after.coords.m)


def test_fakeg_preserves_input_and_standard_orientations_after_inspecting_tree(parsed_file):
    model = parsed_file.model_copy(deep=True)
    frame = model[0]
    assert frame.component_tree is not None
    frame.coords = (frame.coords + 1.25 * frame.coords.u).to("bohr")
    text = model.render_fakeg(frame=0)
    assert "Input orientation:" in text and "Standard orientation:" in text
    result = G16LogFileParserMemory().parse(text)[0]
    np.testing.assert_allclose(result.coords.m, frame.coords.m_as("angstrom"), atol=1e-6)
    np.testing.assert_allclose(result.standard_coords.m, frame.standard_coords.m, atol=1e-6)


def test_fakeg_rebuilds_edited_added_and_removed_fields_after_inspection():
    model = AutoFileParser(FIXTURE.with_name("water_raman_hf_sto3g.log"))
    frame = model[-1]
    snapshot = frame.component_tree
    initial = snapshot.render_fakeg()
    assert "SCF Done:" in initial and "Frequencies --" in initial
    frame.energies.reference_energy = -2 * atom_ureg.eV
    frame.thermal_informations.ZPVE = 3 * atom_ureg.kcal / atom_ureg.mol
    frame.temperature = 425 * atom_ureg.K
    frame.pressure = 0.25 * atom_ureg.atm
    frame.wall_time = 101 * atom_ureg.s
    for text in (model.render_fakeg(frame=-1), model.format_transform("fakeg", frame=-1)):
        result = G16LogFileParserMemory().parse(text)[-1]
        assert result.energies.reference_energy.m_as("eV") == pytest.approx(-2)
        assert result.thermal_informations.ZPVE.m_as("kcal/mol") == pytest.approx(3, abs=0.00032)
        assert result.temperature == frame.temperature
        assert result.pressure == frame.pressure
        assert result.wall_time == frame.wall_time
    assert snapshot.render_fakeg() == initial
    assert frame.component_tree.render_fakeg() == frame.render_fakeg()

    previous = frame.vibrations
    frame.vibrations = frame.thermal_informations = frame.energies = None
    text = frame.render_fakeg()
    assert "SCF Done:" not in text
    assert "Frequencies --" not in text
    assert "Zero-point correction=" not in text
    frame.vibrations = previous
    assert "Frequencies --" in frame.render_fakeg()


@pytest.mark.parametrize(
    "name,value", [("temperature", 374 * atom_ureg.K), ("pressure", 0.2 * atom_ureg.atm)]
)
def test_fakeg_independent_conditions_do_not_require_a_thermal_table(name, value):
    model = AutoFileParser(FIXTURE.with_name("water_raman_hf_sto3g.log"))
    frame = model[-1]
    frame.temperature = frame.pressure = frame.thermal_informations = None
    assert "Thermochemistry" not in frame.render_fakeg()
    setattr(frame, name, value)
    text = model.render_fakeg(frame=-1)
    assert " - End of Thermochemistry -" in text
    result = G16LogFileParserMemory().parse(text)[-1]
    assert result.pressure == frame.pressure
    assert result.temperature == frame.temperature
    assert "Zero-point correction=" not in text
    assert name.capitalize() in frame.component_tree.render_node("l716.thermochemistry.temperature")


def test_gjf_to_fakeg_converts_title_and_preserves_link0_resources():
    model = AutoTextParser(
        "%mem=96 GB\n%nproc=32\n#p HF/sto-3g\n\noxygen atom\n\n-1 2\nO 1 0 0\n\n",
        parser_detection="gjf",
    )
    model[0].coords[0, 2] = 2 * atom_ureg.angstrom
    rendered = model.format_transform("fakeg")
    frame = G16LogFileParserMemory().parse(rendered)[0]
    assert frame.title_card.strip() == "oxygen atom"
    assert frame.request_num_cpu == 32
    assert frame.request_memory.m_as("MiB") == 98304
    assert (frame.charge, frame.multiplicity) == (-1, 2)
    np.testing.assert_array_equal(frame.coords.m, [[1, 0, 2]])


def test_fakeg_split_files_have_independent_titles_and_resources(tmp_path):
    source = AutoTextParser(
        "#p HF\n\nfirst\n\n0 1\nHe 0 0 0\n\n--Link1--\n"
        "%nproc=16\n%mem=4GB\n#p HF\n\nsecond\n\n0 1\nHe 0 0 1\n\n",
        parser_detection="gjf",
    )
    rendered = source.format_transform(
        "fakeg",
        frame=[1, 0],
        embed_in_one_file=False,
        write_to_disk=True,
        file_path=tmp_path / "job.fakeg",
    )
    parser = G16LogFileParserMemory()
    combined = parser.parse(source.format_transform("fakeg", frame="all"))
    for index, title in enumerate(["first", "second"]):
        output = tmp_path / f"job{index:03d}.fakeg"
        text = output.read_text(encoding="utf-8")
        assert text == rendered[1 - index]
        standalone = parser.parse(text)
        from_disk = AutoFileParser(output)
        assert from_disk.source_format == "g16log"
        assert len(standalone) == len(from_disk) == 1
        for frame in (combined[index], standalone[0], from_disk[0]):
            assert frame.title_card.strip() == title
            assert frame.coords.m[0, 2] == index
            assert frame.request_num_cpu == (16 if index else None)
            if index:
                assert frame.request_memory.m_as("GiB") == 4
            else:
                assert frame.request_memory is None


def test_g16_vibration_vectors_are_rotated_once_across_validation_and_rendering():
    coords = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]]) * atom_ureg.angstrom
    standard = np.array([[2, 3, 4], [2, 4, 4], [1, 3, 4]]) * atom_ureg.angstrom
    mode = np.array([[0.2, -0.1, 0], [0.3, -0.2, 0.1], [0.4, -0.3, 0]]) * atom_ureg.angstrom
    frame = G16LogFileFrameMemory.model_validate(
        {
            "atoms": [8, 1, 1],
            "coords": coords.to("bohr"),
            "standard_coords": standard,
            "vibrations": {
                "frequencies": np.array([123.4567, 234.5678, 345.6789]) * atom_ureg.cm_1,
                "vibration_modes": [mode, -mode, 2 * mode],
                "orientation": "standard",
            },
        }
    )
    model = G16LogFileMemory()
    model.append(frame)
    expected = [[-0.1, -0.2, 0], [-0.2, -0.3, 0.1], [-0.3, -0.4, 0]]
    assert frame.vibrations.orientation == "input"
    np.testing.assert_allclose(frame.vibrations.vibration_modes[0].m, expected, atol=1e-12)
    copies = [
        G16LogFileFrameMemory.model_validate(frame.model_dump(exclude_computed_fields=True)),
        G16LogFileParserMemory().parse(model.render_fakeg())[0],
        G16LogFileParserMemory().parse(model.format_transform("fakeg"))[0],
    ]
    for copy in copies:
        np.testing.assert_allclose(copy.coords.m_as("angstrom"), coords.m, atol=1e-12)
        assert copy.vibrations.orientation == "input"
        for before, after in zip(
            frame.vibrations.vibration_modes, copy.vibrations.vibration_modes, strict=True
        ):
            np.testing.assert_allclose(before.m, after.m, atol=1e-12)


@pytest.mark.parametrize("orientation", ["Input", "Standard"])
def test_g16_orientation_table_requires_complete_finite_coordinates(orientation):
    header = (
        f"Gaussian 16: Test\n{orientation} orientation:\n -------\n"
        " Center Atomic Atomic Coordinates (Angstroms)\n Number Number Type X Y Z\n -------\n"
        " 1 8 0 1.2D-1 +2.0 3.4e-2\n"
    )
    parser = G16LogFileParserMemory()
    model = parser.parse(header + " 2 1 0 1.0 0.0 0.0\n -------  ")
    assert model[0].atoms == [8, 1]
    np.testing.assert_allclose(model[0].coords.m[0], [0.12, 2, 0.034])
    for bad in ("******", "1.2x", "1e999"):
        with pytest.raises(ValueError, match="orientation"):
            parser.parse(header + f" 2 1 0 1.0 0.0 {bad}\n -------")
    for index, number in ((1, 1), (3, 1), (2, 119)):
        with pytest.raises(ValueError, match="orientation"):
            parser.parse(header + f" {index} {number} 0 1.0 0.0 0.0\n -------")


@pytest.mark.parametrize("selected", ["all", [2, 0, 2], [1, 2, 0, 1]])
def test_fakeg_preserves_each_orca_ts_frequency_frame_and_its_geometry(selected, tmp_path):
    source = AutoFileParser(FIXTURE.parent.parent / "orca" / "test_ts_reopt_optts_orca.out")
    indices = list(range(3)) if selected == "all" else selected
    output = tmp_path / "trajectory.fakeg"
    text = source.format_transform("fakeg", frame=selected, write_to_disk=True, file_path=output)
    assert output.read_text(encoding="utf-8") == text
    reparsed = AutoFileParser(output)
    assert reparsed.source_format == "g16log"
    assert len(reparsed) == len(indices)
    for frame, index in zip(reparsed, indices, strict=True):
        np.testing.assert_allclose(
            frame.coords.m, source[index].coords.m_as("angstrom"), atol=5.1e-7, rtol=0
        )
        if index == 1:
            assert frame.vibrations is None
            continue
        expected = {0: -178.90, 2: -511.81}[index]
        assert frame.vibrations.frequencies.m_as("cm^-1")[0] == pytest.approx(expected)
        assert frame.vibrations.vibration_modes[0].m[0, 0] == pytest.approx(
            source[index].vibrations.vibration_modes[0].m[0, 0], abs=1e-6
        )


def test_combined_fakeg_transforms_keep_archive_frames_and_requested_repetitions(parsed_file):
    assert len(parsed_file) == 6
    indices = [5, 0, 4, 4, 1, 5]
    for selected, text in (
        (indices, parsed_file.render_fakeg(frame=indices)),
        (indices, parsed_file.format_transform("fakeg", frame=indices)),
        (list(range(6)), parsed_file.format_transform("fakeg", frame="all")),
    ):
        restored = G16LogFileParserMemory().parse(text)
        assert len(restored) == len(selected)
        for frame, i in zip(restored, selected, strict=True):
            before = parsed_file[i]
            assert (frame.vibrations is None) == (before.vibrations is None)
            assert frame.energies.reference_energy.m_as("hartree") == pytest.approx(
                before.energies.reference_energy.m_as("hartree"), abs=5.01e-10
            )
            np.testing.assert_allclose(frame.coords.m, before.coords.m, atol=5.1e-7, rtol=0)


def test_fakeg_optimization_keeps_link1_headers_and_small_or_incomplete_metrics():
    job = G16LogFileParserMemory().parse(FIXTURE.read_text())
    for index, frame in enumerate(job.frames[:2]):
        frame.title_card = f"job {index}"
        frame.keywords = f"#p opt hf/sto-{index + 2}g"
    first, second = job.frames[:2]
    first.geometry_optimization_status.max_force = 3e-9 * atom_ureg.hartree / atom_ureg.bohr
    first.geometry_optimization_status.max_force_threshold = (
        1e-10 * atom_ureg.hartree / atom_ureg.bohr
    )
    second.geometry_optimization_status.max_force_threshold = None
    selected = job.format_transform("fakeg", frame=[1, 0, 1])
    restored = G16LogFileParserMemory(capture_source_evidence=True).parse(selected)
    assert [frame.title_card for frame in restored] == ["job 1", "job 0", "job 1"]
    assert [frame.keywords for frame in restored] == [
        second.keywords,
        first.keywords,
        second.keywords,
    ]
    assert restored[0].geometry_optimization_status.max_force_threshold is None
    assert restored[0].geometry_optimization_status.source_converged["max_force"] is None
    assert (
        restored[0].geometry_optimization_status.max_force
        == second.geometry_optimization_status.max_force
    )
    single = G16LogFileParserMemory().parse(job.format_transform("fakeg", frame=0))[0]
    for frame in (restored[1], single):
        metrics = frame.geometry_optimization_status
        assert metrics.max_force.m_as("hartree/bohr") == pytest.approx(3e-9, abs=1e-18)
        assert metrics.max_force_threshold.m_as("hartree/bohr") == pytest.approx(1e-10, abs=1e-18)
        assert metrics.max_force_converged is False


@pytest.mark.parametrize("field", ["max_force", "max_displacement_threshold"])
def test_fakeg_rejects_nonfinite_convergence_metrics(field):
    job = G16LogFileParserMemory().parse(FIXTURE.read_text())
    metrics = job[0].geometry_optimization_status
    setattr(metrics, field, float("nan") * getattr(metrics, field).units)
    with pytest.raises(ValueError, match="finite convergence"):
        job.format_transform("fakeg", frame=[0, 1])


@pytest.mark.parametrize("field", ["vibrational_temperatures", "rotational_constants"])
def test_fakeg_invalid_thermal_fields_do_not_become_linear_rotor_overflows(field):
    job = AutoFileParser(FIXTURE.parent / "water_raman_hf_sto3g.log")
    getattr(job[-1].thermal_informations, field).m[0] = np.nan
    with pytest.raises(ValueError, match="finite"):
        job.format_transform("fakeg")
