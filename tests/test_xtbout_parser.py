from __future__ import annotations

import json
from pathlib import Path
from typing import cast

import numpy as np
import pytest

from molop.io import AutoParser  # type: ignore[reportMissingImports]
from molop.io.codec_exceptions import UnsupportedFormatError
from molop.io.logic.xtb.output.models.XTBOutputFile import XTBOutputFileDisk
from molop.io.logic.xtb.output.parsers._xtb_output_extractors import (
    extract_xtb_coords,
    extract_xtb_dipole,
    extract_xtb_final_energy,
    extract_xtb_orbitals,
    extract_xtb_populations,
    extract_xtb_rotation_constants,
    extract_xtb_single_point_properties,
    extract_xtb_vibrations,
)
from molop.io.logic.xtb.output.parsers.XTBOutputFileParser import (
    XTBOutputFileParserDisk,
    XTBOutputFileParserMemory,
)


FIXTURE_DIR = Path(__file__).resolve().parent / "test_files" / "xtbout"


@pytest.mark.parametrize(
    "block",
    [
        "$coord\n0 0 0 O\n**** 0 0 H\n0 0 1 H\n$end",
        "$coord\n0 0 0 O\n0 0 1 H",
        "$coord\n0 0 0 O\n0 0 1D400 H\n$end",
        "$coord\n0 0 0 O\n0 1 H\n$end",
        "$coord\n$end",
        "$coord\n0 0 0 *\n$end",
        "$coord frac\n0 0 1 C\n$end",
        "$coord\n0 0 1 C\n$endother",
        "$coord\n0 0 1 C\n$end 3",
        "$coord\n0 0 1 C\n$end\n$coord\n0 0 0 H\n$end",
        "$coord\n0 0 1 C 0 1 2 H\n$end",
        "$coord\n0 0 ２ C\n$end",
        "$coord\n1_2 0 0 O\n$end",
        "1\n xtb: test\nO 0 0 0\nH 1 0 0",
        "1\n xtb: test\nO 0 0 0 H 1 0 0",
        "1\n xtb: test\nO 0 0 0\n\nH 1 0 0",
        "1\n xtb: test\nO 0 0 0\nH nan 0 0",
        "not a recognized geometry",
        "0\nempty XYZ",
        "2\n xtb: test\nO 0 0 0\nH nan 0 1",
        "2\n xtb: test\nO 0 0 0",
        "  2  0  0  0  0  0  999 V2000\n  0.0 0.0 0.0 O",
        "  1  0  0  0  0  0  999 V2000\n  0.0 0.0 0.0 O\n  0.0 0.0 1.0 H\nM  END",
    ],
)
def test_xtb_malformed_final_structure_cannot_become_a_partial_geometry(block):
    with pytest.raises(ValueError, match="xTB"):
        extract_xtb_coords(" final structure:\n================\n" + block)


def test_xtb_v2000_preserves_touching_fixed_width_fields():
    row = f"{1.5:10.4f}{-1000.75:10.4f}{-5000:10.4f} Cl  0  0  0  0\n"
    count_line = f"{100:3d}{101:3d}  0  0  0  0            999 V2000\n"
    atoms, coords, precision, _ = extract_xtb_coords("final structure:\n" + count_line + row * 100)
    assert atoms == [17] * 100
    assert precision == 4
    np.testing.assert_allclose(coords.m_as("angstrom"), [[1.5, -1000.75, -5000]] * 100)


@pytest.mark.parametrize("rows", ["", "1 H 1 0 0 0 0 0 0\n* O 6 0 0 0 0 0 1"])
def test_xtb_corrupt_setup_without_an_atom_count_is_not_a_partial_geometry(rows):
    with pytest.raises(ValueError, match="xTB"):
        extract_xtb_coords(f"Z q(EN) CN RAES Cart. coordinates\n{rows}")


@pytest.mark.parametrize(
    ("fixture", "hydrogen_x"),
    [
        ("xtb_5_8_1_legacy_contract.out", 2.05),
        ("xtb_6_1_opt.out", 5.72449),
    ],
)
def test_xtb_legacy_setup_is_used_only_when_final_structure_is_absent(fixture, hydrogen_x):
    source = (FIXTURE_DIR / fixture).read_text(encoding="utf-8")
    parser = XTBOutputFileParserMemory(capture_source_evidence=True)
    initial = parser.parse(source.partition("final structure:")[0])[0]
    final = parser.parse(source)[0]
    assert initial.atoms == final.atoms == [6, 1, 1, 1, 1]
    assert initial.coords[1, 0].m_as("bohr") == pytest.approx(hydrogen_x)
    assert initial.coordinate_decimal_places == 5
    assert initial.coordinate_provenance == "xTB legacy calculation setup in source atom order"
    assert final.coordinate_provenance == "xTB final structure in source atom order"
    assert not np.allclose(initial.coords.magnitude, final.coords.magnitude)


@pytest.mark.parametrize(
    "second_row",
    [
        "",
        "1 H 1 0 0 0 1 0 0",
        "3 H 1 0 0 0 1 0 0",
        "2 H 1 0 0 0 1 0",
        "2 H 1 0 0 0 1 0 nan",
    ],
)
def test_xtb_rejects_incomplete_or_misaligned_setup(second_row):
    with pytest.raises(ValueError, match="xTB"):
        extract_xtb_coords(
            "number of atoms : 2\nZ q(EN) CN RAES Cart. coordinates\n"
            f"1 H 1 0 0 0 0 0 0\n{second_row}\n\n2 H 1 0 0 0 1 0 0"
        )


def test_xtb_explicit_coord_unit_and_precision_are_respected():
    atoms, coords, precision, _ = extract_xtb_coords(
        "final structure:\n$coord angs\n1.25d+00 0 0 c\n$end"
    )
    assert atoms == [6]
    assert coords[0, 0].m_as("angstrom") == pytest.approx(1.25)
    assert precision == 2
    with pytest.raises(ValueError, match="number of atoms"):
        extract_xtb_coords("number of atoms : 2\nfinal structure:\n$coord\n0 0 1 H\n$end")


@pytest.mark.parametrize("token", ["2.1", "1_0", "1 2", "*****", "-1", "0", ""])
def test_xtb_bad_printed_atom_count_is_not_treated_as_missing(token):
    with pytest.raises(ValueError, match="xTB number of atoms"):
        extract_xtb_coords(f"number of atoms : {token}\nfinal structure:\n$coord\n0 0 1 H\n$end\n")


def test_xtb_printed_coord_permits_frozen_atoms_comments_and_later_results():
    atoms, coords, precision, _ = extract_xtb_coords(
        "final structure:\n$coord angs\n1.25d+00 0 0 c F # fixed\n$end\n total energy -5 Eh\n"
    )
    assert atoms == [6] and precision == 2
    assert coords[0, 0].m_as("angstrom") == pytest.approx(1.25)


def test_xtb_mass_and_raman_sections_remain_independent_without_ir():
    text = """ projected vibrational frequencies (cm⁻¹)
eigval : 0 0 0 0 0 0
eigval : -1.5D+02 310.5 871
 reduced masses (amu)
   7: 2.1    9: 4.2    8: 3.4
 Raman intensities (Å⁴*amu⁻¹)
   9: 1.4    8: 8.0    7: 0.1
 output can be read by thermo
"""
    vibrations = extract_xtb_vibrations(text)
    assert vibrations is not None
    assert vibrations.source_mode_indices == [7, 8, 9]
    np.testing.assert_allclose(vibrations.frequencies.magnitude, [-150, 310.5, 871])
    np.testing.assert_allclose(vibrations.reduced_masses.magnitude, [2.1, 3.4, 4.2])
    np.testing.assert_allclose(vibrations.raman_activities.magnitude, [0.1, 8, 1.4])
    assert len(vibrations.IR_intensities) == 0


def test_xtb_projection_alone_does_not_create_vibrations():
    text = " projected vibrational frequencies (cm⁻¹)\neigval : 0 0 0 0 0 -0.00\n"
    assert extract_xtb_vibrations(text) is None


@pytest.mark.parametrize("external", [5, 6])
@pytest.mark.parametrize("soft", ["-0.01", "0.01", "-1D-7"])
def test_xtb_keeps_nonzero_soft_modes_and_their_printed_intensities(external, soft):
    values = ["-0.00"] * external + [soft, "310.5", "871"]
    first = external + 1
    text = f""" projected vibrational frequencies (cm⁻¹)
eigval : {" ".join(values)}
 IR intensities (km·mol⁻¹)
  {first}: 2.0 {first + 1}: 3.0 {first + 2}: 4.0
"""
    vibrations = extract_xtb_vibrations(text)
    assert vibrations is not None
    assert vibrations.source_mode_indices == [first, first + 1, first + 2]
    assert vibrations.num_imaginary == int(soft.startswith("-"))
    assert vibrations.frequencies.magnitude[0] == pytest.approx(float(soft.replace("D", "e")))
    np.testing.assert_allclose(vibrations.IR_intensities.magnitude, [2, 3, 4])


@pytest.mark.parametrize("extra", ["1: ****", "-1: 0.0", "3: 1.0bad", "3.5: 1.0"])
def test_xtb_malformed_extra_indexed_rows_invalidate_only_their_channel(extra):
    text = f""" projected vibrational frequencies (cm⁻¹)
eigval : -12.5 324
 reduced masses (amu)
   1: 1.2 2: 4.5
 IR intensities (km·mol⁻¹)
   1: 4.2 2: 8.1 {extra}
"""
    vibrations = extract_xtb_vibrations(text)
    assert vibrations is not None
    assert len(vibrations.IR_intensities) == 0
    np.testing.assert_allclose(vibrations.reduced_masses.magnitude, [1.2, 4.5])


@pytest.mark.parametrize("invalid", ["3: 8.1", "1: 8.1", "-2: 8.1", "2: 8.1oops", "2: 8.1 2: 0.1"])
def test_xtb_invalid_intensity_cannot_relabel_modes(invalid):
    text = f""" projected vibrational frequencies (cm⁻¹)
eigval : -12.5 324
 IR intensities (km·mol⁻¹)
   1: 4.2   {invalid}
"""
    vibrations = extract_xtb_vibrations(text)
    assert vibrations is not None
    assert vibrations.source_mode_indices == [None, None]
    assert len(vibrations.IR_intensities) == 0


@pytest.mark.parametrize("invalid", ["*****", "1e400", "2.5bad"])
def test_xtb_invalid_eigenvalue_cannot_shift_following_frequencies(invalid):
    text = f""" projected vibrational frequencies (cm⁻¹)
eigval : -23.1 {invalid} 402
 reduced masses (amu)
   1: 2.1    2: 4.2    3: 3.4
"""
    assert extract_xtb_vibrations(text) is None


def test_xtbout_all_maintained_fixtures_parse_with_supported_major_versions() -> None:
    fixture_paths = sorted(FIXTURE_DIR.glob("*.out"))

    assert len(fixture_paths) >= 14
    for fixture_path in fixture_paths:
        parsed = XTBOutputFileParserDisk().parse(str(fixture_path), release_file_content=True)

        assert len(parsed.frames) == 1, fixture_path.name
        assert parsed.qm_software == "xTB", fixture_path.name
        assert parsed.qm_software_version.split(".", 1)[0] in {"5", "6"}, fixture_path.name
        assert parsed.frames[0].energies is not None, fixture_path.name
        assert parsed.frames[0].energies.total_energy is not None, fixture_path.name


def test_xtbout_legacy_v5_contract_parses_metadata_geometry_and_results() -> None:
    fixture_path = FIXTURE_DIR / "xtb_5_8_1_legacy_contract.out"
    parsed = XTBOutputFileParserDisk().parse(str(fixture_path), release_file_content=False)
    frame = parsed.frames[0]

    assert parsed.qm_software_version == "5.8.1 (legacy-contract)"
    assert parsed.input_file_name == "methane.xyz"
    assert parsed.keywords == "xtb methane.xyz --opt"
    assert parsed.method == "GFN-xTB"
    assert parsed.model_chemistry.method_family == "SEMIEMPIRICAL"
    assert parsed.request_num_cpu == 2
    assert parsed.charge == 0
    assert parsed.multiplicity == 1
    assert [task.task_type for task in parsed.task_requests] == ["opt"]
    assert frame.atoms == [6, 1, 1, 1, 1]
    assert frame.coords.shape == (5, 3)
    assert frame.coords[1, 0].m_as("angstrom") == pytest.approx(1.0821673963, abs=1.0e-9)
    assert frame.energies is not None
    assert frame.energies.total_energy.m_as("hartree") == pytest.approx(-4.1752185)
    assert frame.molecular_orbitals is not None
    assert len(frame.molecular_orbitals.alpha_energies) == 8
    assert frame.geometry_optimization_status is not None
    assert frame.geometry_optimization_status.geometry_optimized is True
    assert frame.status is not None
    assert frame.status.scf_converged is True
    assert frame.status.normal_terminated is True
    assert frame.running_time.m_as("second") == pytest.approx(0.125)


def test_xtbout_major_seven_uses_the_modern_six_contract() -> None:
    source = (FIXTURE_DIR / "dsgdb9nsd_130336-5_opt.out").read_text(encoding="utf-8")
    future_source = source.replace("* xtb version 6.6.1", "* xtb version 7.0.0", 1)

    parsed_v6 = XTBOutputFileParserMemory().parse(source)
    parsed_v7 = XTBOutputFileParserMemory().parse(future_source)
    frame_v6 = parsed_v6.frames[0]
    frame_v7 = parsed_v7.frames[0]

    assert parsed_v7.qm_software_version.startswith("7.0.0")
    assert parsed_v7.method == parsed_v6.method
    assert parsed_v7.charge == parsed_v6.charge
    assert parsed_v7.multiplicity == parsed_v6.multiplicity
    assert parsed_v7.task_requests == parsed_v6.task_requests
    assert frame_v7.atoms == frame_v6.atoms
    assert np.array_equal(frame_v7.coords.magnitude, frame_v6.coords.magnitude)
    assert frame_v7.energies == frame_v6.energies
    assert frame_v7.molecular_orbitals is not None
    assert frame_v6.molecular_orbitals is not None
    np.testing.assert_allclose(
        frame_v7.molecular_orbitals.alpha_energies.magnitude,
        frame_v6.molecular_orbitals.alpha_energies.magnitude,
        equal_nan=True,
    )
    assert (
        frame_v7.molecular_orbitals.alpha_occupancies
        == frame_v6.molecular_orbitals.alpha_occupancies
    )
    assert frame_v7.charge_spin_populations is not None
    assert frame_v6.charge_spin_populations is not None
    np.testing.assert_allclose(
        frame_v7.charge_spin_populations["mulliken_charges"].values,
        frame_v6.charge_spin_populations["mulliken_charges"].values,
    )
    assert frame_v7.geometry_optimization_status == frame_v6.geometry_optimization_status
    assert frame_v7.gradient_norm == frame_v6.gradient_norm
    assert frame_v7.status == frame_v6.status


def test_xtbout_modern_single_point_keeps_results_without_embedded_geometry() -> None:
    fixture_path = FIXTURE_DIR / "dsgdb9nsd_130336-5.out"
    parsed = XTBOutputFileParserDisk().parse(str(fixture_path))
    frame = parsed.frames[0]

    assert parsed.qm_software_version == "6.6.1"
    assert parsed.method == "GFN1-xTB"
    assert parsed.multiplicity == 2
    assert [task.task_type for task in parsed.task_requests] == ["sp"]
    assert frame.atoms == []
    assert frame.energies is not None
    assert frame.energies.total_energy.m_as("hartree") == pytest.approx(-26.768157593822)
    assert frame.molecular_orbitals is not None
    assert len(frame.molecular_orbitals.alpha_energies) == 44
    assert frame.molecular_orbitals.HOMO_energy.m_as("hartree") == pytest.approx(-0.3448964)
    assert frame.charge_spin_populations is None
    assert frame.polarizability is None and frame.bond_orders is None
    ion = frame.vertical_states["ip"]
    assert ion.charge == frame.charge + 1
    assert ion.energies.total_energy.m_as("hartree") == pytest.approx(-26.296158842419)
    assert ion.molecular_orbitals.HOMO_energy.m_as("hartree") == pytest.approx(-0.5973508)
    assert ion.molecular_orbitals.alpha_occupancies[21] is None
    assert ion.molecular_orbitals.total_occupancies[21] == pytest.approx(1.6819)
    assert len(ion.charge_spin_populations["mulliken_charges"].values) == 13
    assert ion.charge_spin_populations["mulliken_charges"].source_label == "Mulliken/CM5 charges"
    assert ion.charge_spin_populations["cm5_charges"].scheme == "cm5"
    assert sum(ion.charge_spin_populations["cm5_charges"].values) == pytest.approx(1, abs=1e-4)
    assert np.linalg.norm(ion.polarizability.dipole.m_as("debye")) == pytest.approx(
        12.134, abs=0.001
    )
    assert frame.single_point_properties is not None
    assert frame.single_point_properties.vip.m_as("eV/particle") == pytest.approx(7.9982)


def test_xtbout_vipea_separates_reference_and_attached_electron_results():
    content = (FIXTURE_DIR / "dsgdb9nsd_123127-1-vipea.out").read_text(encoding="utf-8")
    parsed = XTBOutputFileParserMemory(capture_source_evidence=True).parse(content)
    assert len(parsed) == 1
    frame = parsed[0]
    assert frame.charge == 0
    assert frame.energies.total_energy.m_as("hartree") == pytest.approx(-32.915591584482)
    assert "-32.915591584482" in frame.energies.observations[0].source_label
    assert frame.molecular_orbitals.HOMO_energy.m_as("hartree") == pytest.approx(-0.1982999)
    assert frame.charge_spin_populations is None
    assert set(frame.vertical_states) == {"ea"}
    ion = frame.vertical_states["ea"]
    assert ion.charge == -1
    assert "-32.999451297611" in ion.energies.observations[0].source_label
    assert ion.molecular_orbitals.HOMO_energy.m_as("hartree") == pytest.approx(0.0240766)
    assert sum(ion.charge_spin_populations["mulliken_charges"].values) == pytest.approx(
        -1, abs=1e-4
    )
    assert np.linalg.norm(ion.polarizability.dipole.m_as("debye")) == pytest.approx(
        7.158, abs=0.001
    )
    json.dumps(frame.to_unitless_dump_with_unit_keys(include={"vertical_states"}), allow_nan=False)
    minimal = XTBOutputFileParserMemory(only_extract_structure=True).parse(content)[0]
    assert not minimal.vertical_states and minimal.energies is None


def test_xtbout_dipole_components_in_atomic_units_match_the_printed_debye_norm():
    frame = XTBOutputFileParserDisk().parse(str(FIXTURE_DIR / "dsgdb9nsd_130336-5_opt.out"))[0]
    vector = frame.polarizability.dipole
    np.testing.assert_allclose(vector.m_as("elementary_charge * bohr"), [-4.465, -1.595, 0.019])
    assert np.linalg.norm(vector.m_as("debye")) == pytest.approx(12.051, abs=0.003)


@pytest.mark.parametrize(
    ("fixture_name", "expected_energy", "expected_gradient_norm"),
    [
        ("dsgdb9nsd_130336-5_opt.out", -25.324456612331, 0.0005850),
        ("dsgdb9nsd_130336-5_sdf_opt.out", -25.324456688174, 0.0005531),
    ],
)
def test_xtbout_modern_optimization_parses_xyz_and_sdf_final_structures(
    fixture_name: str,
    expected_energy: float,
    expected_gradient_norm: float,
) -> None:
    parsed = XTBOutputFileParserDisk().parse(str(FIXTURE_DIR / fixture_name))
    frame = parsed.frames[0]

    assert frame.atoms == [7, 1, 1, 1, 6, 6, 6, 6, 6, 7, 7, 8, 1]
    assert frame.coords.shape == (13, 3)
    assert np.isfinite(frame.coords.magnitude).all()
    assert frame.energies is not None
    assert frame.energies.total_energy.m_as("hartree") == pytest.approx(expected_energy)
    assert frame.geometry_optimization_status is not None
    assert frame.geometry_optimization_status.geometry_optimized is True
    assert frame.gradient_norm is not None
    assert frame.gradient_norm.m_as("hartree/bohr") == pytest.approx(expected_gradient_norm)
    assert frame.polarizability is not None
    assert frame.polarizability.dipole.shape == (3,)
    assert frame.rotation_constants.shape == (3,)
    assert frame.thermal_informations is None


def test_xtbout_frequency_and_thermochemistry_are_structured() -> None:
    parsed = XTBOutputFileParserDisk().parse(str(FIXTURE_DIR / "6-6-1-hess.out"))
    frame = parsed.frames[0]

    assert [task.task_type for task in parsed.task_requests] == ["opt", "freq"]
    assert frame.vibrations is not None
    assert len(frame.vibrations) == 36
    assert frame.vibrations.num_imaginary == 1
    assert frame.vibrations.frequencies[0].m_as("cm^-1") == pytest.approx(-193.94)
    assert len(frame.vibrations.reduced_masses) == 36
    assert len(frame.vibrations.IR_intensities) == 36
    assert frame.thermal_informations is not None
    assert frame.thermal_informations.ZPVE.m_as("hartree/particle") == pytest.approx(0.094224490746)
    assert frame.thermal_informations.H_T.m_as("hartree/particle") == pytest.approx(
        -26.415301029112
    )
    assert frame.thermal_informations.G_T.m_as("hartree/particle") == pytest.approx(
        -26.455552821913
    )
    assert frame.thermal_informations.C_V.m_as("cal/mol/K") == pytest.approx(29.8614)
    assert frame.thermal_informations.S.m_as("cal/mol/K") == pytest.approx(84.7170)


def test_xtbout_does_not_infer_per_atom_masses_without_an_explicit_mass_table() -> None:
    parsed = XTBOutputFileParserDisk().parse(str(FIXTURE_DIR / "6-6-1-hess.out"))
    frame = parsed.frames[0]

    assert frame.atomic_masses is None
    assert frame.atomic_masses_source is None


@pytest.mark.parametrize(
    "old,new",
    [
        ("2H      -0.050", "1H      -0.050"),
        ("2H      -0.050", "2C      -0.050"),
        ("2H      -0.050", "2H      ******"),
        ("2H      -0.050", "2H      1D+999"),
        ("13H      -0.117", "13H      ******"),
        ("0.003    0.004", "0.003    0.004bad"),
    ],
)
def test_xtb_fukui_tables_must_match_source_indices_and_independent_elements(old, new):
    source = (FIXTURE_DIR / "dsgdb9nsd_130336-5_fukui.out").read_text(encoding="utf-8")
    assert old in source
    frame = XTBOutputFileParserMemory().parse(source.replace(old, new))[0]
    assert frame.atoms == []
    assert frame.energies.total_energy is not None
    assert len(frame.charge_spin_populations["mulliken_charges"].values) == 13
    assert frame.single_point_properties is None


@pytest.mark.parametrize("row", ["1 999 X 0.0 0.0", "1 1 H 0.0 1D+999", "1 1 H 0.0 0.1bad"])
def test_xtb_invalid_charges_do_not_poison_the_frame(row):
    assert extract_xtb_populations("# Z covCN q C6AA\n" + row) is None


def test_xtb_mulliken_table_rejects_unknown_elements():
    assert extract_xtb_populations("Mulliken/CM5 charges n(s) n(p) n(d)\n1Xx 0.0 0.1") is None


def test_xtb_malformed_atomic_table_leaves_scalar_results_available():
    text = (FIXTURE_DIR / "dsgdb9nsd_123127-1-vipea.out").read_text(encoding="utf-8")
    text += "\n# f(+) f(-) f(0)\n 1N 0.0 0.1 0.05\n 3H 0.1 0.2 0.15\n"
    properties = extract_xtb_single_point_properties(text)
    assert properties.vea is not None
    assert properties.atomic_property_names == []


@pytest.mark.parametrize(
    "bad",
    [
        "2 *** -0.3 -8.1 (HOMO)",
        "2 2.0 -0.3 bad (HOMO)",
        "2 2.0 -0.3 6.0 -8.1 (HOMO)",
        "2 2.0 1e999 -8.1 (HOMO)",
        "2 2.0 -0.3 -8.1 (LUMO)",
        "2 3.0 -0.3 -8.1 (HOMO)",
        "6 2.0 -0.3 -8.1 (HOMO)",
    ],
)
def test_malformed_xtb_orbital_rows_cannot_be_shifted_or_reinterpreted(bad):
    text = f"# atomic orbitals 3\n# Occupation Energy/Eh Energy/eV\n1 2.0 -0.5 -13.6\n{bad}\n3 0.05 1.36 (LUMO)\nHL-Gap"
    assert extract_xtb_orbitals(text) is None


@pytest.mark.parametrize(
    "rows",
    [
        "1 2.0 -0.5 -13.6\n3 0.1 2.7",
        "1 2.0 -0.5 -13.6\n2 0.1 2.7",
        "1 2.0 -0.5 -13.6\n... 2.0 -0.3 -8.1\n3 0.1 2.7",
        "1 2.0 -0.5 -13.6\n... ...\n... ...\n3 0.1 2.7",
        "1 2.0 -0.5 -13.6\n2 0.1 2.7 (LUMO)\n3 0.2 5.4 (HOMO)",
    ],
)
def test_xtb_orbital_count_omissions_and_labels_must_agree(rows):
    source = f"# atomic orbitals 3\n# Occupation Energy/Eh Energy/eV\n{rows}\nHL-Gap"
    assert extract_xtb_orbitals(source) is None


def test_xtb_blank_line_does_not_truncate_unbounded_orbital_table():
    text = "# Occupation Energy/Eh Energy/eV\n1 2.0 -0.5 -13.6\n\n2 0.1 2.7 (LUMO)\n"
    orbitals = extract_xtb_orbitals(text)
    assert orbitals is not None
    assert orbitals.LUMO_id == 1
    assert extract_xtb_orbitals(text + "... ... ...\n") is None


def test_xtb_frontier_neighbors_are_unavailable_across_explicit_ellipses():
    text = """# Occupation Energy/Eh Energy/eV
1 2.0 -0.5 -13.6
... ... ... ...
5 2.0 -0.3 -8.1 (HOMO)
6 0.05 1.36 (LUMO)
... ... ...
10 0.42 11.4
HL-Gap"""
    orbitals = extract_xtb_orbitals(text)
    assert orbitals.HOMO_id == 4 and orbitals.LUMO_id == 5
    assert orbitals.NHOMO_id is orbitals.beta_NHOMO_id is None
    assert orbitals.SLUMO_id is orbitals.beta_SLUMO_id is None
    assert orbitals[3].alpha_energy is None


def test_xtbout_fukui_indices_are_structured() -> None:
    parsed = XTBOutputFileParserDisk().parse(str(FIXTURE_DIR / "dsgdb9nsd_130336-5_fukui.out"))
    properties = parsed.frames[0].single_point_properties

    assert properties is not None
    assert len(properties.fukui_positive) == 13
    assert len(properties.fukui_negative) == 13
    assert len(properties.fukui_zero) == 13
    assert properties.fukui_positive[0] == pytest.approx(0.004)


def test_xtbout_vipea_and_gei_properties_are_structured() -> None:
    parsed = XTBOutputFileParserDisk().parse(str(FIXTURE_DIR / "dsgdb9nsd_123127-1-vipea.out"))
    properties = parsed.frames[0].single_point_properties

    assert properties is not None
    assert properties.vip.m_as("eV/particle") == pytest.approx(4.3218)
    assert properties.vea.m_as("eV/particle") == pytest.approx(-2.5636)

    gei_text = """
     |                           x T B                           |
     |               Version 6.6.1 (property-contract)          |
program call               : xtb molecule.xyz --vipea
coordinate file            : molecule.xyz
   *** convergence criteria satisfied after 3 iterations ***
total E       :      -4.0000000
Global electrophilicity index (eV):    1.2345
 * finished run on 2024/01/01 at 00:00:00.000
"""
    gei_frame = XTBOutputFileParserMemory().parse(gei_text).frames[0]

    assert gei_frame.single_point_properties is not None
    assert gei_frame.single_point_properties.gei.m_as("eV/particle") == pytest.approx(1.2345)


def test_autoparser_detects_xtbout_and_preserves_source_evidence() -> None:
    fixture_path = FIXTURE_DIR / "xtb_6_3_2_opt.out"
    source_text = fixture_path.read_bytes().decode("utf-8")
    batch = AutoParser(str(fixture_path), capture_source_evidence=True)
    parsed = cast(XTBOutputFileDisk, batch[0])
    frame = parsed.frames[0]

    assert parsed.detected_format_id == "xtbout"
    assert parsed.source_format == "xtbout"
    assert parsed.source_segments[0].source_span.start_char == 0
    assert parsed.source_segments[0].source_span.end_char == len(source_text)
    assert frame.source_span.start_char == 0
    assert frame.source_span.end_char == len(source_text)
    assert frame.coordinate_source == "observed"
    assert frame.energies is not None
    assert len(frame.energies.observations) == 1
    assert frame.energies.observations[0].source_label.startswith("| TOTAL ENERGY")


@pytest.mark.parametrize("major", [0, 4])
def test_xtbout_explicitly_rejects_versions_before_five(major: int) -> None:
    text = f"""
     |                           x T B                           |
     |               Version {major}.0.0 (unsupported)               |
"""

    with pytest.raises(UnsupportedFormatError, match="below the supported minimum 5"):
        XTBOutputFileParserMemory().parse(text)


def test_xtbout_probe_does_not_claim_gaussian_or_orca_outputs() -> None:
    g16_path = Path(__file__).resolve().parent / "test_files" / "g16log" / "H2O.log"
    orca_path = Path(__file__).resolve().parent / "test_files" / "orca" / "H2_sp_orca.out"

    assert XTBOutputFileParserDisk.probe_file_format(g16_path) is False
    assert XTBOutputFileParserDisk.probe_file_format(orca_path) is False


@pytest.mark.parametrize(
    ("ending", "expected"),
    [
        ("", None),
        ("normal termination of xtb", True),
        ("abnormal termination of xtb", False),
        ("* finished run on 2024/01/01\nERROR STOP", False),
    ],
)
def test_xtb_termination_requires_evidence(ending, expected):
    source = (
        (FIXTURE_DIR / "xtb_5_8_1_legacy_contract.out")
        .read_text(encoding="utf-8")
        .split("* finished run on")[0]
    )
    parsed = XTBOutputFileParserMemory().parse(source + "\n" + ending + "\n")
    assert parsed.status.normal_terminated is expected
    assert parsed.is_error is (None if expected is None else not expected)


@pytest.mark.parametrize("only_last_frame", [False, True])
def test_xtb_checks_each_run_even_after_the_probe_prefix(only_last_frame):
    first = (FIXTURE_DIR / "dsgdb9nsd_130336-5_opt.out").read_text(encoding="utf-8")
    assert len(first) > 20_000
    parser = XTBOutputFileParserMemory(only_last_frame=only_last_frame)
    invalid = first.replace("* xtb version 6.6.1", "* xtb version 4.0.0", 1)
    with pytest.raises(UnsupportedFormatError, match="below the supported minimum 5"):
        parser.parse(first + "\n" + invalid)

    last = first.replace("* xtb version 6.6.1", "* xtb version 7.0.0", 1)
    parsed = parser.parse(first + "\n" + last)
    assert parsed.qm_software_version == parsed[-1].qm_software_version == "7.0.0"
    if not only_last_frame:
        assert parsed[0].qm_software_version == "6.6.1"
    assert parsed.status == parsed[-1].status
    assert parsed.status is not parsed[-1].status


@pytest.mark.parametrize(
    "rows",
    [
        "occ. : 2 2\neps : -10\nocc. : 0\neps : -5 3",
        "occ. : 2 0\neps : -10 5\nocc. : 1",
        "occ. : 2 0\neps : -10 5\neps : 6",
        "occ. : 2 0\neps : -10x 3",
        "occ. : 3 0\neps : -10 3",
        "occ. : 2 0\neps : -10 1E+999",
        "# : 1 3\nocc. : 2 0\neps : -10 3",
        "# : 1 2 3\nocc. : 2 0\neps : -10 3",
    ],
)
def test_legacy_orbitals_require_complete_pairs_in_each_print_block(rows):
    assert extract_xtb_orbitals(f"eigenvalues\n{rows}\nSCC energy : -1.0\n") is None


@pytest.mark.parametrize(
    "form",
    [
        "| TOTAL ENERGY {} Eh |",
        ":: total energy {} Eh ::",
        "total E : {}",
        "* total energy : {} Eh change 0.001 Eh",
    ],
)
@pytest.mark.parametrize("bad", ["-12.3D-", "1.2e999", ".2junk", "-0.2.3", "1_000", "****"])
def test_xtb_invalid_final_energy_does_not_reuse_an_earlier_iteration(form, bad):
    opts = {"method": "GFN2-xTB", "capture_source_evidence": True}
    text = form.format("-1.23D+01") + "\n"
    valid = extract_xtb_final_energy(text, **opts)
    assert valid.electronic_energy.m_as("hartree") == pytest.approx(-12.3)
    assert valid.observations[0].value == valid.electronic_energy
    assert extract_xtb_final_energy(text + form.format(bad), **opts) is None
    assert extract_xtb_final_energy(form.format("\n-1.0"), **opts) is None


@pytest.mark.parametrize(
    "tail",
    [
        "| TOTAL ENERGY",
        "| TOTAL ENERGY -1.2",
        "| TOTAL ENERGY -1.2 eV |",
        ":: total energy  Eh ::",
        "total energy 1.2 Ehx",
        "* total energy :",
        "total E :",
    ],
)
def test_xtb_final_energy_requires_a_complete_record_with_a_known_unit(tail):
    text = "total energy -12.3 Eh\n" + tail
    assert extract_xtb_final_energy(text, method=None, capture_source_evidence=False) is None


@pytest.mark.parametrize("tail", ["", "-0.3", "0.2 Eh/angstrom", "0.2 Eh/a0bad"])
def test_xtb_truncated_or_mislabeled_gradient_is_not_in_atomic_units(tail):
    from molop.io.logic.xtb.output.parsers._xtb_output_extractors import (
        extract_xtb_final_gradient_norm,
        extract_xtb_optimization_status,
    )

    text = (
        "energy convergence 1e-5 eV\n"
        f"grad. convergence {tail}\ngradient norm : 0.1 Eh/α\ngradient norm : {tail}\n"
        f":: gradient norm 0.2 Eh/a0 ::\n| GRADIENT NORM {tail}"
    )
    assert extract_xtb_final_gradient_norm(text) is None
    status, gradient, threshold = extract_xtb_optimization_status(text, requested=True)
    assert status.energy_change_threshold is None
    assert gradient is None and threshold is None


@pytest.mark.parametrize("tail", ["1D999 sec", "-1 sec", "NaN sec", "1.2", "4 secX"])
@pytest.mark.parametrize("header", ["", "total:\n"])
def test_xtb_invalid_timing_is_independent_of_other_durations(header, tail):
    from molop.io.logic.xtb.output.parsers._xtb_output_extractors import extract_xtb_timings

    timings = extract_xtb_timings(
        "* wall-time: 0 d, 0 h, 0 min, 1 sec\n"
        f"{header}* wall-time: 0 d, 0 h, 1 min, {tail}\n"
        "* cpu-time: 0 d, 0 h, 1 min, 2D+00 sec"
    )
    assert timings["wall_time"] is None and timings["running_time"] is None
    assert timings["cpu_time"].m_as("second") == 62


def test_xtb_timing_unit_cannot_come_from_another_line():
    from molop.io.logic.xtb.output.parsers._xtb_output_extractors import extract_xtb_timings

    assert extract_xtb_timings("total:\n* wall-time: 0 d, 0 h, 0 min, 3\nsec")["wall_time"] is None


def test_xtb_truncated_thermochemistry_cannot_reuse_old_enthalpy():
    from molop.io.logic.xtb.output.parsers._xtb_output_extractors import (
        extract_xtb_thermal_information,
    )

    data = extract_xtb_thermal_information(
        "| TOTAL ENTHALPY -2 Eh |\n| TOTAL FREE ENERGY -2 Eh |\n"
        ":: zero point energy 0.01 Eh ::\n| TOTAL ENTHALPY 8 eV |\n| TOTAL FREE ENERGY"
    )
    assert data.H_T is None and data.G_T is None
    assert data.ZPVE.m_as("hartree / particle") == pytest.approx(0.01)


@pytest.mark.parametrize("filename", ["xtb_6_1_opt.out", "6-6-1.out", "6-6-1-hess.out"])
def test_xtb_electronic_temperature_on_file_and_frame(filename):
    parsed = XTBOutputFileParserDisk().parse(str(FIXTURE_DIR / filename))
    for model in (parsed, parsed[0]):
        assert model.electron_temperature.m_as("K") == 300
        if filename.startswith("6-6"):
            assert model.temperature.m_as("K") == pytest.approx(298.15)
        assert model.to_unitless_dump_with_unit_keys(include={"electron_temperature"}) == {
            "electron_temperature (kelvin)": 300
        }


def test_xtb_zero_kelvin_and_ionic_settings_do_not_override_the_reference():
    from molop.io.logic.xtb.output.parsers._xtb_output_extractors import extract_xtb_metadata

    metadata = extract_xtb_metadata(
        " Temperature 2.9815E2 K\n 0.00 VIB 1.00 0 0 0\n"
        " : electronic temp. 300.0 K :\n : electronic temp. 0.00D+00 K :\n"
        " | vertical delta SCC IP calculation |\n : electronic temp. 100.0 K :\n"
    )
    assert metadata["temperature"].m_as("K") == 0
    assert metadata["electron_temperature"].m_as("K") == 0


def test_xtb_convergence_limits_and_final_gradient_are_distinct():
    parsed = XTBOutputFileParserMemory().parse(
        (FIXTURE_DIR / "6-6-1.out").read_text(encoding="utf-8")
    )
    for model in (parsed, parsed[0]):
        status = model.geometry_optimization_status
        assert status.energy_change_threshold.m_as("hartree") == pytest.approx(5e-6)
        assert status.energy_change.m_as("hartree") == pytest.approx(2.993967e-6)
        assert model.gradient_norm_threshold.m_as("hartree/bohr") == pytest.approx(1e-3)
        assert model.gradient_norm.m_as("hartree/bohr") == pytest.approx(0.0002450)
        assert model.final_gradient_norm.m_as("hartree/bohr") == pytest.approx(0.000245791981)


@pytest.mark.parametrize("structure_only", [False, True])
def test_xtb_uses_modern_setup_when_the_call_has_no_electronic_state(structure_only):
    text = (FIXTURE_DIR / "water_raman_ptb_6_7_1.out").read_text(encoding="utf-8")
    prefix = text[: text.index(":: total charge")]
    # Both state settings can come from external files rather than CLI flags.
    prefix = prefix.replace("net charge                          0", "net charge  -1")
    prefix = prefix.replace("unpaired electrons                  0", "unpaired electrons  1")
    parsed = XTBOutputFileParserMemory(only_extract_structure=structure_only).parse(prefix)
    for obj in (parsed, parsed[0]):
        assert (obj.charge, obj.multiplicity) == (-1, 2)
        assert obj.task_requests[1].properties == ["raman"]
        assert obj.task_requests[1].source_keywords == ["--ohess", "--raman"]


def test_xtb_task_keywords_keep_inline_values_and_empty_setup_fields_stay_empty():
    from molop.io.logic.xtb.output.parsers._xtb_output_extractors import extract_xtb_metadata

    source = (
        "program call : xtb file.xyz --opt=Tight --ohess=normal --chrg=-1 --uhf=2\n"
        "coordinate file : \n omp threads : 2\n"
    )
    data = extract_xtb_metadata(source)
    assert data["input_file_name"] == ""
    assert (data["charge"], data["multiplicity"]) == (-1, 3)
    opt, freq = data["task_requests"]
    assert opt.source_keywords == ["--opt=Tight", "--ohess=normal"]
    assert freq.source_keywords == ["--ohess=normal"]
    data = extract_xtb_metadata("program call :\ncoordinate file : --charge 2\n")
    assert data["keywords"] == "" and data["charge"] == 0
    assert extract_xtb_metadata(":: total charge 1.000000000137 e ::\n")["charge"] == 1
    assert extract_xtb_metadata("spin : 2.0D+0\n")["multiplicity"] == 3


@pytest.mark.parametrize(
    "line",
    [
        "program call : xtb a.xyz -c 0.8",
        "program call : xtb a.xyz --uhf=-1",
        "program call : xtb a.xyz -u 1.4",
        "program call : xtb a.xyz --charge",
        "charge : 1.001",
        "spin : -1",
        "spin : 2.0D-",
        ": unpaired electrons **** :",
        ": net charge 1.0D999 :",
        ":: total charge 0.45 e ::",
    ],
)
def test_xtb_invalid_state_is_not_silently_rounded_or_clamped(line):
    from molop.io.logic.xtb.output.parsers._xtb_output_extractors import extract_xtb_metadata

    with pytest.raises(ValueError, match="xTB (charge|unpaired)"):
        extract_xtb_metadata(line + "\n")


def test_xtb_vertical_ion_gradient_belongs_to_corresponding_state():
    parsed = XTBOutputFileParserMemory().parse(
        (FIXTURE_DIR / "dsgdb9nsd_123127-1-vipea.out").read_text(encoding="utf-8")
    )
    assert parsed[0].geometry_optimization_status is None
    assert parsed[0].gradient_norm is None
    assert parsed.final_gradient_norm.m_as("hartree/bohr") == pytest.approx(0.627005040516)
    assert parsed[0].final_gradient_norm == parsed.final_gradient_norm
    ion = parsed[0].vertical_states["ea"]
    assert ion.final_gradient_norm.m_as("hartree/bohr") == pytest.approx(0.658119102360)


@pytest.mark.parametrize("bad", ["1D999", "2.0D-", "3.4bad", "*****"])
def test_xtb_invalid_final_scalars_do_not_supply_prefixes_or_stale_values(bad):
    from molop.io.logic.xtb.output.parsers._xtb_output_extractors import (
        extract_xtb_metadata,
        extract_xtb_optimization_status,
        extract_xtb_thermal_information,
    )

    def rows(value):
        return (
            f" T(el) : {value}\n {value} VIB 1.00 0 0 0\n"
            f" delta SCC IP (eV): {value}\n delta SCC EA (eV): {value}\n"
            f" Global electrophilicity index (eV): {value}\n"
            f" :: zero point energy {value} Eh ::\n | TOTAL ENTHALPY {value} Eh |\n"
            f" | TOTAL FREE ENERGY {value} Eh |\n molecular mass/u : {value}\n"
            f" : scaling factor {value} :\n : rotor cutoff {value} cm⁻¹ :\n"
            f" : imag. cutoff {value} cm⁻¹ :\n"
            f" energy convergence {value} Eh\n grad. convergence {value} Eh/α\n"
            f" gradient norm : {value} Eh/α\n * total energy : -1 Eh change {value} Eh\n"
        )

    source = "geometry optimization\n" + rows("0.5") + rows(bad)
    assert extract_xtb_single_point_properties(source) is None
    assert extract_xtb_thermal_information(source) is None
    thermal = extract_xtb_thermal_information(source + " TOT  2372.6344 1.00 45.0357 188.4294\n")
    assert thermal.C_V.m_as("cal/mol/K") == 1
    assert thermal.molecular_mass is thermal.frequency_scale_factor is None
    assert thermal.rotor_reference_frequency is thermal.imaginary_frequency_cutoff is None
    metadata = extract_xtb_metadata(source)
    assert "electron_temperature" not in metadata and "temperature" not in metadata
    opt, gradient, threshold = extract_xtb_optimization_status(source)
    assert opt.energy_change is None and opt.energy_change_threshold is None
    assert gradient is None and threshold is None


@pytest.mark.parametrize("bad", ["1D999", "2.0D-", "3.4bad", "*****", ""])
def test_xtb_vector_properties_do_not_reuse_values_from_an_earlier_table(bad):
    constants = "rotational constants/cm⁻¹ : "
    assert extract_xtb_rotation_constants(f"{constants}1 2 3\n{constants}4 5 {bad}\n") is None
    header = "molecular dipole:\n   x y z tot (Debye)\n"
    valid = header + " full: 1.00D+00 0 0 2.542\n"
    density = " dipole moment from electron density (au)\n X Y Z\n"
    assert extract_xtb_dipole(valid + header + f" full: -1 {bad} 0 2.542\n") is None
    assert extract_xtb_dipole(valid + density + f" -1 0 {bad} total (Debye): 2.542\n") is None


def test_xtb_clipped_quadrupole_cannot_be_treated_as_a_dipole():
    valid = "molecular dipole:\n   x y z tot (Debye)\n full: 1.00D+00 0 0 2.542\n"
    quad = "molecular quadrupole (traceless):\n xx xy yy xz yz zz\n full: 10 20 30\n"
    assert extract_xtb_dipole(quad) is None
    np.testing.assert_allclose(
        extract_xtb_dipole(valid + quad).dipole.m_as("elementary_charge * bohr"), [1, 0, 0]
    )


@pytest.mark.parametrize("missing", ["*****", "1.0D-", "4.3bad", "1.5D+400"])
def test_xtb_thermal_overflow_cannot_shift_entropy_into_heat_capacity(missing):
    from molop.io.logic.xtb.output.parsers._xtb_output_extractors import (
        extract_xtb_thermal_information,
    )

    thermal = extract_xtb_thermal_information(
        f" TOT  2372.6344 {missing} 45.0357 188.4294\n | TOTAL ENTHALPY -5.046616253885 Eh |\n"
    )
    assert thermal.H_T.m_as("hartree/particle") == pytest.approx(-5.046616253885)
    assert thermal.C_V is None
    assert thermal.S.m_as("cal/mol/K") == pytest.approx(45.0357)
