from pathlib import Path
from typing import Any, cast

import numpy as np
import pytest
from pydantic import ValidationError

from molop.io import AutoParser
from molop.io.logic.gaussian.input.frame_models.GJFFileFrame import (
    GJFAtomSpecification,
    GJFFileFrameMemory,
    GJFLink0Commands,
    GJFRouteSection,
)
from molop.io.logic.gaussian.input.parsers.GJFFileParser import (
    GJFFileParserDisk,
    GJFFileParserMemory,
)


_G16GJF_FIXTURE_DIR = Path(__file__).resolve().parent / "test_files" / "g16gjf"


def _parse_first_frame(fixture_name: str):
    fixture_path = _G16GJF_FIXTURE_DIR / fixture_name
    batch = AutoParser(str(fixture_path))
    assert len(batch) > 0
    file_model = batch[0]
    assert len(file_model) > 0
    return cast(Any, file_model[0])


def test_gjf_mixed_units_follow_route_when_reading_and_writing() -> None:
    source = (
        "#p hf/sto-3g\nUnits = (AU, Rad)\n\nWater\n\n0 1\n"
        "O\nH 1 length\nH 1 length 2 bend\n\nlength 2.0D+00\nbend 1.5707963267948966\n\n"
    )
    frame = GJFFileParserMemory().parse(source)[-1]
    coords = frame.coords.m_as("angstrom")
    assert np.linalg.norm(coords[1] - coords[0]) == pytest.approx(1.05835442)
    assert np.dot(coords[1] - coords[0], coords[2] - coords[0]) == pytest.approx(0, abs=1e-10)
    rendered = frame.format_transform("gjf")
    assert "2.000000" in rendered and "1.570796" in rendered
    angstrom = frame.format_transform("gjf", route_section="#p hf/sto-3g")
    assert "1.058354" in angstrom and "90.000000" in angstrom
    np.testing.assert_allclose(
        GJFFileParserMemory().parse(angstrom)[-1].coords.m, coords, atol=1e-6
    )


def test_gjf_cartesian_units_freeze_codes_and_exponents() -> None:
    source = "#p hf/sto-3g Units=AU\n\nH2\n\n0 1\nH -1 .0 0 0\nH 0 1D-3 0 2\n\n"
    frame = GJFFileParserMemory().parse(source)[-1]
    assert frame.coords[1, 2].m_as("angstrom") == pytest.approx(1.05835442)
    assert frame.coords[1, 0].m_as("bohr") == pytest.approx(0.001)
    rendered = frame.format_transform("gjf")
    assert "H -1" in rendered and "H 0" in rendered and "2.000000" in rendered
    with pytest.raises(ValueError, match="frozen"):
        frame.format_transform("gjf", coords_type="internal")


def test_gjf_interleaved_fragments_preserve_global_atom_references() -> None:
    source = (
        "#p hf/sto-3g\n\nInterleaved\n\n0 1 0 1 0 1\n"
        "C(Fragment=1)\nO(Fragment=2) 1 1.2\nN(Fragment=1) 2 1.4 1 90\n\nB 2 3 F\n\n"
    )
    frame = GJFFileParserMemory().parse(source)[-1]
    rendered = frame.format_transform("gjf", coords_type="cartesian")
    assert "B 2 3 F" in rendered
    for model in (frame, GJFFileParserMemory().parse(rendered)[-1]):
        assert model.atoms == [6, 8, 7]
        assert np.linalg.norm(model.coords.m[1] - model.coords.m[0]) == pytest.approx(1.2)
        assert np.linalg.norm(model.coords.m[2] - model.coords.m[1]) == pytest.approx(1.4)


def test_gjf_unresolved_dihedral_is_not_silently_zeroed() -> None:
    source = (
        "#p hf/sto-3g\n\nUndefined\n\n0 1\nC\nC 1 1.5\nC 2 1.5 1 110\nH 3 1.1 2 110 1 missing\n\n"
    )
    with pytest.raises(ValueError, match="missing"):
        GJFFileParserMemory().parse(source)


def test_gjf_rdkit_uses_whole_geometry_for_interleaved_fragment_references() -> None:
    source = (
        "#p hf/sto-3g\n\nWater and helium\n\n0 1 0 1 0 1\n"
        "O(Fragment=1)\nHe(Fragment=2) 1 3.0\nH(Fragment=1) 1 0.96 2 90\n"
        "H(Fragment=1) 1 .96 3 104.5 2 90\n\n"
    )
    frame = GJFFileParserMemory().parse(source)[-1]
    mol = frame.molecule_specifications.rdmol
    assert [atom.GetAtomicNum() for atom in mol.GetAtoms()] == [8, 2, 1, 1]
    xyz = mol.GetConformer().GetPositions()
    assert np.linalg.norm(xyz[1] - xyz[0]) == pytest.approx(3)
    np.testing.assert_allclose(xyz, frame.coords.m, atol=1e-8)


def test_gjf_linear_molecule_does_not_generate_invalid_zmatrix() -> None:
    source = "#p hf/sto-3g\n\nCO2\n\n0 1\nO 0 0 0\nC 1 0 0\nO 2 0 0\n\n"
    frame = GJFFileParserMemory().parse(source)[-1]
    with pytest.raises(ValueError, match="collinear"):
        frame.format_transform("gjf", coords_type="internal")


def test_gjf_cartesian_internal_conversion_preserves_signed_torsion_and_first_atom() -> None:
    source = "# hf/sto-3g\n\ngeometry\n\n0 1\nC 0 0 0\nC 1 0 0\nC 1 1 0\nC 0 1 -1\n\n"
    frame = GJFFileParserMemory().parse(source)[-1]
    zmat = GJFFileParserMemory().parse(frame.format_transform("gjf", coords_type="internal"))[-1]
    specs = zmat.molecule_specifications.molecule_fragments[0].atom_specifications
    assert specs[0].coords_part == ""
    assert specs[3].internal_coords[-1].m_as("degree") == pytest.approx(-45)
    cart = GJFFileParserMemory().parse(zmat.format_transform("gjf", coords_type="cartesian"))[-1]
    assert all(
        atom.is_cartesian_coords()
        for atom in cart.molecule_specifications.molecule_fragments[0].atom_specifications
    )
    np.testing.assert_allclose(cart.coords.m, frame.coords.m, atol=1e-6)


def test_multifragment_conversion_preserves_separation_and_fragment_tags() -> None:
    frame = _parse_first_frame("spec_fragments_valid.gjf")
    for mode in ("internal", "cartesian"):
        frame = GJFFileParserMemory().parse(frame.format_transform("gjf", coords_type=mode))[-1]
        assert frame.atoms == [11, 17]
        assert np.linalg.norm(frame.coords.m[1] - frame.coords.m[0]) == pytest.approx(2.3)
        fragments = frame.molecule_specifications.molecule_fragments
        assert [frag.atom_specifications[0].get_fragment_id() for frag in fragments] == [1, 2]


def test_gjf_ghost_centers_stay_in_input_but_not_in_real_atom_arrays() -> None:
    source = "# hf/sto-3g\n\nghost\n\n0 1\nHe 0 0 0\nHe-Bq 1 0 0\n\n"
    frame = GJFFileParserMemory().parse(source)[-1]
    assert frame.atoms == [2]
    assert frame.coords.shape == (1, 3)
    assert "He-Bq" in frame.format_transform("gjf")


@pytest.mark.parametrize(
    ("rows", "atoms"),
    [
        ("CL12 0 0 0\nX1 1 0 0\nBq 0 1 0\ncl 0 0 2", [17, 17]),
        ("6 0 0 0\n1 0 0 1", [6, 1]),
        ("X\n6 1 1.5\nBq 2 1 1 90", [6]),
        ("X 0 0 0\nHe-Bq 1 1 1", []),
    ],
)
def test_gjf_label_projection_keeps_dummy_and_ghost_sites_in_input_only(rows, atoms):
    parser = GJFFileParserMemory()
    original = parser.parse(f"# hf\n\ntest\n\n0 1\n{rows}\n\n")[0]
    rendered = original.format_transform("gjf")
    for row in rows.splitlines():
        assert row.split()[0] in rendered
    restored = parser.parse(rendered)[0]
    assert original.atoms == restored.atoms == atoms
    assert original.coords.shape == restored.coords.shape == (len(atoms), 3)
    np.testing.assert_allclose(original.coords.m, restored.coords.m)


def test_gjf_signed_assignments_and_solvent_options_are_separate():
    source = (
        "# hf scrf=read\n\ntest\n\n0 1\nO\nH 1 r\nH 1 r 2 -a\n\n"
        "r = +0.956123456789\na=-120\n\nEps=78.3\n\n"
    )
    parser = GJFFileParserMemory()
    frame = parser.parse(source)[0]
    assert frame.additional_sections.strip() == "Eps=78.3"
    assert frame.coords[2, 0].m_as("angstrom") == pytest.approx(-0.956123456789 / 2)
    restored = parser.parse(frame.format_transform("gjf"))[0]
    np.testing.assert_allclose(restored.coords.m, frame.coords.m, rtol=0, atol=1e-12)
    assert restored.additional_sections.strip() == "Eps=78.3"
    with pytest.raises(ValueError, match="Duplicate"):
        parser.parse(source.replace("a=-120", "a=-110\na=-120"))


@pytest.mark.parametrize("row", ["0 0 0 0", "119 0 0 0", "Xx 0 0 0", "C invalid 0 0 1"])
def test_gjf_invalid_centers_and_unresolved_freeze_columns_raise_value_error(row):
    with pytest.raises(ValueError):
        GJFFileParserMemory().parse(f"# hf\n\ntest\n\n0 1\n{row}\n\n")


def test_zmat_labeled_variable_blocks_are_applied_to_atom_lines() -> None:
    frame = _parse_first_frame("spec_zmat_variables_labeled.gjf")
    atom_specs = frame.molecule_specifications.molecule_fragments[0].atom_specifications
    assert len(atom_specs) == 3
    assert "r1" not in atom_specs[1].coords_part
    assert "r2" not in atom_specs[2].coords_part
    assert "a1" not in atom_specs[2].coords_part
    assert "0.9600" in atom_specs[1].coords_part
    assert "0.9700" in atom_specs[2].coords_part
    assert "104.5000" in atom_specs[2].coords_part


def test_zmat_unlabeled_variable_blocks_are_applied_by_position() -> None:
    frame = _parse_first_frame("spec_zmat_variables_unlabeled.gjf")
    atom_specs = frame.molecule_specifications.molecule_fragments[0].atom_specifications
    assert len(atom_specs) == 3
    assert "r1" not in atom_specs[1].coords_part
    assert "r2" not in atom_specs[2].coords_part
    assert "a1" not in atom_specs[2].coords_part
    assert "0.9600" in atom_specs[1].coords_part
    assert "0.9700" in atom_specs[2].coords_part
    assert "104.5000" in atom_specs[2].coords_part


def test_zmat_generated_cartesian_geometry_matches_input_variables() -> None:
    frame = _parse_first_frame("spec_zmat_variables_labeled.gjf")
    coords = frame.molecule_specifications.coords().magnitude
    assert coords.shape == (3, 3)

    oh1 = np.linalg.norm(coords[1] - coords[0])
    oh2 = np.linalg.norm(coords[2] - coords[0])
    assert abs(oh1 - 0.96) < 1e-3
    assert abs(oh2 - 0.97) < 1e-3

    v1 = coords[1] - coords[0]
    v2 = coords[2] - coords[0]
    cosang = float(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2)))
    angle = float(np.degrees(np.arccos(np.clip(cosang, -1.0, 1.0))))
    assert abs(angle - 104.5) < 1e-2


def test_modredundant_additional_section_detected_as_typed_section() -> None:
    frame = _parse_first_frame("spec_modredundant_basic.gjf")
    assert frame.parsed_additional_sections
    first_section = frame.parsed_additional_sections[0]
    assert first_section.section_type == "modredundant"
    assert len(first_section.lines) == 2


def test_gic_additional_section_detected_as_typed_section() -> None:
    frame = _parse_first_frame("spec_gic_basic.gjf")
    assert frame.parsed_additional_sections
    first_section = frame.parsed_additional_sections[0]
    assert first_section.section_type == "gic"
    assert len(first_section.lines) == 3


def test_gic_lines_are_structurally_parsed() -> None:
    frame = _parse_first_frame("spec_gic_structured.gjf")
    first_section = frame.parsed_additional_sections[0]
    assert first_section.section_type == "gic"
    assert len(first_section.lines) == 4

    line0 = first_section.lines[0]
    assert line0.label == "rOH"
    assert line0.label_options == ["active", "min=0.8", "max=1.2"]
    assert [opt.key for opt in line0.parsed_label_options] == ["active", "min", "max"]
    assert line0.parsed_label_options[0].is_flag is True
    assert line0.parsed_label_options[1].value == "0.8"
    assert line0.parsed_label_options[2].value == "1.2"
    assert line0.expression_kind == "function"
    assert line0.function_name == "R"
    assert line0.function_args == ["1", "2"]

    line2 = first_section.lines[2]
    assert line2.label == "combo"
    assert line2.function_name == "DotDiff"
    assert line2.function_args == ["R(1,2)", "R(1,3)"]

    line3 = first_section.lines[3]
    assert line3.is_standalone_option is True
    assert line3.expression_kind == "standalone"
    assert line3.standalone_keyword == "Atom"
    assert line3.standalone_args == ["2", "Freeze"]
    assert line3.standalone_target == "2"
    assert line3.standalone_action == "freeze"
    assert line3.normalized_state == "frozen"


def test_render_prefers_structured_additional_sections() -> None:
    frame = _parse_first_frame("spec_gic_structured.gjf")
    frame.additional_sections = ""
    rendered = frame._render()
    assert "rOH(active, min=0.8, max=1.2)=R(1, 2)" in rendered
    assert "aHOH=A(2, 1, 3)" in rendered
    assert "combo=DotDiff(R(1,2), R(1,3))" in rendered
    assert "Atom 2 Freeze" in rendered


def test_model_keeps_raw_additional_sections_without_model_side_parsing() -> None:
    frame = GJFFileFrameMemory.model_validate({"additional_sections": "B 1 2 F\n"})

    assert frame.additional_sections == "B 1 2 F\n"
    assert frame.parsed_additional_sections == []
    assert frame.additional_section_diagnostics == []
    assert "B 1 2 F" in frame._render()


def test_model_does_not_derive_gjf_sections_from_legacy_raw_fields() -> None:
    frame = GJFFileFrameMemory.model_validate(
        {
            "resources_raw": "%nprocshared=4\n",
            "keywords": "#p hf/sto-3g sp",
            "atoms": [1],
            "coords": [[0.0, 0.0, 0.0]],
        }
    )

    assert frame.link0_commands.link0_keywords == []
    assert frame.route_section.route == ""
    assert frame.route_section.semantic_route.raw_route == ""
    assert frame.molecule_specifications.total_charge == 0
    assert frame.molecule_specifications.atomic_numbers() == [1]


def test_model_rejects_raw_gjf_section_strings_without_parser_payload() -> None:
    with pytest.raises(ValidationError):
        GJFFileFrameMemory.model_validate(
            {
                "link0_commands": "%nprocshared=4\n",
                "route_section": "#p hf/sto-3g sp",
                "title_card": "hydrogen",
                "molecule_specifications": "0 1\nH 0.0 0.0 0.0",
            }
        )


def test_render_accepts_structured_override_inputs() -> None:
    frame = _parse_first_frame("spec_gic_structured.gjf")
    rendered = frame._render(
        molecule_specifications=frame.molecule_specifications,
        parsed_additional_sections=frame.parsed_additional_sections,
    )
    assert "rOH(active, min=0.8, max=1.2)=R(1, 2)" in rendered
    assert "Atom 2 Freeze" in rendered


def test_render_time_chk_overrides_do_not_mutate_link0_models() -> None:
    frame = _parse_first_frame("spec_gic_structured.gjf")
    original_link0 = frame.link0_commands.model_copy(deep=True)
    override_link0 = GJFLink0Commands.from_dict({"mem": "1GB"})
    original_override = override_link0.model_copy(deep=True)

    rendered = frame._render(chk=True, old_chk="previous.chk")
    override_rendered = frame._render(link0_commands=override_link0, chk="override.chk")

    assert "%chk=" in rendered
    assert "%oldchk=previous.chk" in rendered
    assert "%chk=override.chk" in override_rendered
    assert frame.link0_commands == original_link0
    assert override_link0 == original_override


def test_render_default_title_does_not_mutate_title_card() -> None:
    frame = GJFFileFrameMemory.model_validate(
        {
            "route_section": GJFRouteSection.from_str("#p hf/sto-3g sp"),
            "atoms": [1],
            "coords": [[0.0, 0.0, 0.0]],
        }
    )

    rendered = frame._render()

    assert "\ntitle\n\n" in rendered
    assert frame.title_card.title_card == ""


def test_zmat_trailing_marker_0_1_is_preserved_and_rendered_without_units() -> None:
    frame = _parse_first_frame("spec_zmat_alt_marker.gjf")
    atom_specs = frame.molecule_specifications.molecule_fragments[0].atom_specifications
    assert atom_specs[2].coords_part.endswith(" 0")
    assert atom_specs[3].coords_part.endswith(" 1")

    rendered = frame._render()
    assert "angstrom" not in rendered
    assert "degree" not in rendered
    assert "104.500000    0" in rendered
    assert "120.000000    1" in rendered


def test_zmat_trailing_marker_1_uses_second_angle_geometry_semantics() -> None:
    frame = _parse_first_frame("spec_zmat_alt_marker.gjf")
    coords = frame.molecule_specifications.coords().magnitude

    bond = np.linalg.norm(coords[3] - coords[0])
    assert abs(bond - 1.5) < 1e-3

    v_ref1 = coords[1] - coords[0]
    v_ref2 = coords[2] - coords[0]
    v_new = coords[3] - coords[0]

    angle1 = float(
        np.degrees(
            np.arccos(
                np.clip(
                    np.dot(v_new, v_ref1) / (np.linalg.norm(v_new) * np.linalg.norm(v_ref1)),
                    -1.0,
                    1.0,
                )
            )
        )
    )
    angle2 = float(
        np.degrees(
            np.arccos(
                np.clip(
                    np.dot(v_new, v_ref2) / (np.linalg.norm(v_new) * np.linalg.norm(v_ref2)),
                    -1.0,
                    1.0,
                )
            )
        )
    )

    assert abs(angle1 - 110.0) < 1e-2
    assert abs(angle2 - 120.0) < 1e-2


def test_free_format_delimiters_are_parsed_and_rendered_canonically() -> None:
    frame = _parse_first_frame("spec_free_format_delimiters.gjf")
    atom_specs = frame.molecule_specifications.molecule_fragments[0].atom_specifications
    assert len(atom_specs) == 3
    assert "0.9600" in atom_specs[1].coords_part
    assert "0.9700" in atom_specs[2].coords_part
    assert "104.5000" in atom_specs[2].coords_part

    molecule_render = frame.molecule_specifications._render()
    assert "," not in molecule_render
    assert "\t" not in molecule_render
    assert "/" not in molecule_render


def test_integer_cartesian_coordinates_are_not_misparsed_as_zmatrix() -> None:
    frame = _parse_first_frame("spec_integer_cartesian_coords.gjf")
    atom_specs = frame.molecule_specifications.molecule_fragments[0].atom_specifications
    assert atom_specs[0].coords_part == "0 0 0"
    assert atom_specs[0].is_cartesian_coords() is True
    assert atom_specs[0].is_internal_coords() is False

    rendered = frame._render()
    assert "H            0.000000       0.000000       0.000000" in rendered


@pytest.mark.parametrize(
    ("element_label", "symbol"),
    [
        ("C1", "C"),
        ("Cl12", "Cl"),
        ("O", "O"),
        ("H2O", "H"),
    ],
)
def test_gjf_atom_specification_projects_gaussian_element_labels(
    element_label: str, symbol: str
) -> None:
    atom_spec = GJFAtomSpecification(element_label=element_label, coords_part="0.0 0.0 0.0")

    assert atom_spec.symbol == symbol


def test_gjf_frame_builds_molecule_specifications_from_structured_payload() -> None:
    frame = GJFFileFrameMemory.model_validate(
        {
            "atoms": [8, 1, 1],
            "coords": [[0.0, 0.0, 0.0], [0.0, 0.0, 0.9], [0.8, 0.0, 0.0]],
            "charge": -1,
            "multiplicity": 2,
            "route_section": GJFRouteSection.from_str("#p hf/sto-3g sp"),
        }
    )

    molecule = frame.molecule_specifications
    assert molecule.total_charge == -1
    assert molecule.spin_multiplicity == 2
    assert molecule.atomic_numbers() == [8, 1, 1]
    assert molecule.molecule_fragments[0].atom_specifications[0].coords_part == (
        "0.000000 0.000000 0.000000"
    )


def test_mixed_gic_and_modredundant_section_falls_back_to_unknown_with_diagnostic() -> None:
    frame = _parse_first_frame("spec_mixed_gic_modredundant_invalid.gjf")
    assert frame.parsed_additional_sections
    first_section = frame.parsed_additional_sections[0]
    assert first_section.section_type == "unknown"
    assert frame.additional_section_diagnostics
    assert any(
        diagnostic.section_type == "mixed-additional-section"
        and "mixes GIC and ModRedundant" in diagnostic.message
        for diagnostic in frame.additional_section_diagnostics
    )


def test_nbo_additional_section_detected_as_typed_section() -> None:
    frame = _parse_first_frame("spec_pop_nbo_section.gjf")
    assert frame.route_section.semantic_route.pop_options.nbo_read is True
    assert frame.route_section.semantic_route.pop_options.hirshfeld is True
    assert frame.route_section.semantic_route.pop_options.orbitals == 3
    assert frame.parsed_additional_sections
    first_section = frame.parsed_additional_sections[0]
    assert first_section.section_type == "nbo"
    assert first_section.header == "$NBO"
    assert first_section.commands == ["FILE=water", "PRINT=3"]
    assert first_section.footer == "$END"
    rendered = frame._render()
    assert "$NBO" in rendered
    assert "FILE=water" in rendered
    assert "$END" in rendered


def test_multifragment_assignments_match_declared_pairs() -> None:
    frame = _parse_first_frame("spec_fragments_valid.gjf")
    assert frame.coords.shape == (2, 3)
    assert len(frame.molecule_specifications.molecule_fragments) == 2
    assert [frag.fragment_id for frag in frame.molecule_specifications.molecule_fragments] == [0, 1]
    assert [
        len(frag.atom_specifications) for frag in frame.molecule_specifications.molecule_fragments
    ] == [1, 1]


@pytest.mark.parametrize(
    ("fixture_name", "message"),
    [
        (
            "spec_fragments_invalid_missing_assignment.gjf",
            "require every atom to declare Fragment=n",
        ),
        (
            "spec_fragments_invalid_gap.gjf",
            "Fragment assignments must be contiguous",
        ),
    ],
)
def test_multifragment_invalid_assignments_raise_clear_errors(
    fixture_name: str, message: str
) -> None:
    fixture_path = _G16GJF_FIXTURE_DIR / fixture_name
    with pytest.raises(ValueError, match=message):
        GJFFileParserDisk().parse(str(fixture_path))


@pytest.mark.parametrize(
    ("fixture_name", "message"),
    [
        ("spec_zmat_invalid_bond_length.gjf", "bond length must be positive"),
        ("spec_zmat_invalid_angle.gjf", "bond angle must be between 0 and 180 degrees"),
        (
            "spec_zmat_invalid_alt_second_angle.gjf",
            "Alternate Z-matrix second angle must be between 0 and 180 degrees",
        ),
        (
            "spec_zmat_invalid_forward_reference.gjf",
            "must refer to a previously defined atom",
        ),
        (
            "spec_zmat_invalid_duplicate_reference.gjf",
            "distance and angle references on atom 3 must be different",
        ),
    ],
)
def test_invalid_zmatrix_domains_raise_clear_errors(fixture_name: str, message: str) -> None:
    fixture_path = _G16GJF_FIXTURE_DIR / fixture_name
    with pytest.raises(ValueError, match=message):
        GJFFileParserDisk().parse(str(fixture_path))


def test_gjf_edit_common_geometry_preserves_charge_freeze_and_route_units():
    source = "#p hf/sto-3g Units=AU\n\nhydrogen\n\n0 1\nH -1 0 0 0\nH 0 0 0 1.4\n\n"
    model = GJFFileParserMemory().parse(source, total_charge=1, total_multiplicity=2)
    frame = model[0]
    frame.coords.m[1, 2] = 0.98
    for target in (frame, model):
        rendered = target.format_transform("gjf")
        copy = GJFFileParserMemory().parse(rendered)[0]
        assert (copy.charge, copy.multiplicity) == (1, 2)
        assert copy.coords.m[1, 2] == pytest.approx(0.98, abs=1e-6)
        assert "H -1" in rendered
    assert frame.molecule_specifications.total_charge == 0
    assert frame.molecule_specifications.coords()[1, 2].m_as("bohr") == pytest.approx(1.4)
    override = frame.format_transform("gjf", molecule_specifications="0 1\nHe 0 0 0")
    assert GJFFileParserMemory().parse(override)[0].atoms == [2]


def test_gjf_structured_edits_and_frame_selection_are_independent():
    job = "#p hf/sto-3g\n\nhydrogen\n\n0 1\nH 0 0 0\nH 0 0 0.74\n\n"
    model = GJFFileParserMemory().parse(job + "--Link1--\n" + job)
    model[0].atoms[1] = 8
    model[1].molecule_specifications.molecule_fragments[0].atom_specifications[
        1
    ].coords_part = "0 0 0.96"
    copy = GJFFileParserMemory().parse(model.format_transform("gjf", frame=1))[0]
    assert copy.coords.m[1, 2] == pytest.approx(0.96)
    with pytest.raises(ValueError, match="atom identities"):
        model.format_transform("gjf", frame=0)


@pytest.mark.parametrize(
    "name",
    ["g16fchk/ethanol.fchk", "g16log/000000000000_000016928457_00_conf_01_ts.107c60f3cfcb.log"],
)
def test_result_to_gjf_preserves_geometry_even_when_route_read_checkpoint(name):
    model = AutoParser(_G16GJF_FIXTURE_DIR.parent / name, only_last_frame=True, n_jobs=1)[0]
    original = model[-1]
    assert "allcheck" in original.keywords.lower()
    rendered = model.format_transform("gjf")
    assert "allcheck" not in rendered.lower()
    if "printinputorient" in original.keywords.lower():
        assert "printinputorient" in rendered.lower()
    copy = GJFFileParserMemory().parse(rendered)[0]
    assert copy.atoms == original.atoms
    np.testing.assert_allclose(copy.coords.m, original.coords.m, atol=1e-6)
    explicit = original.format_transform("gjf", route_section="#p hf/sto-3g geom=allcheck")
    assert "geom=allcheck" in explicit.lower()
    assert not GJFFileParserMemory().parse(explicit)[0].atoms


def test_gaussian_large_coordinate_fields_are_always_separated():
    parser = GJFFileParserMemory()
    frame = parser.parse("# hf\n\nlarge\n\n0 1\nC 123456789 -123456789 987654321\n\n")[0]
    rendered = frame.format_transform("gjf")
    np.testing.assert_array_equal(parser.parse(rendered)[0].coords.m, frame.coords.m)


@pytest.mark.parametrize(
    ("rows", "message"),
    [
        ("C\nH", "coordinate fields on atom 2"),
        ("C\nH 1 1\nH 1 1", "Incomplete Z-matrix references on atom 3"),
        ("C\nH 1 1\nH 1 1 2 90\nH 1 1 2 15 3 170 1", "Incompatible Z-matrix angles on atom 4"),
        (
            "C\nH 1 1\nH 1 1 2 90\nH 1 1 2 90 3 60\nH 1 1 2 90 3 60 4 30",
            "coordinate fields on atom 5",
        ),
    ],
)
def test_invalid_zmatrix_cannot_fabricate_a_geometry(rows, message):
    with pytest.raises(ValueError, match=message):
        GJFFileParserMemory().parse(f"# hf\n\ntest\n\n0 1\n{rows}\n\n")


@pytest.mark.parametrize("distance", [0, 0.0000001])
def test_gjf_conversion_cannot_write_a_zero_length_zmatrix_bond(distance):
    frame = GJFFileParserMemory().parse(f"# hf\n\ntest\n\n0 1\nH 0 0 0\nH 0 0 {distance}\n\n")[0]
    with pytest.raises(ValueError, match="Z-matrix bond"):
        frame.format_transform("gjf", coords_type="internal")
