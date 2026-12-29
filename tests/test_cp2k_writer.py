"""CP2K input controls, geometry edits and new Quickstep calculations."""

from __future__ import annotations

import pickle
from pathlib import Path

import numpy as np
import pytest

from molop import AutoFileParser, AutoTextParser
from molop.io.codec_exceptions import MissingExportData
from molop.io.logic.cp2k.input.locators import locate_jobs
from molop.unit import atom_ureg


DATA = Path(__file__).parent / "test_files" / "cp2kinp"
CALCULATION = {
    "method": "PBE",
    "basis_set": "DZVP-MOLOPT-SR-GTH",
    "potential": {"H": "GTH-PBE-q1", "O": "GTH-PBE-q6"},
}


def _deck(*, cell="ABC 5 6 7", poisson="", coordinates="left 0 0 0 mol\nright 1 0 0 mol"):
    return f"""&FORCE_EVAL
  METHOD Quickstep
  &DFT
    BASIS_SET_FILE_NAME BASIS_MOLOPT
    BASIS_SET_FILE_NAME "extra #2"
    POTENTIAL_FILE_NAME GTH_POTENTIALS
    {poisson}
    &XC
      &XC_FUNCTIONAL PBE
      &END
    &END
  &END
  &SUBSYS
    &CELL
      {cell}
    &END
    &COORD
      {coordinates}
    &END
    &KIND left
      ELEMENT H
      BASIS_SET ORB GTO A
      BASIS_SET AUX AUX1
      POTENTIAL GTH-PBE-q1
      MAGNETIZATION 1
    &END
    &KIND right
      ELEMENT H
      BASIS_SET B
      POTENTIAL GTH-PBE-q1
      MAGNETIZATION -1
    &END
  &END
&END
"""


@pytest.mark.parametrize("name", ["water", "scaled"])
def test_native_controls_survive_release_serialization_and_repeated_writes(name):
    frame = AutoFileParser(DATA / f"{name}.inp", release_file_content=True)[0]
    assert not frame.frame_content
    text = frame.format_transform("cp2kinp")
    assert text == frame.format_transform("cp2kinp")
    assert "EPS_SCF 1.0E-6" in text and "&FORCES ON" in text
    assert "ABC " not in text and "A 7 0 0" in text and "B 0 8 0" in text and "C 0 0 9" in text
    assert frame.topology_reconstruction_status is None and not frame.bonds
    restored = type(frame).model_validate(frame.model_dump(round_trip=True, exclude_defaults=True))
    assert restored.format_transform("cp2kinp") == text
    assert pickle.loads(pickle.dumps(frame)).format_transform("cp2kinp") == text
    check = AutoTextParser(text)[0]
    assert check.model_chemistry == frame.model_chemistry
    assert check.kind_labels == frame.kind_labels
    assert (check.project_name, check.run_type) == (frame.project_name, frame.run_type)
    np.testing.assert_allclose(check.coords.m, frame.coords.m)
    np.testing.assert_allclose(check.cell.m, frame.cell.m)


@pytest.mark.parametrize(
    ("filename", "file_format"),
    [("COORD_FILE_NAME", "COORD_FILE_FORMAT"), ("coord_file", "coordinate")],
)
def test_cp2k_restart_written_without_stale_xyz_file(filename, file_format):
    topology = (
        f"&TOPOLOGY\n{filename} start.xyz\n{file_format} xyz\nNUMBER_OF_ATOMS 2\n"
        "MULTIPLE_UNIT_CELL 1 1 1\nMOL_CHECK F\n&END TOPOLOGY"
    )
    source = _deck().replace("&COORD", f"{topology}\n&COORD")
    frame = AutoTextParser(source)[0]
    frame.coords.m[1, 0] = 0.8
    text = frame.format_transform("cp2kinp")
    assert "start.xyz" not in text and "COORD_FILE" not in text and "COORDINATE " not in text
    assert (
        "NUMBER_OF_ATOMS 2" in text and "MULTIPLE_UNIT_CELL 1 1 1" in text and "MOL_CHECK F" in text
    )
    assert text == frame.format_transform("cp2kinp")
    restored = AutoTextParser(text)[0]
    assert restored.kind_labels == frame.kind_labels
    assert restored.coordinate_suffixes == frame.coordinate_suffixes
    assert restored.model_chemistry == frame.model_chemistry
    np.testing.assert_allclose(restored.coords.m, [[0, 0, 0], [0.8, 0, 0]])
    np.testing.assert_allclose(restored.cell.m, frame.cell.m)


def test_multiple_evaluations_share_global_and_motion_even_when_selecting_last():
    header = '&GLOBAL\nPROJECT_NAME "hydrogen #1"\nRUN_TYPE GEO_OPT\n&END\n'
    motion = "&MOTION\n&GEO_OPT\nMAX_ITER 15\n&END\n&END\n"
    text = header + _deck() + _deck(cell="ABC 7 8 9") + motion
    source = AutoTextParser(text)
    source[-1].coords.m[0, 0] = 0.75
    together = source.format_transform("cp2kinp", frame=[1, 0])
    assert together.count("&GLOBAL") == together.count("&MOTION") == 1
    assert together.count("&FORCE_EVAL") == 2 and "MAX_ITER 15" in together
    other = AutoTextParser(together)
    assert other.project_name == "hydrogen #1" and other.run_type == "GEO_OPT"
    assert [f.cell.m[0, 0] for f in other] == [7, 5]
    assert [f.coords.m[0, 0] for f in other] == [0.75, 0]
    parts = source.format_transform("cp2kinp", frame="all", embed_in_one_file=False)
    assert [AutoTextParser(part)[0].cell.m[0, 0] for part in parts] == [5, 7]
    assert all("MAX_ITER 15" in part and "hydrogen #1" in part for part in parts)
    assert source.format_transform("cp2kinp") == parts[-1]
    last = AutoTextParser(text, only_last_frame=True).format_transform("cp2kinp")
    assert "MAX_ITER 15" in last and AutoTextParser(last).project_name == "hydrogen #1"
    source[-1].project_name = "other"
    with pytest.raises(ValueError, match="shared sections"):
        source.format_transform("cp2kinp", frame="all")


def test_scaled_coordinate_edits_use_the_unreplicated_cell_and_preserve_tags():
    frame = AutoTextParser(
        _deck(
            cell="ABC [nm] 0.5 0.6 0.7\nMULTIPLE_UNIT_CELL 2 1 1\nPERIODIC XZ",
            coordinates='UNIT bohr\nSCALED T\n"left 1/2 0 0 mol"\nright -0.2 0.25 0.1 mol',
        )
    )[0]
    frame.coords.m[1] = [-1, 2, 3]
    new_cell = np.array([[10.0, 0, 0], [2.0, 8.0, 0], [0, -1, 12]])
    rendered = frame.format_transform("cp2kinp", cell=new_cell * atom_ureg.angstrom)
    assert "MULTIPLE_UNIT_CELL 2 1 1" in rendered and "SCALED T" in rendered
    assert "A 5 0 0" in rendered and "left 0.5 0 0 mol" in rendered
    result = AutoTextParser(rendered)[0]
    assert result.pbc == (True, False, True)
    assert result.coordinate_suffixes == [("mol",), ("mol",)]
    np.testing.assert_allclose(result.cell.m, new_cell)
    np.testing.assert_allclose(result.coords.m, frame.coords.m, atol=1e-14)
    np.testing.assert_allclose(frame.cell.m, np.diag([10, 6, 7]))


def test_reference_cell_and_electrostatics_stay_independent_when_replacing_cell():
    poisson = "&POISSON\nPERIODIC NONE\nPOISSON_SOLVER MT\n&END"
    frame = AutoTextParser(
        _deck(
            cell="ABC 5 6 7\n&CELL_REF\nABC 11 12 13\n&END",
            poisson=poisson,
        )
    )[0]
    output = frame.format_transform("cp2kinp", cell=np.diag([7, 8, 9]))
    evaluation = locate_jobs(output)[0].force_eval
    assert evaluation.section("SUBSYS").section("CELL").section("CELL_REF").values("ABC") == (
        "11",
        "12",
        "13",
    )
    assert evaluation.section("DFT").section("POISSON").scalar("PERIODIC") == "NONE"
    assert "POISSON_SOLVER MT" in output
    with pytest.raises(ValueError, match="CELL_REF"):
        frame.format_transform("cp2kinp", pbc=(True, True, False))
    independent = AutoTextParser(_deck(poisson=poisson))[0]
    with pytest.raises(ValueError, match="independent CP2K POISSON"):
        independent.format_transform("cp2kinp", pbc=(True, True, False))


def test_edited_kind_basis_sets_and_settings_persist_after_roundtrip():
    frame = AutoTextParser(_deck())[0]
    settings = frame.model_chemistry
    settings.functional = "BLYP"
    settings.basis_sets[0].name = "NEW_LEFT"
    settings.basis_sets[-1].name = "GTH-BLYP-q1"
    frame = type(frame).model_validate(frame.model_dump(round_trip=True))
    rendered = frame.format_transform("cp2kinp")
    assert "BASIS_SET ORB GTO NEW_LEFT" in rendered and "BASIS_SET AUX AUX1" in rendered
    assert "BASIS_SET B" in rendered and rendered.count("MAGNETIZATION") == 2
    check = AutoTextParser(rendered)[0]
    assert check.kind_labels == ["left", "right"] and check.model_chemistry.functional == "BLYP"
    assert check.model_chemistry.basis_sets[-1].name == "GTH-BLYP-q1"
    assert check.model_chemistry.options["basis_set_files"] == ["BASIS_MOLOPT", "extra #2"]
    water = AutoFileParser(DATA / "water.inp")[0]
    water.model_chemistry.basis_set = "SZV-MOLOPT-GTH"
    restored = type(water).model_validate(water.model_dump(round_trip=True))
    assert (
        AutoTextParser(restored.format_transform("cp2kinp"))[0].model_chemistry.basis_set
        == "SZV-MOLOPT-GTH"
    )


def test_explicit_kind_names_override_element_defaults_and_spin_settings():
    frame = AutoTextParser(_deck())[0]
    original = frame.format_transform("cp2kinp")
    updated = frame.format_transform(
        "cp2kinp",
        method="BLYP",
        basis_set={"H": "base", "LEFT": "custom"},
        potential={"H": "GTH-BLYP-q1"},
        charge=1,
        multiplicity=2,
        basis_set_file="CUSTOM",
        potential_file="POT",
        run_type="energy",
        project_name="charged",
        pbc=(False, True, False),
    )
    result = AutoTextParser(updated)[0]
    model = result.model_chemistry
    assert result.run_type == "ENERGY" and result.project_name == "charged"
    assert (result.charge, result.multiplicity, model.spin_treatment) == (1, 2, "U")
    assert [item.name for item in model.basis_sets if item.role == "orbital"] == ["custom", "base"]
    assert (
        model.options["basis_set_files"] == ["CUSTOM"] and model.options["potential_file"] == "POT"
    )
    assert "BASIS_SET AUX AUX1" in updated and "POISSON_SOLVER ANALYTIC" in updated
    assert result.pbc == (False, True, False) and updated.count("PERIODIC Y") == 2
    assert frame.format_transform("cp2kinp") == original


def test_unboxed_input_and_legacy_frame_keep_cartesian_units():
    source = "&FORCE_EVAL\n&SUBSYS\n&COORD\nUNIT bohr\nHe 1.5 0 0\n&END\n&END\n&END\n"
    frame = AutoTextParser(source)[0]
    frame.coords.ito("nm")
    check = AutoTextParser(frame.format_transform("cp2kinp"))[0]
    assert check.cell is check.pbc is None
    np.testing.assert_allclose(check.coords.m_as("bohr"), [[1.5, 0, 0]])
    state = frame.__getstate__()
    state["__dict__"] = {
        k: v
        for k, v in state["__dict__"].items()
        if k not in {"cp2k_sections", "coordinate_suffixes"}
    }
    legacy = object.__new__(type(frame))
    legacy.__setstate__(state)
    assert legacy.cp2k_sections == legacy.coordinate_suffixes == []
    assert legacy.check_export("cp2kinp").missing == ("method", "basis_set", "potential")
    template = legacy.format_transform("cp2kinp", structure_only=True)
    np.testing.assert_allclose(AutoTextParser(template)[0].coords.m_as("bohr"), [[1.5, 0, 0]])


@pytest.mark.parametrize(
    ("cell", "x", "y"),
    [
        ([[1, 0, 0], [1, 1e-12, 0], [0, 0, 1]], 0.1, 1.0),
        (np.eye(3) * 1e100, 1e-300, 0.0),
    ],
)
def test_scaled_cell_edit_falls_back_to_angstrom_if_positions_would_be_lost(cell, x, y):
    source = AutoTextParser(
        _deck(coordinates="SCALED\nUNIT bohr\nleft 0 0 0 mol\nright 0.25 0 0 mol")
    )[0]
    source.coords.m[0] = [x, y, 0]
    assert "SCALED" in source.format_transform("cp2kinp")
    output = source.format_transform("cp2kinp", cell=cell)
    assert "SCALED" not in output and "UNIT bohr" not in output
    restored = AutoTextParser(output)[0]
    np.testing.assert_array_equal(restored.coords.m, source.coords.m)
    np.testing.assert_array_equal(restored.cell.m, cell)
    assert restored.coordinate_suffixes == source.coordinate_suffixes
    assert restored.model_chemistry == source.model_chemistry
    assert "SCALED" in source.format_transform("cp2kinp")


@pytest.mark.parametrize(
    "pbc", [(True, True, True), (True, True, False), (True, False, False), (False, False, False)]
)
def test_new_quickstep_calculation_has_consistent_chemical_and_electrostatic_boundaries(pbc):
    xyz = AutoTextParser("3\nwater\nO 0 0 0.1\nH 0 0.75 -0.47\nH 0 -0.75 -0.47\n")[0]
    text = xyz.format_transform("cp2kinp", cell=np.diag([7, 8, 9]), pbc=pbc, **CALCULATION)
    frame = AutoTextParser(text)[0]
    assert frame.pbc == pbc and frame.run_type == "ENERGY_FORCE"
    assert frame.model_chemistry.functional == "PBE"
    assert frame.model_chemistry.options["basis_set_files"] == ["BASIS_MOLOPT"]
    assert frame.model_chemistry.options["potential_file"] == "GTH_POTENTIALS"
    assert ("POISSON_SOLVER ANALYTIC" in text) == (not all(pbc))
    assert xyz.topology_reconstruction_status is None
    np.testing.assert_allclose(frame.coords.m, xyz.coords.m)


def test_new_calculation_reports_missing_inputs_without_supplying_a_default_method():
    xyz = AutoTextParser("1\natom\nH 0 0 0\n")[0]
    assert xyz.check_export("cp2kinp", method="PBE").missing == ("basis_set", "potential")
    with pytest.raises(MissingExportData, match="cell"):
        xyz.format_transform("cp2kinp", **CALCULATION)
    assert xyz.check_export("cp2kinp", structure_only=True).ok
    with pytest.raises(MissingExportData, match="right"):
        AutoTextParser(_deck())[0].format_transform("cp2kinp", potential={"left": "GTH-PBE-q1"})


@pytest.mark.parametrize(
    "options",
    [
        {"method": "PBE\n&END"},
        {"method": "HF"},
        {"potential": "$POTENTIAL"},
        {"project_name": "bad\r&END"},
        {"run_type": "ENERGY # ignored"},
        {"basis_set": "BX\nOTHER"},
        {"basis_set_file": "name\n@INCLUDE x"},
        {"charge": 0.5},
        {"multiplicity": 0},
        {"structure_only": True, "basis_set": "A"},
        {"potential": {"H": "A", "h": "B"}},
    ],
)
def test_bad_options_cannot_inject_or_silently_replace_native_settings(options):
    frame = AutoFileParser(DATA / "water.inp")[0]
    with pytest.raises((ValueError, TypeError)):
        frame.format_transform("cp2kinp", **options)


def test_unsafe_reassignment_of_cp2k_kinds_is_rejected():
    frame = AutoTextParser(_deck())[0]
    frame.kind_labels[1] = "unknown"
    with pytest.raises(ValueError, match="KIND"):
        frame.format_transform("cp2kinp")
    frame.kind_labels[1] = "right"
    frame.atoms[1] = 8
    with pytest.raises(ValueError, match="conflicts"):
        frame.format_transform("cp2kinp")
