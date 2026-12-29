"""Static CP2K input, including positions checked against the CP2K 9.1 output."""

from pathlib import Path

import numpy as np
import pytest

from molop import AutoFileParser, AutoMemoryParser, AutoTextParser
from molop.io.codec_exceptions import ParseError
from molop.unit import atom_ureg


DATA = Path(__file__).parent / "test_files" / "cp2kinp"


def _evaluation(coords="H 0 0 0", *, cell="", extra="", dft=""):
    box = f"&CELL\n{cell}\n&END CELL\n" if cell else ""
    return (
        f"&FORCE_EVAL\n&DFT\n{dft}\n&END DFT\n&SUBSYS\n{box}"
        f"&COORD\n{coords}\n&END COORD\n{extra}\n&END SUBSYS\n&END FORCE_EVAL\n"
    )


@pytest.mark.parametrize("separator", ["=", "= ", " =", " = ", ","])
def test_cp2k_keyword_separators_preserve_cell_state_and_quoted_literals(separator):
    text = '&GLOBAL\nPROJECT="water=test,1"\n&END\n' + _evaluation(
        "UNIT=angstrom\nH 0.0, 0.0, 0.1 mol=1",
        cell=f"ABC{separator}7, 8,9\nPERIODIC=XY\nMULTIPLE_UNIT_CELL +1 +1 +1",
        dft="CHARGE=+1\nMULTIPLICITY=2\nUKS=T\n&SCF\nSCF_GUESS=atomic\n&END",
        extra="&KIND=H\nELEMENT=H\n&END",
    )
    source = AutoMemoryParser(text)
    rendered = source.format_transform("cp2kinp")
    for model in (source, AutoMemoryParser(rendered)):
        frame = model[0]
        assert model.project_name == "water=test,1"
        assert frame.pbc == (True, True, False)
        assert (frame.charge, frame.multiplicity) == (1, 2)
        assert frame.model_chemistry.spin_treatment == "U"
        assert frame.model_chemistry.options["scf_guess"] == "ATOMIC"
        assert frame.coordinate_suffixes == [("mol=1",)]
        np.testing.assert_allclose(frame.cell.m_as("angstrom"), np.diag([7, 8, 9]))
        np.testing.assert_allclose(frame.coords.m_as("angstrom"), [[0, 0, 0.1]])


def test_cp2k_multiple_continuations_and_scaled_keyword_values():
    text = _evaluation(
        "SCALED=.TRUE.\nH 0.25 0.5 0.75",
        cell="ABC=4 \\\n! mid-record comment\n 6 \\\n 8",
    )
    parsed = AutoMemoryParser(text)
    for model in (parsed, AutoMemoryParser(parsed.format_transform("cp2kinp"))):
        np.testing.assert_allclose(model[0].coords.m_as("angstrom"), [[1.0, 3.0, 6.0]])


def test_cp2k_input_water_settings_and_structure():
    path = DATA / "water.inp"
    for job in (
        AutoFileParser(path, capture_source_evidence=True),
        AutoMemoryParser(path.read_bytes().replace(b"\n", b"\r\n"), capture_source_evidence=True),
    ):
        assert (job.source_format, job.qm_software, len(job)) == ("cp2kinp", "CP2K", 1)
        assert (job.project_name, job.run_type) == ("water", "ENERGY_FORCE")
        assert job.task_requests[0].task_type == "gradient"
        frame = job[0]
        assert frame.kind_labels == ["O", "H", "H"]
        assert (frame.atoms, frame.charge, frame.multiplicity) == ([8, 1, 1], 0, 1)
        assert frame.coordinate_source == "observed"
        assert frame.pbc == (True, True, True)
        np.testing.assert_allclose(frame.cell.m_as("angstrom"), np.diag([7, 8, 9]))
        np.testing.assert_allclose(
            frame.coords.m_as("angstrom"), [[0, 0, 0.1], [0, 0.75, -0.47], [0, -0.75, -0.47]]
        )
        model = frame.model_chemistry
        assert (model.method, model.functional, model.spin_treatment) == ("DFT", "PBE", "R")
        assert model.basis_set == "DZVP-MOLOPT-SR-GTH"
        assert model.options["force_eval_method"] == "QUICKSTEP"
        assert model.options["qs_method"] == "GPW"
        assert model.options["basis_set_files"] == ["BASIS_MOLOPT"]
        assert model.options["potential_file"] == "GTH_POTENTIALS"
        assert [
            (b.name, b.atom_indices) for b in model.basis_sets if b.role == "pseudopotential"
        ] == [
            ("GTH-PBE-q1", [1, 2]),
            ("GTH-PBE-q6", [0]),
        ]
        xyz = AutoTextParser(frame.format_transform("xyz"))[0]
        assert xyz.atoms == frame.atoms
        np.testing.assert_allclose(xyz.coords.m, frame.coords.m)


def test_cp2k_input_scaled_coordinates_and_repeated_cell():
    # CP2K prints the enlarged box, but converts SCALED using the original unit cell.
    frame = AutoFileParser(DATA / "scaled.inp", capture_source_evidence=True)[0]
    assert frame.coordinate_source == "derived"
    np.testing.assert_allclose(frame.cell.m_as("angstrom"), np.diag([14, 8, 9]))
    np.testing.assert_allclose(
        frame.coords.m_as("angstrom"),
        [[1.75, 0.8, 0.9], [1.75, 1.55, 0.33], [1.75, 0.05, 0.33]],
        atol=1e-7,
    )


def test_cp2k_input_triclinic_cell_and_kind_aliases():
    source = _evaluation(
        'scaled .T.\n"site 1/2 1/3 -1/2 mol" ! site #1\nH1 0 0 0',
        cell="ABC [nm] 0.2 0.3 0.4\nANGLES [deg] 90 90 120\nPERIODIC xz",
        extra="""&kind SITE
        ELEMENT_SYMBOL O
        BASIS_SET ORB GTO DZVP
        BASIS_SET AUX cFIT3
        POTENTIAL ALL
        &end
        &KIND H1
        BASIS_SET TZV2P
        &end kind""",
        dft="""MULTIP 3
        CHARGE -1
        SPIN_POLARIZED YES
        &QS
        METHOD GAPW
        &END
        &XC
        &XC_FUNCTIONAL
        &PBE
        &END
        &END
        &END""",
    )
    frame = AutoTextParser(source)[0]
    assert frame.atoms == [8, 1] and frame.kind_labels == ["site", "H1"]
    assert (frame.charge, frame.multiplicity, frame.pbc) == (-1, 3, (True, False, True))
    np.testing.assert_allclose(
        frame.cell.m, [[2, 0, 0], [-1.5, 1.5 * np.sqrt(3), 0], [0, 0, 4]], atol=1e-12
    )
    np.testing.assert_allclose(frame.coords.m[0], [0.5, np.sqrt(3) / 2, -2], atol=1e-12)
    model = frame.model_chemistry
    assert model.functional == "PBE" and model.options["qs_method"] == "GAPW"
    assert model.spin_treatment == "U"
    assert model.basis_set is None and model.auxiliary_basis_set is None
    assert [(b.name, b.role, b.atom_indices) for b in model.basis_sets] == [
        ("DZVP", "orbital", [0]),
        ("cFIT3", "auxiliary", [0]),
        ("TZV2P", "orbital", [1]),
    ]


def test_cp2k_input_explicit_vectors_and_coordinate_units():
    source = _evaluation(
        "UNIT bohr\nSCALED OFF\nH -2D+0 2*.5 1/2",
        cell="A [bohr] 2 0 0\nB [pm] -200 200 0\nC [angstrom] 0 0 3\nPERIODIC NONE",
    )
    frame = AutoTextParser(source, only_extract_structure=True)[0]
    assert frame.pbc == (False, False, False)
    assert (frame.charge, frame.multiplicity) == (0, 2)
    assert not frame.task_requests and frame.model_chemistry.method is None
    bohr = atom_ureg.Quantity(1.0, "bohr").m_as("angstrom")
    np.testing.assert_allclose(frame.coords.m_as("bohr"), [[-2, 1, 0.5]])
    np.testing.assert_allclose(frame.cell.m, [[2 * bohr, 0, 0], [-2, 2, 0], [0, 0, 3]])
    scaled = AutoTextParser(source.replace("SCALED OFF", "SCALED ON"))[0]
    np.testing.assert_allclose(scaled.coords.m, [[-4 * bohr - 2, 2, 1.5]])


def test_cp2k_input_literal_functions_use_degrees():
    frame = AutoTextParser(_evaluation("He -SQRT(3)/2 0.3*COS(60) LOG10(1D2)"))[0]
    np.testing.assert_allclose(frame.coords.m, [[-np.sqrt(3) / 2, 0.15, 2]])


def test_cp2k_input_multiple_force_evaluations_preserve_spans():
    header = '# 水\n&global\nproject_name "water #1"\nrun_type geometry_optimization\n&end\n'
    left = (header + _evaluation("H 0 0 0")).replace("\n", "\r\n")
    right = _evaluation("He 1 2 3", cell="ABC 4 5 " + "\\" + "\n6").replace("\n", "\r\n")
    source = (left + right).encode("utf-8")
    job = AutoMemoryParser(source, capture_source_evidence=True, release_file_content=False)
    first, second = job
    assert first.frame_content == left and second.frame_content == right
    assert first.cell is None and first.pbc is None
    assert first.source_span.end_byte == second.source_span.start_byte == len(left.encode("utf-8"))
    assert second.source_span.start_char == len(left)
    assert first.project_name == second.project_name == "water #1"
    assert first.task_requests[0].task_type == second.task_requests[0].task_type == "opt"
    assert second.task_requests[0].source_keywords == ["GEOMETRY_OPTIMIZATION"]
    tail = AutoMemoryParser(source, only_last_frame=True, capture_source_evidence=True)
    assert len(tail) == 1 and tail[0].file_frame_index == tail[0].segment_index == 1
    assert tail[0].source_span == second.source_span
    assert tail[0].atoms == [2]
    np.testing.assert_allclose(tail[0].cell.m, np.diag([4, 5, 6]))


@pytest.mark.parametrize("extension", [".inp", ".in", ".cp2k", ".cp2kinp", ".restart"])
def test_cp2k_input_shared_extensions_and_restart_files(tmp_path, extension):
    path = tmp_path / f"example{extension}"
    path.write_text(_evaluation("He 0 0 0"), encoding="utf-8")
    job = AutoFileParser(path)
    assert job.source_format == "cp2kinp"
    assert job.project_name is None and job.run_type == "ENERGY_FORCE"
    assert job[0].atoms == [2]


def test_cp2k_restart_uses_complete_inline_coordinates_without_opening_xyz(tmp_path):
    path = tmp_path / "aiida-1.restart"
    path.write_text(
        _evaluation(
            "UNIT angstrom\nH 1.5 2 3\nH 1.5 2 3.7",
            cell="ABC 6 7 8",
            extra=(
                "&TOPOLOGY\nCOORD_FILE_NAME aiida.coords.xyz\nCOORD_FILE_FORMAT XYZ\n"
                "NUMBER_OF_ATOMS 2\nMULTIPLE_UNIT_CELL 1 1 1\n&END TOPOLOGY"
            ),
        ),
        encoding="utf-8",
    )
    job = AutoFileParser(path, capture_source_evidence=True)
    assert job.source_format == "cp2kinp"
    assert job[0].atoms == [1, 1] and job[0].coordinate_source == "observed"
    np.testing.assert_allclose(job[0].coords.m, [[1.5, 2, 3], [1.5, 2, 3.7]])
    np.testing.assert_allclose(job[0].cell.m, np.diag([6, 7, 8]))


@pytest.mark.parametrize(
    ("settings", "reason"),
    [
        ("COORD_FILE_FORMAT XYZ", "coordinate files"),
        ("NUMBER_OF_ATOMS 1", "coordinate files"),
        ("COORD_FILE_FORMAT PDB\nNUMBER_OF_ATOMS 1", "coordinate files"),
        ("COORD_FILE_FORMAT CP2K\nNUMBER_OF_ATOMS 1", "coordinate files"),
        ("COORD_FILE_FORMAT XYZ\nNUMBER_OF_ATOMS 0", "NUMBER_OF_ATOMS"),
        ("COORD_FILE_FORMAT XYZ\nNUMBER_OF_ATOMS 2", "NUMBER_OF_ATOMS"),
        ("COORD_FILE_FORMAT XYZ\nNUMBER_OF_ATOMS 1.0", "integer"),
        ("COORD_FILE_FORMAT XYZ\nNUMBER_OF_ATOMS 1\nNUMBER_OF_ATOMS 1", "Duplicate"),
    ],
)
def test_cp2k_restart_rejects_unverified_coordinate_overrides(settings, reason):
    source = _evaluation(extra=f"&TOPOLOGY\nCOORD_FILE_NAME start.xyz\n{settings}\n&END")
    with pytest.raises(ParseError, match=reason):
        AutoTextParser(source)


def test_cp2k_xyz_reference_without_inline_coordinates_still_needs_external_file():
    source = _evaluation(
        extra="&TOPOLOGY\nCOORD_FILE_NAME start.xyz\nCOORD_FILE_FORMAT XYZ\nNUMBER_OF_ATOMS 1\n&END"
    ).replace("&COORD\nH 0 0 0\n&END COORD\n", "")
    with pytest.raises(ParseError, match="coordinate files"):
        AutoTextParser(source)


@pytest.mark.parametrize(
    ("source", "reason"),
    [
        ("@INCLUDE 'other.inp'\n" + _evaluation(), "preprocessor"),
        (_evaluation("H ${POSITION} 0 0"), "preprocessor"),
        (_evaluation() + "&EXT_RESTART\nRESTART_FILE_NAME a.restart\n&END", "restart"),
        (_evaluation(cell="CELL_FILE_NAME a.xyz"), "cell files"),
        (_evaluation(extra="&TOPOLOGY\nCOORD_FILE_NAME structure.xyz\n&END"), "coordinate files"),
        (_evaluation(extra="&TOPOLOGY\nCOORDINATE XYZ\n&END"), "coordinate files"),
        (_evaluation(extra="&TOPOLOGY\nMULTIPLE_UNIT_CELL 2 1 1\n&END"), "replication"),
        (_evaluation(extra="&KIND H\nGHOST\n&END"), "ghost"),
        (_evaluation(extra="&KIND H\nFLOATING_BASIS_CENTER\n&END"), "floating"),
        (_evaluation("XX 0 0 0"), "element"),
        (_evaluation("SCALED\nH 0 0 0"), "require a cell"),
        (_evaluation("SCALED perhaps\nH 0 0 0"), "SCALED"),
        (_evaluation("UNIT force\nH 0 0 0"), "length unit"),
        (_evaluation(""), "Empty"),
        (_evaluation("H 1 2"), "Incomplete"),
        (_evaluation("H 1/0 2 3"), "coordinate"),
        (_evaluation("H 0 0 1e999"), "number"),
        (_evaluation("H 0 0 nan"), "number"),
        (_evaluation("H 0 0 1_0"), "number"),
        (_evaluation("H SQRT(-1) 0 0"), "coordinate"),
        (_evaluation("H 0.5*UNKNOWN(0) 0 0"), "number"),
        (_evaluation(cell="ABC 1 2 0"), "positive"),
        (_evaluation(cell="ABC 1 2 3\nANGLES 30 30 60"), "angles"),
        (_evaluation(cell="A 1 0 0\nB 0 1 0\nC 1 1 0"), "independent"),
        (_evaluation(cell="A 1 0 0\nB 0 1 0"), "Incomplete"),
        (_evaluation(cell="ABC 1 1 1\nPERIODIC XYX"), "PERIODIC"),
        (_evaluation(cell="ABC 1 1 1\nMULTIPLE_UNIT_CELL 1 -1 1"), "MULTIPLE_UNIT_CELL"),
        (_evaluation(dft="MULTIPLICITY -1"), "multiplicity"),
        (_evaluation(dft="CHARGE 0.5"), "integer"),
        (_evaluation(dft="CHARGE 1\nCHARGE 2"), "Duplicate"),
        (_evaluation(dft='&SCF\nSCF_GUESS ""\n&END'), "SCF_GUESS"),
        (_evaluation(dft='"" 1'), "keyword name"),
        (_evaluation(extra='&KIND ""\nELEMENT H\n&END'), "KIND"),
        (_evaluation(extra="&\n&END"), "section"),
        (_evaluation(extra="&&HEADER\n&END"), "section"),
        (_evaluation(cell="ABC 1, ,2,3"), "Missing"),
        (_evaluation(cell="ABC==1 2 3"), "Missing"),
        (_evaluation("H,0,0,1"), "Incomplete"),
        (_evaluation() + "\\\n! no next line\n", "continuation"),
        ("&GLOBAL\nPROJECT a\0b\n&END\n" + _evaluation(), "Null"),
        (_evaluation(extra="&COORD\nH 0 0 0\n&END"), "Duplicate"),
        (_evaluation().replace("&END COORD", "&END CELL"), "Mismatched"),
        (_evaluation().split("&END FORCE_EVAL")[0], "Unterminated"),
    ],
)
def test_cp2k_input_rejects_unresolved_geometry(source, reason):
    with pytest.raises(ParseError, match=reason):
        AutoTextParser(source, parser_detection="cp2kinp")
