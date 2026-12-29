from pathlib import Path

import numpy as np
import pytest

from molop.io import AutoParser  # type: ignore[reportMissingImports]
from molop.io.base_models.DataClasses import CoordinateContainer, CoordinateParameters
from molop.io.base_models.FrameParser import FrameParseContext
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.codec_registry import get_supported_writer_formats
from molop.io.logic.coords.frame_models.XYZFileFrame import XYZFileFrameMemory
from molop.io.logic.orca.input.frame_parsers.ORCAInpFileFrameParser import (
    ORCAInpFileFrameParserMemory,
    parse_orca_input_frame_result,
)
from molop.io.logic.orca.input.models.ORCAInpFile import ORCAInpFileDisk
from molop.io.logic.orca.input.parsers._orca_inp_metadata import parse_orca_input_metadata
from molop.io.logic.orca.input.parsers.ORCAInpFileParser import ORCAInpFileParserMemory
from molop.unit import atom_ureg


def _parse_orcainp(
    tmp_path: Path, content: str, *, parser_detection: str = "auto", name: str = "input.inp"
) -> ORCAInpFileDisk:
    path = tmp_path / name
    path.write_text(content, encoding="utf-8")
    batch = AutoParser(str(path), parser_detection=parser_detection)
    assert len(batch) == 1
    model = batch[0]
    assert isinstance(model, ORCAInpFileDisk)
    assert len(model) > 0
    return model


def test_orcainp_file_parser_artifact_metadata_is_model_ready() -> None:
    parser = ORCAInpFileParserMemory()
    metadata = parser._parse_artifact_metadata("! SP HF def2-SVP\n* xyz 0 1\nH 0 0 0\n*\n")

    assert metadata == {
        "qm_software": "ORCA",
        "qm_software_version": "Any",
    }


def test_orcainp_frame_parser_returns_model_ready_semantics() -> None:
    parser = ORCAInpFileFrameParserMemory()
    block = """! B3LYP D3BJ def2-TZVP
%pal
  nprocs 4
end
%maxcore 2000
%output
Print[ P_UNO_OccNum ] = 1
end
* xyz 0 1
H 0.0 0.0 0.0
H 0.7 0.0 0.0
*
"""
    result = parse_orca_input_frame_result(block)
    assert isinstance(result, ModelParseResult)
    assert result.has_value("model_chemistry") is True
    metadata = parse_orca_input_metadata(block)
    assert metadata["functional"] == "B3LYP-D3BJ"
    assert metadata["request_num_cpu"] == 4
    assert metadata["resource_request"].memory_per_process.m_as("MB") == 2000
    assert metadata["request_memory"].m_as("MB") == 8000
    payload = parser._parse_frame(block, context=FrameParseContext(additional_data={}))

    assert payload["keywords"] == "B3LYP D3BJ def2-TZVP"
    assert payload["method"] == "DFT"
    assert payload["functional"] == "B3LYP-D3BJ"
    assert payload["basis_set"] == "def2-TZVP"
    assert payload["request_num_cpu"] == 4
    assert payload["request_memory"].m_as("MB") == 8000
    assert payload["model_chemistry"].functional == "B3LYP-D3BJ"
    assert payload["task_requests"][0].task_type == "sp"
    assert payload["output_print_settings"][0].target == "P_UNO_OccNum"


@pytest.mark.parametrize(
    ("directives", "expected_cpu"),
    [
        ("! pAl8 # PAL16", 8),
        ("! PAL8\n%pal nprocs 4 end", 4),
        ("%pal nprocs 8 nprocs_group 2 end", 8),
        ("%pal nprocs_world 8 end", 8),
        ("! PAL8(2x4)", 8),
        ("%pal nprocs 1 end", 1),
        ("", 1),
        ("! TightSCF # PAL8", 1),
        ("%pal nprocs invalid end", None),
        ("! PAL0", None),
    ],
)
def test_orcainp_parallel_requests_on_file_and_frame(
    directives: str, expected_cpu: int | None
) -> None:
    parsed = ORCAInpFileParserMemory().parse(
        f"! SP HF def2-SVP\n{directives}\n%MaxCore 2000\n* xyz 0 1\nHe 0 0 0\n*\n"
    )

    for model in (parsed, parsed[-1]):
        assert model.resource_request.num_cpu == model.request_num_cpu == expected_cpu
        assert model.resource_request.memory == model.request_memory
        assert model.resource_request.memory_per_process.m_as("MB") == 2000
        if expected_cpu is None:
            assert model.request_memory is None
        else:
            assert model.request_memory.units == atom_ureg.gibibyte
            assert model.request_memory.magnitude == pytest.approx(
                2_000_000_000 * expected_cpu / 2**30
            )


def test_autoparser_orcainp_minimal_xyz_parses_atoms_and_coords(tmp_path: Path) -> None:
    file_model = _parse_orcainp(
        tmp_path,
        """! SP HF def2-SVP
* xyz 0 1
H 0.0 0.0 0.0
H 0.7 0.0 0.0
*
""",
    )
    frame = file_model[-1]
    assert frame.atoms == [1, 1]
    np.testing.assert_allclose(frame.coords.m_as("angstrom"), [[0, 0, 0], [0.7, 0, 0]])
    assert frame.keyword_lines[0].text == "SP HF def2-SVP"
    assert frame.geometry is not None
    assert frame.geometry.ctype == "xyz"
    assert isinstance(frame.geometry, CoordinateContainer)
    assert len(frame.geometry) == 2
    assert frame.geometry.get_symbols() == ["H", "H"]


def test_autoparser_orcainp_point_charges_parse_into_frame_geometry(tmp_path: Path) -> None:
    file_model = _parse_orcainp(
        tmp_path,
        """! SP
* xyz 0 1
H 0.0 0.0 0.0
Q 0.50 0.000000 0.000000 1.000000
H 0.8 0.0 0.0
*
""",
    )
    frame = file_model[-1]

    assert frame.geometry is not None
    assert len(frame.geometry.atoms) == 2
    assert frame.atoms == [1, 1]
    assert frame.geometry.point_charges == [{"charge": 0.5, "x": 0.0, "y": 0.0, "z": 1.0}]


def test_orcainp_writer_builds_common_sp_input() -> None:
    atom_coords = [
        (6, -2.171223, 0.546866, -0.754713),
        (6, -2.039335, 1.221513, 0.473138),
        (1, -3.149621, 0.162675, -1.050236),
        (1, -1.515817, 0.807716, -1.589491),
        (1, -1.280986, 2.001154, 0.581962),
        (1, -2.920192, 1.352219, 1.105139),
        (6, -1.062025, -0.223728, 1.751743),
        (16, -2.049826, -1.592815, 1.218779),
        (6, -1.282622, -1.395756, -0.360778),
        (6, 0.045510, -0.925588, -0.164056),
        (6, 0.172494, -0.263103, 1.049059),
        (8, 1.232979, 0.531606, 1.362523),
        (6, 2.317203, 0.371785, 0.453516),
        (6, 1.822191, 0.302852, -0.986418),
        (8, 0.956597, -0.814109, -1.173951),
        (1, -1.146877, 0.125758, 2.781787),
        (1, -1.565218, -2.057787, -1.180760),
        (1, 2.984903, 1.233542, 0.596005),
        (1, 2.871089, -0.553312, 0.697110),
        (1, 1.288049, 1.236942, -1.240989),
        (1, 2.665526, 0.177568, -1.680268),
    ]
    frame = XYZFileFrameMemory(
        atoms=[atom for atom, *_ in atom_coords],
        coords=np.asarray([coords for _, *coords in atom_coords]) * atom_ureg.angstrom,
        charge=0,
        multiplicity=1,
    )

    rendered = frame.format_transform(
        "orcainp",
        keywords=("wB97M-V def2-TZVPP RIJCOSX def2/J TightSCF DefGrid3 NoAutoStart SP"),
        nprocs=16,
        maxcore=4000,
        blocks={"scf": {"MaxIter": 300, "STABPerform": True}},
    )

    assert "orcainp" in get_supported_writer_formats()
    assert rendered.startswith(
        "! wB97M-V def2-TZVPP RIJCOSX def2/J TightSCF DefGrid3 NoAutoStart SP\n\n"
        "%pal\n  nprocs 16\nend\n\n"
        "%maxcore 4000\n\n"
        "%scf\n  MaxIter 300\n  STABPerform true\nend\n\n"
        "* xyz 0 1\n"
    )
    coordinate_lines = rendered.splitlines()[14:-1]
    assert len(coordinate_lines) == 21
    assert coordinate_lines[0] == "C     -2.1712230000     0.5468660000    -0.7547130000"
    assert coordinate_lines[7] == "S     -2.0498260000    -1.5928150000     1.2187790000"
    assert coordinate_lines[-1] == "H      2.6655260000     0.1775680000    -1.6802680000"
    assert rendered.endswith("\n*")


def test_orcainp_writer_uses_inp_output_extension(tmp_path: Path) -> None:
    fixture_path = Path(__file__).resolve().parent / "test_files" / "xyz" / "dsgdb9nsd_004015-7.xyz"
    batch = AutoParser(str(fixture_path))
    assert len(batch) > 0
    file_model = batch[0]

    rendered = file_model.format_transform(
        "orcainp",
        file_path=tmp_path / "calculation.placeholder",
        write_to_disk=True,
        keywords="HF def2-SVP SP",
        nprocs=2,
        maxcore=1000,
    )

    output_path = tmp_path / "calculation.inp"
    assert output_path.read_text(encoding="utf-8") == rendered
    assert not (tmp_path / "calculation.orcainp").exists()


def test_orcainp_writer_requires_explicit_keywords_for_cross_format_input() -> None:
    frame = XYZFileFrameMemory(
        atoms=[1],
        coords=np.zeros((1, 3)) * atom_ureg.angstrom,
    )

    with pytest.raises(ValueError, match="requires at least one keyword line"):
        frame.format_transform("orcainp")


@pytest.mark.parametrize(
    "source",
    [
        "g16gjf/water_raman_hf_sto3g.gjf",
        "g16log/water_raman_hf_sto3g.log",
        "g16fchk/water_raman_hf_sto3g.fchk",
        "xtbout/water_raman_ptb_6_7_1.out",
    ],
)
def test_foreign_model_chemistry_cannot_repopulate_orca_keywords(source):
    model = AutoParser(Path(__file__).parent / "test_files" / source, n_jobs=1)[0]
    frame = model[-1]
    foreign = frame.model_chemistry.raw_keywords
    assert foreign
    for value in (frame, model):
        with pytest.raises(ValueError, match="requires at least one keyword line"):
            value.format_transform("orcainp")
        rendered = value.format_transform("orcainp", keywords="! SP HF def2-SVP")
        assert foreign not in rendered
        parsed = ORCAInpFileParserMemory().parse(rendered)[0]
        assert parsed.keywords == "SP HF def2-SVP"
        assert parsed.atoms == frame.atoms
        assert parsed.charge == frame.charge
        assert parsed.multiplicity == frame.multiplicity
        np.testing.assert_allclose(
            parsed.coords.m_as("angstrom"), frame.coords.m_as("angstrom"), rtol=0, atol=1e-10
        )
    assert frame.keywords == frame.model_chemistry.raw_keywords == foreign


def test_autoparser_orcainp_new_job_splits_frames(tmp_path: Path) -> None:
    file_model = _parse_orcainp(
        tmp_path,
        """! SP
* xyz 0 1
H 0.0 0.0 0.0
H 0.7 0.0 0.0
*
$new_job
! SP
* xyz 0 1
H 0.0 0.0 0.0
H 0.8 0.0 0.0
*
""",
    )
    assert len(file_model) == 2
    first_frame, second_frame = file_model
    assert first_frame.frame_id == 0
    assert second_frame.frame_id == 1
    assert first_frame.geometry is not None
    assert second_frame.geometry is not None
    assert first_frame.geometry.atoms[1].x == 0.7
    assert second_frame.geometry.atoms[1].x == 0.8

    rendered = file_model.format_transform("orcainp", frame="all")
    assert rendered.count("$new_job") == 1
    assert rendered.count("! SP") == 2


def test_orcainp_writer_canonicalizes_percent_coords_without_duplication(
    tmp_path: Path,
) -> None:
    file_model = _parse_orcainp(
        tmp_path,
        """! SP HF def2-SVP
%coords
  CTyp xyz
  Charge 0
  Mult 1
  coords
    H 0.0 0.0 0.0
    H 0.0 0.0 0.7
  end
end
""",
        parser_detection="orcainp",
    )

    rendered = file_model.format_transform("orcainp")

    assert "%coords" not in rendered.lower()
    assert rendered.count("* xyz 0 1") == 1
    assert rendered.count("H ") == 2


def test_autoparser_orcainp_xyzfile_does_not_require_external_file(tmp_path: Path) -> None:
    file_model = _parse_orcainp(
        tmp_path,
        """! SP
* xyzfile 0 1 does_not_exist.xyz
""",
    )
    frame = file_model[-1]
    assert frame.atoms == []
    assert frame.geometry is not None
    assert frame.geometry.ctype == "xyzfile"
    assert frame.geometry.external_path == "does_not_exist.xyz"


def test_autoparser_orcainp_metadata_population(tmp_path: Path) -> None:
    file_model = _parse_orcainp(
        tmp_path,
        """! B3LYP D3BJ def2-TZVP
%pal
  nprocs 4
end
%maxcore 2000
* xyz 0 1
H 0.0 0.0 0.0
H 0.7 0.0 0.0
*
""",
        parser_detection="orcainp",
    )
    frame = file_model[-1]

    assert file_model.model_chemistry.functional == "B3LYP-D3BJ"
    assert file_model.task_requests[0].task_type == "sp"
    assert file_model.resource_request.num_cpu == 4

    assert frame.qm_software == "ORCA"
    assert frame.qm_software_version == "Any"
    assert frame.method == "DFT"
    assert frame.functional == "B3LYP-D3BJ"
    assert frame.dispersion_correction == "D3BJ"
    assert frame.basis_set == "def2-TZVP"
    assert frame.keywords == "B3LYP D3BJ def2-TZVP"
    assert frame.model_chemistry.method_family == "DFT"
    assert frame.model_chemistry.functional == "B3LYP-D3BJ"
    assert frame.model_chemistry.dispersion_correction == "D3BJ"
    assert frame.model_chemistry.basis_set == "def2-TZVP"
    assert [basis.name for basis in frame.model_chemistry.basis_sets] == ["def2-TZVP"]
    assert [task.task_type for task in frame.task_requests] == ["sp"]
    assert frame.resource_request.num_cpu == 4
    assert frame.resource_request.memory is not None

    assert [block.name for block in frame.blocks] == ["pal", "maxcore"]
    assert frame.blocks[0].lines[0].text.strip() == "nprocs 4"
    assert frame.blocks[1].lines[0].text.strip() == "2000"
    assert frame.resources_raw == "%pal\n  nprocs 4\nend\n%maxcore 2000"
    assert frame.request_num_cpu == 4
    assert frame.request_memory is not None


def test_autoparser_orcainp_metadata_population_recognizes_d4(tmp_path: Path) -> None:
    file_model = _parse_orcainp(
        tmp_path,
        """! PBE0 RIJCOSX D4 def2-SVP
* xyz 0 1
H 0.0 0.0 0.0
H 0.7 0.0 0.0
*
""",
        parser_detection="orcainp",
    )
    frame = file_model[-1]

    assert frame.functional == "PBE0-D4"
    assert frame.dispersion_correction == "D4"
    assert frame.basis_set == "def2-SVP"


def test_autoparser_orcainp_mixed_basis_and_output_print_settings(tmp_path: Path) -> None:
    file_model = _parse_orcainp(
        tmp_path,
        """! OPBE opt def2-SV(P) def2-SVP/C TightSCF UNO

%output
Print[ P_UNO_OccNum ] = 1
end

* xyz 2 5
  Fe    -0.000094   -0.001538    0.015314  newgto "def2-TZVP" end
  N     -1.301044    0.998903    1.550485  newgto "def2-TZVP" end
  C      2.460016   -0.340681    1.821585
*
""",
        name="phen3.inp",
        parser_detection="orcainp",
    )
    frame = file_model[-1]

    assert frame.charge == 2
    assert frame.multiplicity == 5
    assert frame.method == "DFT"
    assert frame.functional == "OPBE"
    assert frame.basis_set == "def2-SV(P)"
    assert frame.auxiliary_basis_set == "def2-SVP/C"
    assert frame.has_mixed_basis is True
    assert frame.model_chemistry.method_family == "DFT"
    assert frame.model_chemistry.functional == "OPBE"
    assert frame.model_chemistry.auxiliary_basis_set == "def2-SVP/C"
    assert frame.model_chemistry.options["has_mixed_basis"] is True
    atom_basis_sets = [
        basis
        for basis in frame.model_chemistry.basis_sets
        if basis.scope == "atom" and basis.role == "orbital"
    ]
    assert [basis.name for basis in atom_basis_sets] == ["def2-TZVP", "def2-TZVP"]
    assert [basis.atom_indices for basis in atom_basis_sets] == [[0], [1]]
    assert [task.task_type for task in frame.task_requests] == ["opt"]
    assert frame.geometry is not None
    assert frame.atoms == [26, 7, 6]
    assert tuple(frame.coords.shape) == (3, 3)
    assert frame.geometry.atoms[0].basis_set == "def2-TZVP"
    assert frame.geometry.atoms[1].basis_overrides[0].kind == "newgto"
    assert frame.geometry.atoms[2].basis_overrides == []
    assert frame.output_print_settings[0].target == "P_UNO_OccNum"
    assert frame.output_print_settings[0].value == "1"
    assert frame.blocks[0].name == "output"
    assert frame.resources_raw == "%output\nPrint[ P_UNO_OccNum ] = 1\nend"


def test_autoparser_orcainp_mrci_newblock_is_not_truncated(tmp_path: Path) -> None:
    file_model = _parse_orcainp(
        tmp_path,
        """! ano-pVDZ TightSCF

%casscf
 nel     7
 norb    6
 nroots  3
 mult    2
end

%mrci
 tsel       0
 tpre       0
 newblock 2 *
  nroots 3
  excitations none
  refs
   cas(7,6)
  end
 end
end

* int 1 2
 O     0   0   0   0.000000     0.000     0.000
 H     1   0   0   1.012277     0.000     0.000
 H     1   2   0   1.012177   109.288     0.000
end
""",
        parser_detection="orcainp",
    )
    frame = file_model[-1]

    assert frame.method == "MRCI"
    assert frame.multi_reference_semantic.enabled is True
    assert len(frame.multi_reference_semantic.new_blocks) == 1
    assert frame.multi_reference_semantic.new_blocks[0].refs == "cas(7,6)"
    assert [task.task_type for task in frame.task_requests] == ["multi_reference"]
    assert len(frame.multireference_requests) == 1
    request = frame.multireference_requests[0]
    assert request.enabled is True
    assert request.method == "MRCI"
    assert request.active_space is not None
    assert request.active_space.electrons == 7
    assert request.active_space.orbitals == 6
    assert len(request.state_blocks) == 1
    assert request.state_blocks[0].active_space is not None
    assert request.state_blocks[0].active_space.electrons == 7
    assert frame.resources_raw.endswith("  end\n end\nend")


def test_autoparser_orcainp_paras_structures_scan_and_resolves_cartesian_variables(
    tmp_path: Path,
) -> None:
    file_model = _parse_orcainp(
        tmp_path,
        """! ano-pVDZ VeryTightSCF NoPop Conv MRCI+Q

%paras  R = 0.85,1.1,7
        end

* xyz 0 1
F  0 0 0
H  0 0 {R}
*
""",
        parser_detection="orcainp",
    )
    frame = file_model[-1]

    assert frame.geometry is not None
    assert frame.geometry.ctype == "xyz"
    assert isinstance(frame.geometry.coordinate_parameters, CoordinateParameters)
    assert len(frame.geometry.coordinate_parameters) == 1
    parameter = frame.geometry.coordinate_parameters[0]
    assert parameter.name == "R"
    assert parameter.start == 0.85
    assert parameter.stop == 1.1
    assert parameter.steps == 7
    assert parameter.is_scan is True
    assert frame.atoms == [9, 1]
    assert tuple(frame.coords.shape) == (2, 3)
    assert frame.coords.magnitude[1, 2] == pytest.approx(0.85)


@pytest.mark.parametrize("fixture", ["122", "125"])
def test_multiline_orca_scan_list_keeps_both_atoms_and_expression(fixture):
    path = next(
        (Path(__file__).parent / "test_files/orca/single_point_inputs").glob(
            f"orca6_energygradients_{fixture}_*.inp"
        )
    )
    model = ORCAInpFileParserMemory().parse(path.read_text())
    rendered = model.format_transform("orcainp")
    assert "{R}" in rendered
    for frame in (model[0], ORCAInpFileParserMemory().parse(rendered)[0]):
        assert frame.atoms == [1, 1]
        assert frame.coords.m[1, 2] == pytest.approx(4.1)
        param = frame.geometry.coordinate_parameters[0]
        assert (param.name, param.start, param.stop, param.steps) == ("R", 4.1, 0.6, 20)
        assert "0.65" in param.raw_value
    model[0].coords.m[1, 2] = 0.72
    with pytest.raises(ValueError, match="bound coordinate"):
        model.format_transform("orcainp")


def test_orca_percent_coords_pardef_expressions_survive_write_and_job_boundary():
    source = """! HF
%coords
 CTyp internal
 Charge 0
 Mult 1
 pardef
  half = 0.6; R = { 2 * half };
  theta [90 95 100];
 end
 coords
 C 0 0 0 0 0 0
 O 1 0 0 {R} 0 0
 H 1 2 0 1.1 {theta} 0
 H 1 2 3 1.1 {theta} {theta+90}
 end
end
$new_job
! HF
* xyzfile 0 1
"""
    model = ORCAInpFileParserMemory().parse(source)
    assert len(model) == 2
    rendered = model.format_transform("orcainp", frame="all")
    assert "{theta+90}" in rendered
    for parsed in (model, ORCAInpFileParserMemory().parse(rendered)):
        assert parsed[1].geometry.external_path is None
        assert parsed[0].atoms == [6, 8, 1, 1]
        assert parsed[0].geometry.coordinate_parameters[2].steps == 3
        distances = np.linalg.norm(parsed[0].coords.m[1:], axis=1)
        np.testing.assert_allclose(distances, [1.2, 1.1, 1.1])
        assert np.linalg.norm(parsed[0].coords.m[2] - parsed[0].coords.m[3]) == pytest.approx(2.2)


@pytest.mark.parametrize(
    "ctype,rows",
    [
        ("gzmt", "C\nO 1 1.4\nN 1 2.0 2 90\nH 1 1.0 2 90 3 -60"),
        ("int", "C 0 0 0 0 0 0\nO 1 0 0 1.4 0 0\nN 1 2 0 2.0 90 0\nH 1 2 3 1.0 90 -60"),
    ],
)
def test_orca_internal_coordinate_layouts_preserve_distances_and_torsion(ctype, rows):
    parser = ORCAInpFileParserMemory()
    source = parser.parse(f"! HF Bohrs\n* {ctype} 0 1\n{rows}\n*\n")
    for frame in (source[0], parser.parse(source.format_transform("orcainp"))[0]):
        assert frame.geometry.ctype == ctype
        xyz = frame.coords.m_as("bohr")
        np.testing.assert_allclose(np.linalg.norm(xyz[1:], axis=1), [1.4, 2.0, 1.0])
        assert np.dot(xyz[2], xyz[3]) == pytest.approx(1.0)
        assert np.linalg.det(xyz[1:]) == pytest.approx(1.4 * np.sqrt(3))


def test_orca_write_respects_common_fields_preserving_ghost_and_isotope():
    text = "! HF\n* xyz 0 2\nC:(2) 1 2 3\nH 0 0 0 M=2.014\n*"
    model = ORCAInpFileParserMemory().parse(text, total_charge=1, total_multiplicity=1)
    model[0].coords.m[0, 1] = 0.35
    for target in (model, model[0]):
        copy = ORCAInpFileParserMemory().parse(target.format_transform("orcainp"))[0]
        assert (copy.charge, copy.multiplicity) == (1, 1)
        assert copy.geometry[0].is_ghost and copy.geometry[0].fragment_id == 2
        assert copy.geometry[1].isotope == "2.014"
        assert copy.coords.m[0, 1] == pytest.approx(0.35)
        assert copy.geometry[0].y == 2
    assert model[0].geometry[1].y == 0


def test_orca_inline_coords_header_retains_units_and_point_charge_expressions():
    text = """! HF
% coords Charge -1 Mult=1 Units Bohrs
 CTyp xyz
 pardef
 R = 3,4,10
 q = 0.123456789
 end
 coords
 Cl 0 1 {R}
 Q {q} {R} 1 0
 Q -0.123456789 1 0 R+1
 end
end
$new_job
! HF
* xyzfile -1 1
"""
    parser = ORCAInpFileParserMemory()
    model = parser.parse(text)
    assert len(model) == 2
    assert model[0].charge == -1
    np.testing.assert_allclose(model[0].coords.m_as("bohr"), [[0, 1, 3]])
    for keywords in (None, "SP HF"):
        rendered = model.format_transform("orcainp", frame=0, keywords=keywords)
        assert "! Bohrs" in rendered
        assert "{q} {R}" in rendered
        frame = parser.parse(rendered)[0]
        assert frame.charge == -1
        np.testing.assert_allclose(frame.coords.m, model[0].coords.m)
        assert frame.geometry.point_charge_expressions == {
            0: {"charge": "{q}", "x": "{R}"},
            1: {"z": "R+1"},
        }
        assert frame.geometry.point_charges == model[0].geometry.point_charges
        assert frame.geometry.point_charges[1]["charge"] == -0.123456789
    with pytest.raises(ValueError, match="length units"):
        model[0].format_transform("orcainp", keywords="HF Angs")


@pytest.mark.parametrize(
    "section",
    [
        "* xyz 0 1\nH 0 0 0\nH 1 0 {missing}\n*",
        "* xyz 0 1\nH 0 0 0\nH 1 0\n*",
        "* xyz 0 1\nH 0 0 0\nH 1 0 nan\n*",
        "* xyz 0 1\nH 0 0 0\nQ -1 0 0\n*",
        "* int 0 1\nC 0 0 0 0 0 0\nH 2 0 0 1 0 0\n*",
        "* gzmt 0 1\nC\nH 1 1\nH 1 1 1 120\n*",
        "* xyz 0 abc\nH 0 0 0\n*",
        "* xyz bad 1\nH 0 0 0\n*",
        "* xyz 0 0\nH 0 0 0\n*",
        "* xyz\nH 0 0 0\n*",
        "* xyz 0 2\nH 0 0 0",
        "* xyz 0 2\nH 1,9 0 0\n*",
        "%coords CTyp nonsense\n coords\n H 0 0 0\n end\nend",
        "%coords Charge bad\n coords\n H 0 0 0\n end\nend",
        "%coords Units nm\n coords\n H 0 0 0\n end\nend",
        "%coords CTyp xyz\n coords\n H 0 0 0\n end",
    ],
)
def test_invalid_orca_geometry_is_not_converted_into_default_values(section):
    with pytest.raises(ValueError, match="ORCA"):
        ORCAInpFileParserMemory().parse(f"! HF\n{section}\n")


@pytest.mark.parametrize(
    "directive", ["%maxcore=2048", "%MaxCore =2048", "% maxcore 2048;", "%MaxCore\n  2048"]
)
def test_orca_maxcore_spacing_and_override_use_same_resource_block(directive):
    parser = ORCAInpFileParserMemory()
    model = parser.parse(f"! HF PAL4\n{directive}\n* xyz 0 1\nHe 0 0 0\n*\n")
    assert model.request_num_cpu == 4
    assert model.resource_request.memory_per_process.m_as("MB") == 2048
    assert model.request_memory.m_as("MB") == 8192
    rendered = model.format_transform("orcainp", maxcore=1536)
    assert rendered.lower().count("maxcore") == 1
    assert parser.parse(rendered).request_memory.m_as("MB") == 6144


def test_orca_mapping_resource_overrides_emit_single_line_directives():
    parser = ORCAInpFileParserMemory()
    source = parser.parse("! HF PAL4\n%maxcore 500\n* xyz 0 1\nHe 0 0 0\n*\n")
    rendered = source.format_transform(
        "orcainp",
        blocks={"%MaxCore": 4096, "PAL": {"nprocs": 3}, "base": '"demo"', "MOINP": '"a b.gbw"'},
    )
    assert "%MaxCore 4096" in rendered and "500" not in rendered
    assert '%base "demo"' in rendered and '%MOINP "a b.gbw"' in rendered
    assert rendered.splitlines().count("end") == 1
    assert "PAL4" not in rendered
    record = parser.parse(rendered)[0]
    assert record.request_num_cpu == 3
    assert record.request_memory.m_as("MB") == 3 * 4096
    assert source.request_memory.m_as("MB") == 4 * 500


@pytest.mark.parametrize(
    "overrides",
    [
        {"charge": False},
        {"nprocs": 1.5},
        {"nprocs": 0},
        {"maxcore": True},
        {"multiplicity": 0.5},
        {"coordinate_decimal_places": 1.5},
        {"blocks": {"maxcore": -1}},
        {"blocks": {"pal": {"nprocs": False}}},
        {"blocks": {"maxcore": "1024\n4096"}},
        {"keywords": "!"},
    ],
)
def test_orca_writer_rejects_invalid_numeric_or_empty_keyword_overrides(overrides):
    source = ORCAInpFileParserMemory().parse("! HF\n* xyz 0 1\nHe 0 0 0\n*\n")
    with pytest.raises(ValueError):
        source.format_transform("orcainp", **overrides)


def test_orca_process_only_override_can_be_rendered_again():
    parser = ORCAInpFileParserMemory()
    source = parser.parse("! PAL4\n%maxcore 500\n* xyz 0 1\nHe 0 0 0\n*\n")
    first = parser.parse(source.format_transform("orcainp", nprocs=2))
    second = parser.parse(first.format_transform("orcainp"))
    assert second.request_num_cpu == 2
    assert second.request_memory.m_as("MB") == 1000


@pytest.mark.parametrize(
    "extra",
    [
        "$new_job\n",
        "$new_job!HF\n",
        "$new_job\n # last job\n",
        "$new_job\n$new_job\n! HF\n* xyzfile 0 1\n",
        "* xyzfile 0 1 next.xyz\n",
        "%coords\n coords\n He 1 0 0\n end\nend\n",
    ],
)
def test_orca_job_boundaries_cannot_discard_a_geometry_or_job(extra):
    with pytest.raises(ValueError, match="ORCA"):
        ORCAInpFileParserMemory().parse("! HF\n* xyz 0 1\nHe 0 0 0\n*\n" + extra)


@pytest.mark.parametrize(
    "section",
    [
        "* xyz 0 1\n# no atoms\n*",
        "* xyz 0 1\n119 0 0 0\n*",
        "* int 0 1\nBad 0 0 0 0 0 0\n*",
        "* gzmtfile 0 1",
        "* pdbfile 0 1",
        "%coords\n CTyp xyz\nend",
    ],
)
def test_orca_rejects_empty_unknown_and_missing_geometry(section):
    with pytest.raises(ValueError, match="ORCA"):
        ORCAInpFileParserMemory().parse("! HF\n" + section)


def test_orca_coords_only_roundtrip_preserves_units_and_has_a_recognizable_header():
    text = "%coords Units Bohrs\n coords\n He 0 0 2\n end\nend"
    parser = ORCAInpFileParserMemory()
    model = parser.parse(text)
    rendered = model.format_transform("orcainp")
    assert "! Bohrs" in rendered
    np.testing.assert_allclose(parser.parse(rendered)[0].coords.m, model[0].coords.m)


def test_orca_writer_rejects_precision_that_zeros_an_internal_distance():
    frame = ORCAInpFileParserMemory().parse("! HF\n* gzmt 0 1\nH\nH 1 0.2\n*")[0]
    with pytest.raises(ValueError, match="round to zero"):
        frame.format_transform("orcainp", coordinate_decimal_places=0)


@pytest.mark.parametrize("missing_first", [False, True])
def test_orca_new_job_requires_geometry_in_every_job(missing_first):
    jobs = ["! HF\n* xyz 0 1\nHe 0 0 0\n*\n", "! HF\n%maxcore 1024\n"]
    if missing_first:
        jobs.reverse()
    text = "$new_job # next\n".join(jobs).replace("\n", "\r\n")
    with pytest.raises(ValueError, match="coordinate section"):
        ORCAInpFileParserMemory(only_last_frame=True).parse(text)


@pytest.mark.parametrize(
    "row",
    [
        "He 1_0 0 0",
        'He "1 0 0',
        "He 0 0 0 1",
        "He 0 0 0 Ne 1 0 0",
        "Q +1.0 0 0 0 99",
        "He 0 0 0 M=2 Z=",
        "He 0 0 0 M=2 M=3",
        "He 0 0 0 Z=1D999",
        'He 0 0 0 newgto "TZVP"',
        'He 0 0 0 newgto "TZVP end',
        "He 0 0 0 newauxgto end",
    ],
)
def test_orca_cartesian_parser_consumes_the_whole_row(row):
    with pytest.raises(ValueError, match="ORCA"):
        ORCAInpFileParserMemory().parse(f"! HF\n* xyz 0 1\n{row}\n*\n")


@pytest.mark.parametrize(
    "header",
    [
        '* xyzfile 0 1 "incomplete.xyz',
        '* pdbfile 0 1 "first.pdb" "second.pdb"',
        '* xyzfile 0 1 ""',
        "* xyz 0 1 Bohrs extra\nHe 0 0 0\n*",
        "* xyz 0 1_0\nHe 0 0 0\n*",
    ],
)
def test_orca_rejects_partial_paths_and_trailing_header_tokens(header):
    with pytest.raises(ValueError, match="ORCA"):
        ORCAInpFileParserMemory().parse("! HF\n" + header)


def test_orca_named_atom_basis_and_mass_follow_coordinate_edits():
    parser = ORCAInpFileParserMemory()
    model = parser.parse(
        "! HF Bohrs\n* xyz +0 +1\n"
        'He +.15D+1 -.2d+0 0 newgto "my  basis #1" end M = 4.0 Z=2 newauxgto "Aux" end\n*'
    )
    assert model[0].coords[0, 0].m_as("bohr") == pytest.approx(1.5)
    model[0].coords.m[0, 1] = 0.07
    text = model.format_transform("orcainp")
    assert 'newgto "my  basis #1" end' in text
    copy = parser.parse(text)[0]
    atom = copy.geometry[0]
    assert atom.isotope == "4.0" and atom.nuclear_charge == "2"
    assert atom.basis_set == "my  basis #1" and atom.auxiliary_basis_set == "Aux"
    np.testing.assert_allclose(copy.coords.m, model[0].coords.m, atol=1e-9)


def test_orca_pardef_can_depend_on_a_separate_paras_block_after_writing():
    parser = ORCAInpFileParserMemory()
    source = parser.parse(
        "! HF Bohrs\n%paras\n DX_1 = 1;\nend\n%coords\n CTyp xyz\n"
        " pardef\n DZ = {DX_1+1};\n end\n coords\n"
        " H 0 0 0\n H {DX_1} 0 {DZ}\n end\nend\n"
    )
    for dx, options in ((1, {}), (2, {"blocks": {"PARAS": {"DX_1": 2}}})):
        text = source.format_transform("orcainp", **options)
        assert text.lower().count("%paras") == 1
        copy = parser.parse(text)[0]
        np.testing.assert_allclose(copy.coords[1].m_as("bohr"), [dx, 0, dx + 1])
        assert copy.geometry[1].coordinate_expressions == {"x": "{DX_1}", "z": "{DZ}"}


@pytest.mark.parametrize(
    "entry", ["DX =", "DX = 1.0,2,", "DX = 1.0,2,0", "DX = 1,1D999,2", "DX = 1D999"]
)
def test_orca_invalid_scan_ranges_cannot_become_scalar_parameters(entry):
    with pytest.raises(ValueError, match="ORCA"):
        ORCAInpFileParserMemory().parse(f"! HF\n%paras\n{entry}\nend\n*xyz 0 1\nHe 0 0 0\n*")


def test_orca_unrepresentable_external_coords_block_cannot_silently_drop_path():
    with pytest.raises(ValueError, match="external coordinates"):
        ORCAInpFileParserMemory().parse('! HF\n%coords\n ctyp xyzfile\n xyzfile "a.xyz"\nend')
    with pytest.raises(ValueError, match="coordinate"):
        ORCAInpFileParserMemory().parse("! HF\n%paras\nR = 1\nend\n*xyz 0 1\nHe {1_0+R} 0 0\n*")
