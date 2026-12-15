from pathlib import Path
from typing import cast

import numpy as np
import pytest

from molop import AutoTextParser
from molop.io.codec_exceptions import UnsupportedFormatError
from molop.io.logic.gaussian.log.frame_models.G16LogFileFrame import G16LogFileFrameMemory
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


def test_g16log_file_format_transform_registers_fakeg_file_renderer_only(parsed_file):
    rendered = cast(str, parsed_file.format_transform("fakeg"))

    assert "symbolic z-matrix:" in rendered.lower()
    assert "frequencies --" in rendered.lower()

    with pytest.raises(UnsupportedFormatError, match="No frame writer codecs registered for fakeg"):
        parsed_file[-1].format_transform("fakeg")


def test_g16log_rendered_fakeg_can_be_reparsed_with_frequency_and_thermochemistry(rendered_file):
    reparsed = G16LogFileParserMemory().parse(rendered_file)

    assert len(reparsed.frames) == 5
    assert reparsed.charge == -1
    assert reparsed.multiplicity == 1
    assert reparsed.frames[0].geometry_optimization_status is not None
    assert reparsed.frames[-1].vibrations is not None
    assert reparsed.frames[-1].thermal_informations is not None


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
        text = (tmp_path / f"job{index:03d}.fakeg").read_text(encoding="utf-8")
        assert text == rendered[1 - index]
        standalone = parser.parse(text)
        assert len(standalone) == 1
        for frame in (combined[index], standalone[0]):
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
