import pytest

from molop import AutoTextParser
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.logic.gaussian.input.frame_parsers.GJFFileFrameParser import (
    GJFFileFrameParserMemory,
    GJFParsePhase,
)
from molop.io.logic.gaussian.input.parsers.GJFFileParser import GJFFileParserMemory


def test_gjf_file_parser_artifact_metadata_is_model_ready() -> None:
    parser = GJFFileParserMemory()
    metadata = parser._parse_artifact_metadata("#p hf/3-21g\n\ntitle\n\n0 1\nH 0 0 0\n")

    assert metadata == {
        "qm_software": "Gaussian",
        "qm_software_version": "Any",
    }


def test_gjf_frame_parser_result_is_model_ready() -> None:
    parser = GJFFileFrameParserMemory()
    block = """%chk=t.chk
#p hf/3-21g sp

title

0 1
H 0.0 0.0 0.0
H 0.0 0.0 0.7

B 1 2 F
"""

    result = parser._parse_block_to_result(block)
    payload = result.model_data()

    assert isinstance(result, ModelParseResult)
    assert [phase.name for phase in GJFParsePhase] == [
        "PREAMBLE",
        "TITLE",
        "MOLECULE",
        "ADDITIONAL",
        "DONE",
    ]
    assert payload["link0_commands"].link0_keywords[0].key == "chk"
    assert payload["route_section"].semantic_route.raw_route == "#p hf/3-21g sp"
    assert payload["title_card"].title_card == "title"
    assert payload["molecule_specifications"].atomic_numbers() == [1, 1]
    assert payload["parsed_additional_sections"][0].section_type == "modredundant"


def test_gjf_title_card_is_required() -> None:
    parser = GJFFileFrameParserMemory()
    block = """%chk=t.chk
#p hf/3-21g


0 1
H 0.0 0.0 0.0
H 0.0 0.0 0.7
"""
    with pytest.raises(ValueError, match="title card"):
        parser.parse(block)


def test_gjf_title_card_cannot_exceed_five_lines() -> None:
    parser = GJFFileFrameParserMemory()
    block = """%chk=t.chk
#p hf/3-21g

line1
line2
line3
line4
line5
line6

0 1
H 0.0 0.0 0.0
H 0.0 0.0 0.7
"""
    with pytest.raises(ValueError, match="cannot exceed 5 lines"):
        parser.parse(block)


def test_link1_requires_blank_line_before_separator() -> None:
    parser = GJFFileParserMemory()
    content = """%chk=a.chk
#p hf/3-21g

title

0 1
H 0.0 0.0 0.0
H 0.0 0.0 0.7
--Link1--
%chk=b.chk
#p hf/3-21g

title2

0 1
H 0.0 0.0 0.0
H 0.0 0.0 0.7
"""
    with pytest.raises(ValueError, match="preceded by a blank line"):
        parser.parse(content)


def test_link1_with_blank_line_is_accepted() -> None:
    parser = GJFFileParserMemory()
    content = """%chk=a.chk
#p hf/3-21g

title

0 1
H 0.0 0.0 0.0
H 0.0 0.0 0.7

--Link1--
%chk=b.chk
#p hf/3-21g

title2

0 1
H 0.0 0.0 0.0
H 0.0 0.0 0.7
"""
    parsed = parser.parse(content)
    assert len(parsed) == 2


@pytest.mark.parametrize("extra", ["", "B 1 2 F\n", "1 2\n"])
def test_gjf_allcheck_file_does_not_insert_a_title_or_coordinates(extra: str) -> None:
    source = "%chk=test.chk\n#p hf/sto-3g  geom=(allcheck,modredundant)\n\n" + extra
    frame = GJFFileParserMemory().parse(source)[-1]
    assert frame.title_card.title_card == ""
    assert frame.coords.shape == (0, 3)
    rendered = frame.format_transform("gjf")
    assert rendered.strip() == source.strip()


@pytest.mark.parametrize("mode", ["Check", "Checkpoint"])
@pytest.mark.parametrize("state", ["-1 2", "-1 2 0 1 -1 2"])
def test_gjf_checkpoint_file_keeps_title_and_charge_without_atoms(mode: str, state: str) -> None:
    source = f"%chk=test.chk\n#p hf/sto-3g geom={mode}\n\nAnion\n\n{state}\n\n"
    frame = GJFFileParserMemory().parse(source)[-1]
    assert (frame.charge, frame.multiplicity) == (-1, 2)
    assert frame.coords.shape == (0, 3)
    assert frame.format_transform("gjf").strip() == source.strip()


def test_geom_allcheck_allows_missing_title_and_molecule_sections() -> None:
    parser = GJFFileFrameParserMemory()
    block = """%chk=t.chk
#p hf/3-21g geom=allcheck

FreezeAll
"""
    frame = parser.parse(block)
    assert frame.coords.shape == (0, 3)
    assert frame.title_card.title_card == ""
    assert frame.molecule_specifications.molecule_fragments == []
    assert "FreezeAll" in frame.additional_sections


def test_geom_checkpoint_allows_missing_molecule_with_title() -> None:
    parser = GJFFileFrameParserMemory()
    block = """%chk=t.chk
#p hf/3-21g geom=checkpoint

checkpoint title

FreezeAll
"""
    frame = parser.parse(block)
    assert frame.title_card.title_card.strip() == "checkpoint title"
    assert frame.molecule_specifications.molecule_fragments == []
    assert "FreezeAll" in frame.additional_sections


def test_separator_comment_cannot_create_an_empty_gjf_title() -> None:
    source = AutoTextParser(
        "! HF\n* xyz 0 1\nHe 0 0 1\n*\n# -------\n# now the dimer\n"
        "$new_job\n! HF\n* xyz 0 1\nHe 0 0 2\n*\n",
        parser_detection="orcainp",
    )
    parser = GJFFileParserMemory()
    result = parser.parse(source.format_transform("gjf", frame="all"))
    assert len(result.frames) == 2
    assert all(frame.title_card.title_card.strip() for frame in result.frames)
    text = source.format_transform("gjf", title_card="first\n-----\nlast")
    assert parser.parse(text)[0].title_card.title_card == "first\nlast"
