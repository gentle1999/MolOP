import pytest

from molop import AutoTextParser
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.codec_exceptions import FormatMismatchError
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


@pytest.mark.parametrize(
    "title,message",
    [("", "title card"), ("line1\nline2\nline3\nline4\nline5\nline6\n", "cannot exceed 5 lines")],
    ids=["empty", "too-long"],
)
def test_gjf_title_card_length(title: str, message: str) -> None:
    block = f"%chk=t.chk\n#p hf/3-21g\n\n{title}\n0 1\nH 0.0 0.0 0.0\nH 0.0 0.0 0.7\n"
    with pytest.raises(ValueError, match=message):
        GJFFileFrameParserMemory().parse(block)


def test_link1_requires_blank_line_before_separator() -> None:
    job = "%chk={}.chk\n#p hf/3-21g\n\n{}\n\n0 1\nH 0.0 0.0 0.0\nH 0.0 0.0 0.7\n"
    first = job.format("a", "title")
    second = "--Link1--\n" + job.format("b", "title2")
    assert len(GJFFileParserMemory().parse(first + "\n" + second)) == 2
    with pytest.raises(ValueError, match="preceded by a blank line"):
        GJFFileParserMemory().parse(first + second)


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


def test_gjf_comment_lines_do_not_terminate_the_molecule_or_route():
    text = (
        "# HF\n  ! route annotation\nUnits=AU\n\n2 5\n\n0 1 ! charge and spin\n"
        "H 0 0 0\n! atom annotation\nH 0 0 1.4\n\n"
    )
    first = AutoTextParser(text)
    assert first.source_format == "gjf"
    assert first[0].title_card.title_card == "2 5"
    assert first[0].atoms == [1, 1]
    assert first[0].coords[1, 2].m_as("bohr") == pytest.approx(1.4)
    assert not first[0].additional_sections.strip()
    joined = (text + "--Link1-- ! next calculation\n" + text).replace("\n", "\r\n")
    job = GJFFileParserMemory(capture_source_evidence=True).parse(joined)
    assert len(job) == 2 and all(frame.atoms == [1, 1] for frame in job)
    assert job[0].frame_content == text.replace("\n", "\r\n")


@pytest.mark.parametrize("incomplete", ["not a job", "# HF", "# HF\n\nTitle\n\n0 q\nHe 0 0 0"])
def test_gjf_link1_requires_each_independent_job_to_parse(incomplete):
    first = "# HF\n\nFirst\n\n0 1\nHe 0 0 0\n\n"
    with pytest.raises(ValueError, match="GJF"):
        GJFFileParserMemory().parse(first + "--Link1--\n" + incomplete)


def test_gjf_multiline_title_and_small_atom_charges_roundtrip():
    parser = GJFFileParserMemory()
    frame = parser.parse("# HF\n\nfirst\nsecond\n\n0 1\nHe-HC--1D-5 0 0 0\n\n")[0]
    text = frame.format_transform("gjf", chk=True)
    assert text.startswith("%chk=first second.chk\n#")
    restored = parser.parse(text)[0]
    atom = restored.molecule_specifications.molecule_fragments[0].atom_specifications[0]
    assert atom.charge == pytest.approx(-1e-5)
    with pytest.raises(ValueError, match="one line"):
        frame.format_transform("gjf", chk="one\n%chk=two")


def test_gjf_rejects_embedded_digit_separators():
    with pytest.raises(ValueError, match="coordinate"):
        GJFFileParserMemory().parse("# HF\n\nTitle\n\n0 1\nHe 1_0 0 0\n\n")


def test_gjf_probe_does_not_treat_psi4_result_as_an_include():
    with pytest.raises(FormatMismatchError):
        GJFFileParserMemory().parse("RHF Reference\n  @RHF Final Energy: -1.01\n")


@pytest.mark.parametrize(
    "marker", ["--Link1", "--Link1-", "--Link1-- extra", "--Link1--%chk=b.chk"]
)
def test_gjf_bad_link1_is_not_treated_as_additional_input(marker):
    job = "# HF\n\nTitle\n\n0 1\nHe 0 0 0\n\n"
    with pytest.raises(ValueError, match="Link1"):
        GJFFileParserMemory().parse(job + marker + "\n" + job)


def test_gjf_fragment_ids_are_numeric_in_validation_grouping_and_output():
    text = (
        "# HF Units=Bohr\n\nPair\n\n0 1 0 1 0 1\n"
        "H(Fragment=1) 0 0 0\nH(Fragment=01) 0 0 +1.4D0\nHe(Fragment=2) 0 0 1.0D1\n\n"
    )
    parser = GJFFileParserMemory()
    source = parser.parse(text)
    for frame in (source[0], parser.parse(source.format_transform("gjf"))[0]):
        assert frame.atoms == [1, 1, 2]
        assert frame.coords[:, 2].m_as("bohr") == pytest.approx([0, 1.4, 10])


def test_gjf_single_explicit_fragment_state_survives_writer():
    parser = GJFFileParserMemory()
    source = parser.parse("# HF\n\nSingle fragment\n\n0 1 0 1\nHe(Fragment=1) 0 0 0\n\n")
    text = source.format_transform("gjf")
    assert parser.parse(text)[0].molecule_specifications.charge_multiplicity_line() == "0 1 0 1"


@pytest.mark.parametrize(
    "body", ["0 1 0 0\nHe(Fragment=1) 0 0 0", "0 1 0 1\nHe(Fragment=1,fragment=1) 0 0 0"]
)
def test_gjf_ambiguous_or_zero_spin_fragment_is_rejected(body):
    with pytest.raises(ValueError, match="Gaussian"):
        GJFFileParserMemory().parse(f"# HF\n\nTitle\n\n{body}\n\n")
