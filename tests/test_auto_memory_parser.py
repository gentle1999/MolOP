from __future__ import annotations

from hashlib import sha256
from io import BytesIO, StringIO
from pathlib import Path

import pytest

from molop import AutoBytesParser, AutoMemoryParser, AutoTextParser, ParseOptions
from molop.io.base_models.ChemFile import BaseChemFile
from molop.io.codec_exceptions import FormatMismatchError, ParseError


XYZ_TEXT = "1\nwater\nH 0.0 0.0 0.0\n"


def test_auto_text_parser_returns_a_memory_file_model() -> None:
    parsed = AutoTextParser(XYZ_TEXT, parser_detection="xyz", release_file_content=False)

    assert isinstance(parsed, BaseChemFile)
    assert type(parsed).__name__ == "XYZFileMemory"
    assert parsed.source_format == "xyz"
    assert parsed.file_content == XYZ_TEXT


def test_auto_bytes_parser_preserves_loaded_source_identity() -> None:
    raw_bytes = XYZ_TEXT.replace("\n", "\r\n").encode("utf-8")

    parsed = AutoBytesParser(
        raw_bytes,
        parser_detection="xyz",
        capture_source_evidence=True,
        release_file_content=False,
    )

    assert parsed.source_format == "xyz"
    assert parsed.artifact_sha256 == sha256(raw_bytes).hexdigest()
    assert parsed.artifact_size_bytes == len(raw_bytes)
    assert parsed.file_content == raw_bytes.decode("utf-8")
    assert parsed[0].source_block_sha256 == sha256(raw_bytes).hexdigest()
    assert parsed[0].source_span.end_byte == len(raw_bytes)


def test_auto_bytes_parser_can_preserve_local_invalid_utf8_bytes() -> None:
    fixture = Path("tests/test_files/g16log/H2O.log")
    raw_bytes = fixture.read_bytes().replace(
        b"Entering Gaussian System",
        b"Entering Gaussian System\xe2\n \x80\x93",
        1,
    )

    with pytest.raises(UnicodeDecodeError):
        AutoBytesParser(raw_bytes)

    parsed = AutoBytesParser(
        raw_bytes,
        parse_options=ParseOptions(
            capture_source_evidence=True,
            source_decode_errors="surrogateescape",
            release_file_content=False,
        ),
    )

    assert parsed.source_format == "g16log"
    assert parsed.artifact_sha256 == sha256(raw_bytes).hexdigest()
    assert parsed.artifact_size_bytes == len(raw_bytes)
    assert parsed.file_content.encode("utf-8", errors="surrogateescape") == raw_bytes
    frame = parsed[0]
    assert frame.source_span is not None
    assert (
        frame.source_block_sha256
        == sha256(raw_bytes[frame.source_span.start_byte : frame.source_span.end_byte]).hexdigest()
    )
    assert (
        parsed.parser_provenance.effective_config["parser"]["source_decode_errors"]
        == "surrogateescape"
    )


def test_auto_memory_parser_accepts_text_and_binary_streams() -> None:
    text_parsed = AutoMemoryParser(StringIO(XYZ_TEXT), parser_detection="xyz")
    bytes_parsed = AutoMemoryParser(BytesIO(XYZ_TEXT.encode()), parser_detection="xyz")

    assert text_parsed.source_format == "xyz"
    assert bytes_parsed.source_format == "xyz"


def test_auto_memory_parser_can_detect_simple_coordinate_formats_without_a_path() -> None:
    parsed = AutoTextParser(XYZ_TEXT, release_file_content=False)

    assert parsed.source_format == "xyz"
    assert len(parsed) == 1


def test_auto_memory_parser_can_detect_output_formats_without_a_path() -> None:
    source = Path("tests/test_files/g16log/H2O.log").read_text(encoding="utf-8")

    parsed = AutoTextParser(source, only_extract_structure=True)

    assert parsed.source_format == "g16log"
    assert len(parsed) > 0


@pytest.mark.parametrize("end", ["\r", "\r\n"])
def test_auto_detection_shares_probe_text_and_keeps_the_original_source(monkeypatch, end):
    from molop.io.codecs._shared import reader_helpers

    text = XYZ_TEXT.replace("\n", end)
    raw = text.encode("utf-8-sig")
    probes = []
    normalize = reader_helpers.normalize_parser_line_endings

    def track_probe(value):
        probes.append(value)
        return normalize(value)

    monkeypatch.setattr(reader_helpers, "normalize_parser_line_endings", track_probe)
    model = AutoBytesParser(raw, release_file_content=False, capture_source_evidence=True)

    assert len(probes) > 1
    assert probes[0] == XYZ_TEXT
    assert all(probe is probes[0] for probe in probes)
    assert model.file_content == text
    assert model.artifact_sha256 == sha256(raw).hexdigest()
    assert model[0].source_block_sha256 == sha256(raw[3:]).hexdigest()
    assert model[0].source_span.start_byte == 3
    assert model[0].source_span.end_byte == len(raw)


def test_auto_memory_parser_reports_format_mismatch() -> None:
    with pytest.raises(FormatMismatchError):
        AutoTextParser("not a supported chemical source", parser_detection="xyz")


@pytest.mark.parametrize(
    "source,expected,atoms",
    [
        ("2\nshort\nH 0 0 0\nO 0 0 1\n", "xyz", [1, 8]),
        ("! HF def2-SVP\n* xyz 0 1\nHe 0 0 0\n*\n", "orcainp", [2]),
        ("#p hf/3-21g\n\nsample\n\n0 1\nO 0 0 0\n\n", "gjf", [8]),
        ("C methane\nN ammonia\n* wildcard\n", "smi", [0]),
        ("CC ethane\nO water\n", "smi", [8]),
    ],
)
@pytest.mark.parametrize("reader", [AutoTextParser, AutoBytesParser])
def test_last_frame_does_not_define_loaded_source_format(source, expected, atoms, reader):
    data = source.encode() if reader is AutoBytesParser else source
    last = reader(data, only_last_frame=True, capture_source_evidence=True)
    full = reader(data)
    assert last.source_format == full.source_format == expected
    assert len(last) == 1 and last[0].atoms == full[-1].atoms == atoms
    assert last[0].file_frame_index == len(full) - 1


def test_echoed_route_and_archive_terminator_do_not_turn_output_into_input():
    path = Path(__file__).parent / "test_files" / "g16log" / "2-modfreq.log"
    parsed = AutoBytesParser(path.read_bytes(), only_last_frame=True)
    assert parsed.source_format == "g16log" and len(parsed) == 1


@pytest.mark.parametrize("format_id", ["smi", "sdf"])
@pytest.mark.parametrize("detection", ["auto", "explicit"])
def test_provided_graph_rejects_conflicting_state_without_changing_atoms(format_id, detection):
    from rdkit import Chem

    text = "[NH4+]\n"
    if format_id == "sdf":
        text = Chem.MolToMolBlock(Chem.MolFromSmiles(text.strip())) + "$$$$\n"
    parser = "auto" if detection == "auto" else format_id
    parsed = AutoTextParser(text, parser_detection=parser, total_charge=1, total_multiplicity=1)
    assert parsed[0].topology_reconstruction_status == "provided"
    assert parsed[0].charge == Chem.GetFormalCharge(parsed[0].rdmol) == 1
    for kwargs in ({"total_charge": 0}, {"total_multiplicity": 2}):
        with pytest.raises(ParseError, match="conflicts with the supplied molecular graph"):
            AutoTextParser(text, parser_detection=parser, **kwargs)


@pytest.mark.parametrize("end", ["\n", "\r", "\r\n"])
def test_wildcard_does_not_turn_unrecognized_text_into_smiles(end):
    with pytest.raises(FormatMismatchError):
        AutoTextParser(f"not-a-smiles header{end}*{end}", only_last_frame=True)
