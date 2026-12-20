from __future__ import annotations

from hashlib import sha256
from io import BytesIO, StringIO
from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem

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


@pytest.mark.parametrize("parse", [AutoTextParser, AutoMemoryParser])
def test_text_stream_reads_from_current_position_without_taking_ownership(parse):
    body = XYZ_TEXT.replace("water", "氢原子").replace("\n", "\r\n")
    stream = StringIO("prefix" + body)
    stream.seek(6)
    model = parse(stream, release_file_content=False)
    assert model.file_content == body
    assert model[0].atoms == [1]
    assert not stream.closed and stream.read() == ""


@pytest.mark.parametrize("parse", [AutoBytesParser, AutoMemoryParser])
def test_binary_stream_offsets_and_hashes_start_at_current_position(parse):
    body = XYZ_TEXT.replace("water", "氢原子").encode("utf-16")
    stream = BytesIO(b"prefix" + body)
    stream.seek(6)
    model = parse(stream, source_encoding="utf-16", capture_source_evidence=True)
    assert model.artifact_sha256 == sha256(body).hexdigest()
    assert model.artifact_size_bytes == model[0].source_span.end_byte == len(body)
    assert model[0].atoms == [1]
    assert not stream.closed and stream.read() == b""


@pytest.mark.parametrize(
    "parse,source",
    [
        (AutoTextParser, BytesIO(b"CCO")),
        (AutoTextParser, b"CCO"),
        (AutoBytesParser, StringIO("CCO")),
        (AutoBytesParser, "CCO"),
        (AutoMemoryParser, object()),
    ],
)
def test_memory_parsers_reject_incompatible_sources(parse, source):
    with pytest.raises(TypeError, match="stream"):
        parse(source)


@pytest.mark.parametrize("fmt", ["xyz", "sdf", "gjf"])
def test_invalid_title_bytes_are_preserved_in_source_but_safe_for_metadata(fmt):
    text = {
        "xyz": "1\ntitle\nHe 0 0 0\n",
        "sdf": "title"
        + Chem.MolToMolBlock(Chem.MolFromSmiles("CO"))
        + ">  <note>\ntitle\n\n$$$$\n",
        "gjf": "#p HF/3-21g\n\ntitle\n\n0 1\nHe 0 0 0\n\n",
    }[fmt]
    raw = text.replace("\n", "\r\n").encode().replace(b"title", b"invalid\xff")
    with pytest.raises(UnicodeDecodeError):
        AutoBytesParser(raw)
    model = AutoBytesParser(
        raw,
        parse_options=ParseOptions(
            source_decode_errors="surrogateescape",
            capture_source_evidence=True,
            release_file_content=False,
        ),
    )
    frame = model[0]
    assert model.source_format == fmt
    assert model.file_content.encode("utf-8", "surrogateescape") == raw
    assert frame.frame_content.encode("utf-8", "surrogateescape") == raw
    assert frame.source_block_sha256 == sha256(raw).hexdigest()
    assert frame.comments[0].text == "invalid\ufffd"
    frame.comments.model_dump_json()
    frame.format_transform("gjf").encode()


def test_numpy_charge_and_multiplicity_have_json_safe_parser_provenance():
    parsed = AutoTextParser(
        XYZ_TEXT,
        total_charge=np.int64(-1),
        total_multiplicity=np.int32(1),
        capture_source_evidence=True,
    )
    assert (parsed[0].charge, parsed[0].multiplicity) == (-1, 1)
    config = parsed.parser_provenance.effective_config["parser"]
    assert type(config["total_charge_override"]) is int
    assert type(config["total_multiplicity_override"]) is int
    parsed.parser_provenance.model_dump_json()


@pytest.mark.parametrize(
    "invalid",
    [
        {"total_charge": True},
        {"total_charge": 0.5},
        {"total_multiplicity": False},
        {"total_multiplicity": 0},
        {"only_last_frame": "False"},
        {"graph_reconstruction_backend": "unknown"},
        {"reconstruction_failure_policy": "ignore"},
    ],
)
def test_parse_options_reject_invalid_values_before_reading_files(invalid):
    with pytest.raises((ValueError, TypeError), match=next(iter(invalid))):
        ParseOptions(**invalid)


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


@pytest.mark.parametrize("detection", ["auto", "xtbout"])
def test_unsupported_source_version_survives_dispatch(tmp_path, detection):
    from molop import AutoFileParser, AutoParser
    from molop.io.codec_exceptions import UnsupportedFormatError

    text = "     |                           x T B                           |\n     |               Version 4.0.0 (unsupported)               |\n"
    path = tmp_path / "old.out"
    path.write_bytes(text.encode())
    for source, parser in (
        (path, AutoFileParser),
        (text, AutoTextParser),
        (text.encode(), AutoBytesParser),
    ):
        with pytest.raises(UnsupportedFormatError, match="below the supported minimum 5"):
            parser(source, parser_detection=detection)
    outcome = AutoParser(path, parser_detection=detection, n_jobs=1, return_report=True).outcomes[0]
    assert outcome.status == "unsupported"
    assert outcome.failure.kind == "unsupported_format"
    assert outcome.failure.reader_format == "xtbout"
    assert "below the supported minimum 5" in outcome.failure.message


def test_unavailable_memory_reader_cannot_hide_a_source_mismatch(monkeypatch):
    from types import SimpleNamespace

    from molop.io import codec_registry
    from molop.io.codec_exceptions import UnsupportedFormatError

    class DiskOnly:
        format_id = "diskonly"

        def read_text(self, text, **options):
            raise UnsupportedFormatError("No text parser for diskonly")

    xyz = codec_registry.select_memory_reader(hint_format="xyz")[0]
    disk = DiskOnly()
    readers = (disk, SimpleNamespace(format_id="diskonly"))
    monkeypatch.setattr(codec_registry, "select_memory_reader", lambda **kwargs: readers)
    with pytest.raises(UnsupportedFormatError, match="No text parser for diskonly"):
        AutoTextParser("", parser_detection="diskonly")
    with pytest.raises(UnsupportedFormatError, match="supports parsing"):
        AutoBytesParser(b"", parser_detection="diskonly")
    readers = (*readers, xyz)
    with pytest.raises(FormatMismatchError, match="xyz"):
        AutoTextParser("invalid")
    assert AutoTextParser(XYZ_TEXT)[0].atoms == [1]


def test_memory_reader_failures_have_stable_precedence(monkeypatch):
    from types import SimpleNamespace

    from molop.io import codec_registry

    def reader(error):
        def read(text, **options):
            raise error

        return SimpleNamespace(format_id="xyz", read_text=read)

    xyz = codec_registry.select_memory_reader(hint_format="xyz")[0]
    readers = (
        reader(StopIteration("no record")),
        reader(ParseError("incomplete geometry")),
        reader(RuntimeError("another reader")),
        reader(ParseError("other")),
    )
    monkeypatch.setattr(codec_registry, "select_memory_reader", lambda **kwargs: readers)
    with pytest.raises(ParseError, match="incomplete geometry"):
        AutoTextParser(XYZ_TEXT)
    readers = (*readers, xyz)
    assert AutoTextParser(XYZ_TEXT)[0].atoms == [1]
    readers = (reader(RuntimeError("broken reader")),)
    with pytest.raises(ParseError, match="broken reader") as exc:
        AutoTextParser(XYZ_TEXT, parser_detection="xyz")
    assert isinstance(exc.value.__cause__, RuntimeError)
