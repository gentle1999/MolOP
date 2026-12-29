"""The CML reader and both writer domains share their native containers."""

from __future__ import annotations

from hashlib import sha256
from pathlib import Path

import numpy as np
import pytest
from _helpers_export import CML_ENGINES

from molop import AutoBytesParser, AutoFileParser, AutoTextParser
from molop.io.codec_exceptions import FormatMismatchError, ParseError
from molop.io.codec_registry import Registry
from molop.io.codec_types import ParseOptions
from molop.io.codecs import cml_reader
from molop.io.logic.coords.frame_models.CMLFileFrame import CMLFileFrameDisk, CMLFileFrameMemory
from molop.io.logic.coords.frame_parsers.CMLFileFrameParser import CMLFileFrameParserMemory
from molop.io.logic.coords.models import CMLFile
from molop.io.logic.coords.parsers import CMLFileParser


WATER = Path(__file__).parent / "test_files/cml/water.cml"
MOLECULE = WATER.read_text(encoding="utf-8").partition("<molecule")[2].partition("</cml>")[0]
DOCUMENT = (
    '<?xml version="1.0"?>\n<cml xmlns="http://www.xml-cml.org/schema">\n'
    + "<!-- 分子一 -->\n<molecule"
    + MOLECULE
    + '<!-- 第二条 --> <molecule id="helium"><atomArray>'
    + '<atom id="he" elementType="He" x3="1" y3="2" z3="3"/>'
    + "</atomArray></molecule>\n</cml>"
).replace("\n", "\r\n")


@pytest.mark.parametrize("only_last", [False, True])
@pytest.mark.parametrize("encoding", ["utf-8-sig", "utf-16"])
@pytest.mark.parametrize("detection", ["auto", "cml"])
@pytest.mark.parametrize("suffix", [".cml", ".xml"])
def test_cml_disk_text_and_bytes_share_models_and_selection(
    tmp_path, only_last, encoding, detection, suffix
):
    path = tmp_path / ("molecules" + suffix)
    raw = DOCUMENT.encode(encoding)
    path.write_bytes(raw)
    options = {
        "parser_detection": detection,
        "only_last_frame": only_last,
        "capture_source_evidence": True,
        "release_file_content": False,
    }
    disk = AutoFileParser(path, source_encoding=encoding, **options)
    text = AutoTextParser(DOCUMENT, **options)
    binary = AutoBytesParser(raw, source_encoding=encoding, **options)
    assert type(disk) is CMLFile.CMLFileDisk
    assert type(disk[0]) is CMLFileFrameDisk
    assert disk.detected_format_id == "cml"
    assert type(text) is type(binary) is CMLFile.CMLFileMemory
    assert type(text[0]) is type(binary[0]) is CMLFileFrameMemory
    split = DOCUMENT.index('<molecule id="helium">')
    expected = DOCUMENT[split:] if only_last else DOCUMENT[:split]
    for parsed, original in ((disk, raw), (text, DOCUMENT.encode()), (binary, raw)):
        assert len(parsed) == 1 and parsed.source_format == "cml"
        assert parsed.file_content == DOCUMENT and not parsed.source_complete
        assert parsed.artifact_sha256 == sha256(original).hexdigest()
        assert parsed.source_segments[0].frame_count == 2
        assert parsed.source_segments[0].captured_frame_indices == [int(only_last)]
        frame = parsed[0]
        assert frame.atoms == ([2] if only_last else [8, 1, 1])
        assert frame.file_frame_index == frame._source_frame_index == int(only_last)
        assert frame.frame_content == expected
        span = frame.source_span
        assert DOCUMENT[span.start_char : span.end_char] == expected
        assert (
            frame.source_block_sha256
            == sha256(original[span.start_byte : span.end_byte]).hexdigest()
        )
        np.testing.assert_allclose(frame.coords.m_as("angstrom"), disk[0].coords.m_as("angstrom"))


def test_coordinate_comment_survives_when_using_the_cml_container():
    frame = AutoFileParser(WATER)[0]
    assert frame.comment == ""
    frame.comment = "previously read through the XYZ interface"
    assert frame.comment in frame.format_transform("xyz").splitlines()[1]
    frame.sync_common_comments()
    assert frame.comments.first_text(kind="comment") == frame.comment


def test_cml_registers_each_direction_independently():
    registry = Registry(autoload_defaults=False)
    CMLFileParser.register(registry)
    assert not registry.get_supported_writer_formats()
    assert [r.format_id for r in registry.select_reader(WATER)] == ["cml"]
    parsed = registry.select_reader(WATER)[0].read(WATER).value
    CMLFile.register(registry)
    assert registry.resolve_writer("cml").file_cls is type(parsed)
    assert registry.resolve_writer("cml", domain="frame").frame_cls is type(parsed[0])
    assert cml_reader.read_cml_document is CMLFileParser.read_cml_document
    source, document = cml_reader.read_cml_document(WATER, ParseOptions())
    assert source.raw_bytes == WATER.read_bytes()
    assert document.lstrip().startswith("<cml")


@pytest.mark.parametrize("engine", CML_ENGINES)
def test_native_cml_frames_round_trip_through_supported_backends(engine):
    parsed = AutoFileParser(WATER)
    report = parsed.check_export("cml", engine=engine)
    rendered = parsed.format_transform(report)
    assert rendered == parsed[0].format_transform("cml", engine=engine)
    restored = AutoTextParser(rendered)
    assert restored.source_format == "cml"
    assert restored[0].atoms == parsed[0].atoms
    np.testing.assert_allclose(restored[0].coords.m, parsed[0].coords.m, atol=1e-4)
    assert (restored.charge, restored.multiplicity) == (0, 1)


@pytest.mark.parametrize("only_last", [False, True])
def test_unselected_cml_records_are_validated(only_last):
    bad = DOCUMENT.replace('z3="0.960000"' if only_last else 'z3="3"', 'z3="nan"')
    with pytest.raises(ParseError, match="CML atom coordinate"):
        AutoTextParser(bad, only_last_frame=only_last)
    with pytest.raises(ParseError, match="CML atom coordinate"):
        CMLFileFrameParserMemory().parse(bad)
    with pytest.raises(ParseError, match="Malformed XML"):
        AutoBytesParser(DOCUMENT.removesuffix("</cml>").encode(), only_last_frame=only_last)


@pytest.mark.parametrize("filename", ["vasprun.xml", "vasprun.xml-relax.xml"])
def test_cml_explicit_overrides_and_reserved_xml_filename(tmp_path, filename):
    path = tmp_path / filename
    assert [r.format_id for r in Registry().select_reader(path)] == ["vasprun"]
    path.write_text(DOCUMENT, encoding="utf-8")
    with pytest.raises(FormatMismatchError):
        AutoFileParser(path)
    chosen = AutoFileParser(
        path, parser_detection="cml", only_last_frame=True, total_charge=1, total_multiplicity=2
    )
    assert chosen.source_format == "cml"
    assert (chosen.charge, chosen.multiplicity) == (1, 2)
    assert (chosen[0].charge, chosen[0].multiplicity) == (1, 2)
    with pytest.raises(FormatMismatchError):
        AutoTextParser("<root>" + DOCUMENT.partition("?>")[2] + "</root>", parser_detection="cml")


@pytest.mark.parametrize("detection", ["cml", "openbabel", "auto"])
def test_cml_does_not_require_xml_plugins(tmp_path, monkeypatch, detection):
    from openbabel import openbabel as ob
    from openbabel import pybel

    monkeypatch.delitem(pybel.informats, "cml", raising=False)
    original = ob.OBConversion.SetInFormat

    def without_cml(conversion, fmt, *args):
        assert fmt != "cml"
        return original(conversion, fmt, *args)

    monkeypatch.setattr(ob.OBConversion, "SetInFormat", without_cml)
    document = (
        '<molecule><atomArray><atom id="d" elementType="D" xyz3="1 2 3" x2="4" y2="5"/>'
        '<atom id="t" elementType="T" xyz3="0 1 2"/></atomArray>'
        '<bondArray><bond atomRefs2="d t" order="S"/></bondArray></molecule>'
    )
    path = tmp_path / ("record.cml" if detection == "cml" else "record.unknown")
    path.write_text(document, encoding="utf-8")
    parsed = AutoFileParser(path, parser_detection=detection)
    assert parsed.source_format == "cml"
    frame = parsed[0]
    assert frame.atoms == [1, 1] and frame.bonds == [(0, 1, 1, 0)]
    assert [a.GetIsotope() for a in frame.rdmol.GetAtoms()] == [2, 3]
    np.testing.assert_array_equal(frame.coords.m, [[1, 2, 3], [0, 1, 2]])


def test_cml_coordinate_only_atom_uses_electron_parity():
    frame = AutoTextParser('<molecule><atom elementType="Cl" xy2="-1 2"/></molecule>')[0]
    np.testing.assert_array_equal(frame.coords.m, [[-1, 2, 0]])
    assert (frame.charge, frame.multiplicity) == (0, 2)
    assert frame.topology_reconstruction_status is None


@pytest.mark.parametrize("named,detection", [(True, "cml"), (False, "openbabel")])
def test_cml_fractional_positions_use_the_selected_molecules_crystal(named, detection):
    parameters = {"a": 3, "b": 4, "c": 5, "alpha": 90, "beta": 90, "gamma": 120}
    scalars = []
    for key, value in parameters.items():
        unit = "angstrom" if key in ("a", "b", "c") else "degree"
        attrs = f' title="{key}" units="units:{unit}"' if named else ""
        scalars.append(f"<scalar{attrs}>{value}</scalar>")
    if named:
        scalars.reverse()
    record = (
        '<cml><molecule><atom elementType="He"/></molecule>'
        f"<molecule><crystal>{''.join(scalars)}</crystal>"
        '<atomArray><atom id="c" elementType="C" xFract=".5" yFract=".2" zFract=".4"/>'
        '<atom id="o" elementType="O" x3="1.1" y3="0" z3="3.2"/></atomArray>'
        '<bondArray><bond atomRefs2="c o" order="D"/></bondArray></molecule></cml>'
    )
    frame = AutoTextParser(record, parser_detection=detection, only_last_frame=True)[0]
    expected = [[1.1, np.sqrt(0.48), 2], [1.1, 0, 3.2]]
    np.testing.assert_allclose(frame.coords.m_as("angstrom"), expected)
    assert frame.rdmol.GetConformer().Is3D()
    np.testing.assert_allclose(frame.rdmol.GetConformer().GetPositions(), expected)
    assert frame.bonds == [(0, 1, 2, 0)]
    copy = AutoTextParser(frame.format_transform("cml"))[0]
    np.testing.assert_allclose(copy.coords.m_as("angstrom"), expected, atol=1e-5)
    with pytest.raises(ParseError, match="crystal"):
        AutoTextParser(record.replace(">120</scalar>", ">180</scalar>"), only_last_frame=True)


@pytest.mark.parametrize(
    ("row", "issue"),
    [
        ("", "without atoms"),
        ('<atom elementType="Xx"/>', "Invalid CML element"),
        ('<atom elementType="O" xFract=".5" yFract=".2" zFract=".3"/>', "Fractional"),
    ],
)
def test_cml_incomplete_geometry_is_not_silently_replaced(row, issue):
    with pytest.raises(ParseError, match=issue):
        AutoTextParser(f"<molecule>{row}</molecule>", parser_detection="cml")


@pytest.mark.parametrize("text", ["<cml", '<?xml version="1.0"?>\n<molecule id="a"'])
def test_cml_truncated_root_is_a_parse_error(tmp_path, text):
    path = tmp_path / "truncated.cml"
    path.write_text(text, encoding="utf-8")
    with pytest.raises(ParseError, match="Malformed XML"):
        AutoFileParser(path)
    with pytest.raises(ParseError, match="Malformed XML"):
        AutoTextParser(text, parser_detection="cml")
    with pytest.raises(ParseError, match="Malformed XML"):
        cml_reader.read_cml_document(path, ParseOptions())
    with pytest.raises(FormatMismatchError):
        AutoTextParser("<cmlExtra", parser_detection="cml")
