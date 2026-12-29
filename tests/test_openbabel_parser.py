"""The unmatched reader uses the same parser adapter as named formats."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from molop import AutoBytesParser, AutoFileParser, AutoTextParser
from molop.io.codec_registry import Registry
from molop.io.codecs import openbabel_reader
from molop.io.codecs._shared.reader_helpers import ParserDiskReader
from molop.io.codecs.catalog import load_builtin_codecs
from molop.io.logic.coords.frame_models.OpenBabelFileFrame import (
    OpenBabelFileFrameDisk,
    OpenBabelFileFrameMemory,
)
from molop.io.logic.coords.frame_models.XYZFileFrame import XYZFileFrameDisk
from molop.io.logic.coords.models.OpenBabelFile import OpenBabelFileDisk, OpenBabelFileMemory
from molop.io.logic.coords.models.XYZFile import XYZFileDisk
from molop.io.logic.coords.parsers import OpenBabelFileParser


def test_legacy_fallback_registration_and_catalog_share_one_adapter():
    registry = Registry(autoload_defaults=False)
    openbabel_reader.register_openbabel_fallback_reader(registry)
    (first,) = registry.select_reader("sample.unknown")
    load_builtin_codecs(registry)
    openbabel_reader.register(registry)
    assert registry.select_reader("sample.unknown") == (first,)
    assert "openbabel" not in registry._readers_by_format
    assert "openbabel" not in registry._writers_by_format
    assert first.format_id == "openbabel"
    adapter = first._factory()
    assert type(adapter) is ParserDiskReader
    assert adapter.parser_cls is OpenBabelFileParser.OpenBabelFileParserDisk
    assert adapter.memory_parser_cls is OpenBabelFileParser.OpenBabelFileParserMemory
    assert adapter == openbabel_reader._OpenBabelFallbackReader()


@pytest.mark.parametrize("last", (False, True))
def test_selected_record_and_state_survive_all_storage_paths(tmp_path, last):
    path = tmp_path / "atoms.unknown"
    text = "1\nfirst\nHe 0 0 0\n1\nlast\nNe 0 0 2\n"
    path.write_text(text, encoding="utf-8")
    adapter = Registry().select_reader(path)[0]
    kwargs = {"only_last_frame": last, "total_charge": 1, "total_multiplicity": 2}
    disk = adapter.read(path, **kwargs)
    assert type(disk.value) is OpenBabelFileDisk
    assert type(disk.value[0]) is OpenBabelFileFrameDisk
    assert isinstance(disk.value, XYZFileDisk)
    assert isinstance(disk.value[0], XYZFileFrameDisk)
    assert disk.value.file_size == path.stat().st_size
    path.unlink()
    loaded = [
        adapter.read_text(text, capture_source_evidence=True, **kwargs),
        adapter.read_bytes(text.encode(), capture_source_evidence=True, **kwargs),
    ]
    options = dict(parser_detection="openbabel", capture_source_evidence=True, **kwargs)
    for parsed, result in zip(
        (AutoTextParser(text, **options), AutoBytesParser(text.encode(), **options)),
        loaded,
        strict=True,
    ):
        assert type(parsed) is type(result.value) is OpenBabelFileMemory
        assert parsed.source_format == result.detected_format
        assert parsed[0].file_frame_index == int(last)
        assert parsed[0].frame_content == result.value[0].frame_content
        assert parsed.format_transform("xyz") == disk.value.format_transform("xyz")
        assert type(result.value[0]) is OpenBabelFileFrameMemory
        assert result.value[0].file_frame_index == int(last)
        assert result.value.source_segments[0].captured_frame_indices == [int(last)]
        assert result.value.source_segments[0].frame_count == 2
        assert not result.value.source_complete
    for result in (disk, *loaded):
        file = result.value
        assert result.detected_format == file.source_format == "xyz"
        assert len(file) == 1 and file[0]._source_frame_index == int(last)
        assert file[0].atoms == ([10] if last else [2])
        np.testing.assert_allclose(file[0].coords.m_as("angstrom"), [[0, 0, 2 if last else 0]])
        assert (file.charge, file.multiplicity) == (file[0].charge, file[0].multiplicity) == (1, 2)
        assert file.format_transform("xyz") == disk.value.format_transform("xyz")


def test_path_based_plugins_can_stream_binary_input_without_decoding(tmp_path, monkeypatch):
    from openbabel import pybel

    path = tmp_path / "record.bin"
    path.write_bytes(b"\xff\xfe\xff")
    backend = pybel.readstring("xyz", "1\nfirst\nNe 1 2 3\n")
    calls = []

    def stream(fmt, source):
        calls.append((fmt, Path(source)))
        yield backend
        pytest.fail("Default selection must stop at the first molecule")

    def unexpected(*args, **kwargs):
        pytest.fail("A native input plugin should own its stream")

    monkeypatch.setattr(OpenBabelFileParser, "_candidate_formats", lambda _: ["binary-plugin"])
    monkeypatch.setattr(pybel, "readfile", stream)
    monkeypatch.setattr(Path, "read_bytes", unexpected)
    file = AutoFileParser(path)
    assert file.detected_format_id == "binary-plugin"
    assert calls == [("binary-plugin", path)]
    assert file[0].atoms == [10]
    assert file.file_size == 3


@pytest.mark.parametrize("fmt", ["smi", "sdf", "cml"])
def test_loaded_record_uses_original_source_boundaries(fmt):
    if fmt == "smi":
        first, second = "[He] first\n\n", "[Ne] last\n"
    elif fmt == "sdf":
        first = AutoTextParser("1\nfirst\nHe 0 0 0\n").format_transform("sdf")
        second = AutoTextParser("1\nlast\nNe 0 0 2\n").format_transform("sdf")
    else:
        first = '<cml><molecule><atomArray><atom id="a" elementType="He"/></atomArray></molecule>\n'
        second = '<molecule><atomArray><atom id="b" elementType="Ne"/></atomArray></molecule></cml>'
    text = (first + second).replace("\n", "\r\n")
    parsed = AutoTextParser(
        text,
        parser_detection="openbabel",
        only_last_frame=True,
        capture_source_evidence=True,
        release_file_content=False,
    )
    assert parsed.source_format == fmt
    assert parsed[0].atoms == [10]
    assert parsed[0].file_frame_index == parsed[0]._source_frame_index == 1
    assert parsed[0].frame_content == second.replace("\n", "\r\n")
    assert parsed.source_segments[0].captured_frame_indices == [1]
    assert parsed.source_segments[0].frame_count == 2
