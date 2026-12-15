from __future__ import annotations

from pathlib import Path

import pytest

import molop.io as io_module
from molop import AutoFileParser
from molop.io.base_models.ChemFile import BaseChemFile
from molop.io.codec_exceptions import FormatMismatchError
from molop.io.FileBatchModelDisk import FileBatchModelDisk


def test_auto_file_parser_returns_a_file_model_with_automatic_detection(tmp_path: Path) -> None:
    source = tmp_path / "water.xyz"
    source.write_text("1\nwater\nH 0.0 0.0 0.0\n", encoding="utf-8")

    parsed = AutoFileParser(source)

    assert isinstance(parsed, BaseChemFile)
    assert not isinstance(parsed, FileBatchModelDisk)
    assert parsed.file_path == str(source.resolve())
    assert parsed.detected_format_id == "xyz"
    assert len(parsed) == 1


def test_auto_file_parser_does_not_construct_the_batch_parser(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    source = tmp_path / "water.xyz"
    source.write_text("1\nwater\nH 0.0 0.0 0.0\n", encoding="utf-8")

    class UnexpectedBatchParser:
        def __init__(self, *_args: object, **_kwargs: object) -> None:
            raise AssertionError("single-file parsing must not construct a batch parser")

    monkeypatch.setattr(io_module, "FileBatchParserDisk", UnexpectedBatchParser)

    parsed = io_module.AutoFileParser(source)
    assert parsed.detected_format_id == "xyz"


def test_auto_file_parser_reports_a_format_mismatch(tmp_path: Path) -> None:
    source = tmp_path / "invalid.xyz"
    source.write_text("this is not an xyz file\n", encoding="utf-8")

    with pytest.raises(FormatMismatchError):
        AutoFileParser(source)


def test_auto_file_parser_checks_content_for_ambiguous_output_suffix() -> None:
    source = Path("tests/test_files/g16irc/irc.out").resolve()

    parsed = AutoFileParser(source, only_last_frame=True)

    assert parsed.detected_format_id == "g16log"
    assert parsed.file_path == str(source)


@pytest.mark.parametrize("name", ["input.XYZ", "input.XyZ"])
def test_auto_and_explicit_readers_accept_uppercase_extensions(tmp_path, name):
    path = tmp_path / name
    path.write_text("1\nsample\nHe 0 0 0\n", encoding="utf-8")
    assert AutoFileParser(path)[0].atoms == [2]
    assert io_module.AutoParser(path, parser_detection=" XYZ ", n_jobs=1)[0][0].atoms == [2]


def test_explicit_unknown_reader_never_falls_back_to_extension(tmp_path):
    path = tmp_path / "test.xyz"
    source = "1\nsample\nHe 0 0 0\n"
    path.write_text(source, encoding="utf-8")
    with pytest.raises(io_module.UnsupportedFormatError):
        AutoFileParser(path, parser_detection="xyz_typo")
    with pytest.raises(io_module.UnsupportedFormatError):
        io_module.AutoTextParser(source, parser_detection="xyz_typo")
    report = io_module.AutoParser(path, parser_detection="xyz_typo", return_report=True, n_jobs=1)
    assert report.outcomes[0].status == "unsupported"
    assert not report.batch


def test_log_skip_matches_configured_path_not_filename_suffix(tmp_path, monkeypatch):
    from molop.config import molopconfig

    source = Path("tests/test_files/g16log/H2O.log").read_bytes()
    names = ["molop.log", "sample-molop.log", "active.log"]
    for name in names:
        (tmp_path / name).write_bytes(source)
    monkeypatch.setattr(molopconfig, "log_file_path", str(tmp_path / "active.log"))
    report = io_module.AutoParser(tmp_path / "*.log", return_report=True, n_jobs=1)
    assert {Path(item.file_path).name: item.status for item in report.outcomes} == {
        "active.log": "skipped",
        "molop.log": "ok",
        "sample-molop.log": "ok",
    }
