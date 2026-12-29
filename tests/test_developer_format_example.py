"""Keep the developer pages and the runnable four-module format in sync."""

import re
import sys
from importlib.metadata import EntryPoint
from pathlib import Path
from textwrap import dedent

import numpy as np
import pytest
from _helpers_export import Frame

from molop import AutoFileParser, AutoTextParser
from molop.io import codec_registry
from molop.io.codec_exceptions import FormatMismatchError, ParseError
from molop.io.codecs import catalog
from molop.io.codecs._shared.writer_helpers import FileRendererWriter, FrameRendererWriter
from molop.unit import atom_ureg


if sys.version_info >= (3, 11):
    import tomllib
else:
    import tomli as tomllib


ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "docs/assets/examples/molop-myfmt"
PACKAGE = EXAMPLE / "src/molop_myfmt"
MODULES = {
    "frame_model": "frame_models/MyFmtFileFrame.py",
    "frame_parser": "frame_parsers/MyFmtFileFrameParser.py",
    "file_model": "models/MyFmtFile.py",
    "file_parser": "parsers/MyFmtFileParser.py",
}


@pytest.fixture
def registry(monkeypatch):
    """Load the documented entry point without installing it into the user's registry."""
    project = tomllib.loads((EXAMPLE / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    group = "molop.codecs"
    entry = EntryPoint(name="myfmt", group=group, value=project["entry-points"][group]["myfmt"])
    monkeypatch.setattr(sys, "dont_write_bytecode", True)
    monkeypatch.syspath_prepend(str(EXAMPLE / "src"))
    monkeypatch.setattr(catalog, "_iter_entry_points", lambda g: [entry] if g == group else [])
    registry = codec_registry.Registry()
    monkeypatch.setattr(codec_registry, "default_registry", registry)
    registry.ensure_default_codecs_registered()
    return registry


@pytest.mark.parametrize("lang", ("zh", "en"))
def test_developer_pages_use_one_format_package(lang):
    developer = ROOT / "docs" / lang / "developer"
    overview = (developer / "index.md").read_text(encoding="utf-8")
    contracts = {
        name: (developer / f"contracts/{name}.md").read_text(encoding="utf-8")
        for name in ("model", "parser")
    }
    nav = (ROOT / "mkdocs.yml").read_text(encoding="utf-8")
    plugin = (developer / "extensions/plugins.md").read_text(encoding="utf-8")
    for role, module in MODULES.items():
        kind = role.split("_")[-1]
        target = f"contracts/{kind}.md"
        assert f"developer/{target}" in nav
        assert f"{target}#{role})" in overview
        assert f"{target}#{role})" in plugin
        assert f"{{ #{role} }}" in contracts[kind]
        other = contracts["parser" if kind == "model" else "model"]
        assert f"({kind}.md#{role})" in other
        assert f'--8<-- "{(PACKAGE / module).relative_to(ROOT).as_posix()}"' not in other
        assert module in plugin
        assert (PACKAGE / module).is_file()
    for page, paths in (
        *(
            (page, [PACKAGE / name for role, name in MODULES.items() if role.endswith(kind)])
            for kind, page in contracts.items()
        ),
        (
            plugin,
            [
                EXAMPLE / "pyproject.toml",
                PACKAGE / "__init__.py",
                PACKAGE / "_requirements.py",
                PACKAGE / "_diagnostics.py",
            ],
        ),
    ):
        for path in paths:
            assert f'--8<-- "{path.relative_to(ROOT).as_posix()}"' in page
        assert not re.search(r"\bMyFmt(?:Reader|Writer)\b|\b(?:reader|writer)\.py\b", page)


@pytest.mark.parametrize("lang", ("zh", "en"))
def test_documented_round_trip_uses_registered_models(registry, lang, capsys, tmp_path):
    page = ROOT / "docs" / lang / "developer/extensions/plugins.md"
    section = page.read_text(encoding="utf-8").split("{ #roundtrip }", 1)[1].split("\n## ", 1)[0]
    (example,) = re.findall(r"^```python\n(.*?)^```$", section, re.MULTILINE | re.DOTALL)
    (output,) = re.findall(r"^    ```text\n(.*?)^    ```$", section, re.MULTILINE | re.DOTALL)
    scope = {}
    exec(compile(example, str(page), "exec"), scope)
    assert capsys.readouterr().out == dedent(output)
    restored = scope["restored"]
    assert type(restored).__name__ == "MyFmtFileMemory"
    assert type(restored[0]).__name__ == "MyFmtFileFrameMemory"
    assert scope["check"].writer_modes == ("positions",)
    assert isinstance(registry.resolve_writer("myfmt"), FileRendererWriter)
    assert isinstance(registry.resolve_writer("myfmt", domain="frame"), FrameRendererWriter)

    path = tmp_path / "test.myfmt"
    path.write_bytes(dedent(output).replace("\n", "\r\n").encode())
    file = AutoFileParser(path, capture_source_evidence=True)
    assert type(file).__name__ == "MyFmtFileDisk"
    assert type(file[0]).__name__ == "MyFmtFileFrameDisk"
    assert file.detected_format_id == "myfmt"
    assert file.format_transform("myfmt", frame=[1, 0], embed_in_one_file=False) == [
        restored[i].format_transform("myfmt") for i in (1, 0)
    ]


def test_example_validates_fields_and_refreshes_a_borrowed_frame(registry):
    frame = Frame(atom_symbols=["He"])
    assert frame.check_export("myfmt").missing == ("coords",)
    frame.coords = np.array([[0, 0, 0.1]]) * atom_ureg.nanometer
    check = frame.check_export("myfmt")
    assert check.ok and check.value is None
    assert frame.format_transform(check) == "MYFMT\n2 0.0 0.0 1.0"
    frame.atoms = [1]
    assert frame.format_transform(check) == "MYFMT\n1 0.0 0.0 1.0"
    frame.charge = 1
    frame.multiplicity = 2
    report = frame.format_transform(check, return_report=True)
    assert report.warnings[0].fields == ("charge", "multiplicity")


def test_example_distinguishes_mismatch_from_malformed_frames(registry):
    with pytest.raises(FormatMismatchError):
        AutoTextParser("OTHER\n1 0 0 0", parser_detection="myfmt")
    for bad in ("", "1 0 0", "999 0 0 0", "1 0 0 nan", "1 0 0 0\nMYFMT\n"):
        with pytest.raises(ParseError):
            AutoTextParser(f"MYFMT\n{bad}", parser_detection="myfmt")
