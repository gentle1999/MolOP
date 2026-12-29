import importlib.util
import os
import re
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def _read(rel_path: str) -> str:
    return (ROOT / rel_path).read_text(encoding="utf-8")


def test_package_declares_pep561_typing() -> None:
    assert (ROOT / "src/molop/py.typed").is_file()
    assert '"Typing :: Typed"' in _read("pyproject.toml")


def _load_script_module(rel_path: str):
    path = ROOT / rel_path
    spec = importlib.util.spec_from_file_location(path.stem, path)
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[path.stem] = module
    spec.loader.exec_module(module)
    return module


def _extract_overload_blocks(text: str, function_name: str) -> list[str]:
    pattern = re.compile(
        rf"@overload\n"
        rf"(\s*def\s+{function_name}\([\s\S]*?\)\s*->\s*[\s\S]*?:\n"
        rf"\s*\"\"\"[\s\S]*?\"\"\"\n"
        rf"\s*\.\.\.)",
        re.MULTILINE,
    )
    return pattern.findall(text)


def _extract_class_block(text: str, class_name: str) -> str:
    pattern = re.compile(
        rf"class\s+{class_name}:\n(?P<body>[\s\S]*?)(?=^class\s+|\Z)",
        re.MULTILINE,
    )
    match = pattern.search(text)
    assert match is not None, f"class block not found: {class_name}"
    return match.group("body")


def _extract_docstring(block: str) -> str:
    match = re.search(r'"""([\s\S]*?)"""', block)
    assert match is not None
    return match.group(1)


def _extract_args_names(docstring: str) -> list[str]:
    section = re.search(
        r"\n\s*Parameters\n\s*-+\n(?P<body>[\s\S]*?)(?:\n\s*(?:Format behavior|Renderer docstring|Format-specific parameters|Returns|Source)\n\s*-+|\Z)",
        docstring,
    )
    if section is None:
        return []
    return re.findall(r"^\s*([A-Za-z_][A-Za-z0-9_]*)\s*:", section.group("body"), re.MULTILINE)


def _assert_no_duplicate_doc_args(block: str) -> None:
    names = _extract_args_names(_extract_docstring(block))
    assert len(names) == len(set(names)), f"duplicate Args entries: {names}"


def _assert_sorted_literal_overloads(blocks: list[str], arg_name: str) -> None:
    format_ids: list[str] = []
    for block in blocks:
        match = re.search(rf"{arg_name}:\s*Literal\[\"([^\"]+)\"\]", block)
        if match:
            format_ids.append(match.group(1))
    assert format_ids == sorted(format_ids)


def test_io_stub_overloads_are_sorted_and_have_numpy_parameters() -> None:
    base_model_text = _read("src/molop/io/base_models/_format_transform.pyi")
    for class_name in ("FrameFormatTransformMixin", "FormatTransformMixin"):
        blocks = _extract_overload_blocks(
            _extract_class_block(base_model_text, class_name), "format_transform"
        )
        assert blocks
        _assert_sorted_literal_overloads(blocks, "format")

        literal_blocks = [b for b in blocks if 'format: Literal["' in b]
        assert literal_blocks
        for block in literal_blocks:
            doc = _extract_docstring(block)
            assert re.search(r"\n\s*Parameters\n\s*-+", doc)
            _assert_no_duplicate_doc_args(block)

    batch_blocks = _extract_overload_blocks(
        _read("src/molop/io/_batch_format_transform.pyi"), "format_transform"
    )
    assert batch_blocks
    _assert_sorted_literal_overloads(batch_blocks, "format")

    batch_literal_blocks = [b for b in batch_blocks if 'format: Literal["' in b]
    assert batch_literal_blocks
    for block in batch_literal_blocks:
        doc = _extract_docstring(block)
        assert re.search(r"\n\s*Parameters\n\s*-+", doc)
        _assert_no_duplicate_doc_args(block)


def test_stub_generators_check_mode_is_deterministic() -> None:
    environment = os.environ.copy()
    environment["UV_NO_SYNC"] = "1"
    commands = [
        [
            sys.executable,
            "scripts/generate_chemfile_format_transform_stubs.py",
            "--check",
        ]
    ]
    for command in commands:
        subprocess.run(command, cwd=ROOT, check=True, env=environment)


def test_typing_catalog_generator_discovers_logic_models_recursively() -> None:
    generator = _load_script_module("scripts/generate_io_typing_catalog.py")

    file_exports, frame_exports = generator._discover_exports(ROOT / "src")
    file_modules = {export.module for export in file_exports}
    frame_modules = {export.module for export in frame_exports}

    assert "molop.io.logic.coords.models.XYZFile" in file_modules
    assert "molop.io.logic.gaussian.input.models.GJFFile" in file_modules
    assert "molop.io.logic.gaussian.log.models.G16LogFile" in file_modules
    assert "molop.io.logic.orca.input.models.ORCAInpFile" in file_modules
    assert "molop.io.logic.orca.log.models.ORCALogFile" in file_modules
    assert "molop.io.logic.coords.frame_models.XYZFileFrame" in frame_modules
    assert "molop.io.logic.gaussian.input.frame_models.GJFFileFrame" in frame_modules
    assert "molop.io.logic.gaussian.log.frame_models.G16LogFileFrame" in frame_modules
    assert "molop.io.logic.orca.input.frame_models.ORCAInpFileFrame" in frame_modules
    assert "molop.io.logic.orca.log.frame_models.ORCALogFileFrame" in frame_modules


def test_format_transform_generator_discovers_logic_writers_recursively() -> None:
    generator = _load_script_module("scripts/generate_chemfile_format_transform_stubs.py")

    from molop.io.codecs.catalog import _discover_builtin_codec_module_names

    module_names = set(generator._discover_writer_modules(ROOT, ROOT / "src"))
    assert module_names == set(_discover_builtin_codec_module_names())
    assert "molop.io.logic.coords.models.CMLFile" in module_names
    assert all(module.startswith("molop.io.logic.") for module in module_names)
    assert "molop.io.logic.coords.parsers.OpenBabelFileParser" in module_names
    assert "molop.io.logic.coords.parsers.CMLFileParser" in module_names
    assert "molop.io.logic.vasp.input.models.VASPInputFile" in module_names

    assert "molop.io.logic.coords.models.XYZFile" in module_names
    assert "molop.io.logic.gaussian.input.models.GJFFile" in module_names
    assert "molop.io.logic.gaussian.log.models.G16LogFile" in module_names
    assert "molop.io.logic.orca.input.models.ORCAInpFile" in module_names
    assert "molop.io.logic.orca.log.models.ORCALogFile" in module_names
    assert "molop.io.logic.qminput_models.GJFFile" not in module_names
    assert "molop.io.logic.QM_models.G16LogFile" not in module_names


def test_typing_and_runtime_register_the_same_writer_domains() -> None:
    from molop.io.codec_registry import Registry
    from molop.io.codecs.catalog import load_builtin_codecs

    generator = _load_script_module("scripts/generate_chemfile_format_transform_stubs.py")
    modules = generator._discover_writer_modules(ROOT, ROOT / "src")
    specs = generator._extract_writer_specs(ROOT / "src", modules)
    registry = Registry(autoload_defaults=False)
    load_builtin_codecs(registry)
    assert sorted((s.format_id, s.domain) for s in specs) == sorted(
        (target, spec.domain)
        for target, entries in registry._writers_by_format.items()
        for spec in entries
    )


def test_typing_keeps_separately_registered_writer_domains(tmp_path) -> None:
    generator = _load_script_module("scripts/generate_chemfile_format_transform_stubs.py")
    (tmp_path / "models.py").write_text(
        "def register(registry):\n"
        '    register_writer(registry, "first", domain="file", file_cls=Document, frame_cls=DocRecord)\n'
        '    register_writer(registry, "first", domain="frame", frame_cls=Record)\n'
        '    register_writer(registry, "second", domain="frame", frame_cls=Model)\n',
        encoding="utf-8",
    )
    specs = generator._extract_writer_specs(tmp_path, ["models"])
    assert [(s.format_id, s.domain, s.frame_cls_name) for s in specs] == [
        ("first", "file", "DocRecord"),
        ("first", "frame", "Record"),
        ("second", "frame", "Model"),
    ]
