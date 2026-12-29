import subprocess
import sys

import pytest


@pytest.mark.parametrize("domain", ["disk", "text", "bytes"])
@pytest.mark.parametrize(
    "case,expected",
    [
        ("plain", ["first"]),
        ("confirmed", ["second"]),
        ("deferred", ["first", "second"]),
        ("fallback", ["first"]),
        ("explicit", ["first"]),
    ],
)
def test_reader_controls_automatic_detection(monkeypatch, tmp_path, domain, case, expected):
    from molop import AutoBytesParser, AutoFileParser, AutoTextParser
    from molop.io import codec_registry
    from molop.io.codec_types import ReaderDetection

    # Use a real parser behind both plugin IDs to exercise all three public paths.
    xyz = codec_registry.select_reader("example.xyz", hint_format="xyz")[0]
    registry = codec_registry.Registry(autoload_defaults=False)
    monkeypatch.setattr(codec_registry, "default_registry", registry)
    calls = []
    probes = []
    text = "1\nheader\nHe 0 0 0\n"

    class Reader:
        extensions = frozenset({".xyz"})

        def __init__(self, fmt, priority):
            self.format_id = fmt
            self.priority = priority

        def read(self, path, **kwargs):
            calls.append(self.format_id)
            return xyz.read(path, **kwargs)

        def read_text(self, source, **kwargs):
            calls.append(self.format_id)
            return xyz.read_text(source, **kwargs)

        def read_bytes(self, source, **kwargs):
            calls.append(self.format_id)
            return xyz.read_bytes(source, **kwargs)

    def confirm(header):
        probes.append(header)
        return case in {"confirmed", "explicit"}

    first = Reader("first", 100)
    first.detection = ReaderDetection(defer_result=lambda value: case in {"deferred", "fallback"})
    registry.register_reader(first)
    registry.register_reader_factory(
        lambda: Reader("second", 1),
        format_id="second",
        extensions={".xyz"},
        priority=1,
        detection=ReaderDetection(confirm_header=confirm, fallback_only=case == "fallback"),
    )
    detection = "first" if case == "explicit" else "auto"
    raw = text.replace("\n", "\r\n").encode("utf-8-sig")
    if domain == "disk":
        path = tmp_path / "input.xyz"
        path.write_bytes(raw)
        job = AutoFileParser(path, parser_detection=detection)
    elif domain == "text":
        job = AutoTextParser(text, parser_detection=detection)
    else:
        job = AutoBytesParser(raw, parser_detection=detection)
    assert job[0].atoms == [2]
    assert calls == expected
    assert probes == ([] if case == "explicit" else [text])


def test_header_confirmation_is_lazy_bounded_and_shared_by_candidates():
    from molop.io.codec_registry import Registry, confirmed_format
    from molop.io.codec_types import ReaderDetection

    def unused():
        pytest.fail("Checking reader declarations must not construct a parser")

    reg = Registry(autoload_defaults=False)
    reg.register_reader_factory(unused, format_id="ordinary", extensions=[".x"])
    reg.register_reader_factory(unused, format_id="other", extensions=[".x"])
    assert confirmed_format(reg.select_reader("source.x"), unused) is None
    attempts = []

    def broken(header):
        attempts.append(header)
        raise ValueError("inconclusive header")

    for name, probe in (("broken", broken), ("decisive", lambda header: header == "example")):
        reg.register_reader_factory(
            unused,
            format_id=name,
            extensions=[".x"],
            detection=ReaderDetection(confirm_header=probe),
        )
    prefixes = iter(["example"])
    assert confirmed_format(reg.select_reader("source.x"), prefixes.__next__) == "decisive"
    assert attempts == ["example"]


def test_unmatched_memory_reader_requires_its_own_confirmed_header():
    from molop.io.codec_registry import Registry
    from molop.io.codec_types import ReaderDetection

    registry = Registry(autoload_defaults=False)

    def unused():
        pytest.fail("Header detection must not instantiate a parser")

    registry.register_reader_factory(
        unused,
        format_id="named",
        extensions=[".x"],
        detection=ReaderDetection(confirm_header=lambda text: text.startswith("named")),
    )
    registry.register_unmatched_reader(
        unused,
        format_id="fallback",
        detection=ReaderDetection(confirm_header=lambda text: text.endswith("tagged")),
    )
    readers = registry.select_memory_reader()
    assert [r.format_id for r in readers] == ["named"]
    assert not registry.confirmed_memory_readers(readers, lambda: "plain")
    for text, expected in [("named and tagged", "named"), ("tagged", "fallback")]:
        prefixes = iter([text])
        (chosen,) = registry.confirmed_memory_readers(readers, prefixes.__next__)
        assert chosen.format_id == expected


def test_writer_declarations_follow_the_selected_codec_and_domain():
    from molop.io.codec_exceptions import (
        ConversionError,
        MissingExportData,
        MissingOptionalDependencyError,
    )
    from molop.io.codec_registry import Registry
    from molop.io.codec_types import StructureLevel
    from molop.io.codecs.writer_requirements import ATOMS, GRAPH, WriterMode
    from molop.io.export_report import collect_writer_diagnostics
    from molop.io.logic.coords.frame_models.XYZFileFrame import XYZFileFrameMemory

    class Legacy:
        # Using a built-in class for rendering does not opt a plugin into its options.
        frame_cls = XYZFileFrameMemory

        def write(self, value, *, label="old", **kwargs):
            return label, kwargs

    class Declared(Legacy):
        writer_requirements = (WriterMode("sites", (ATOMS,), required_args=("label",)),)

    class Graph(Legacy):
        accepts_frame_data = True
        writer_requirements = (WriterMode("molecule", (GRAPH,), extra_args=("style",)),)

        def write(self, value, **kwargs):
            if value is None:
                raise ConversionError("Cannot form a graph")
            return super().write(value, **kwargs)

    def unavailable():
        raise MissingOptionalDependencyError("optional codec")

    reg = Registry(autoload_defaults=False)
    for factory, domain, level, priority in (
        (Legacy, "file", StructureLevel.COORDS, 1),
        (Declared, "frame", StructureLevel.COORDS, 1),
        (Graph, "frame", StructureLevel.GRAPH, 2),
        (unavailable, "frame", StructureLevel.GRAPH, 3),
    ):
        reg.register_writer_factory(
            factory, format_id="custom", domain=domain, required_level=level, priority=priority
        )
    assert reg.get_writer_requirements("custom") == ()
    assert reg.write("custom", object(), own_option=True) == ("old", {"own_option": True})
    assert reg.get_writer_requirements(" CUSTOM ", domain="frame") == Graph.writer_requirements
    assert reg.write_frame("custom", object(), style="short") == ("old", {"style": "short"})
    with pytest.raises(TypeError, match="label"):
        reg.write_frame("custom", object(), label="bad")
    assert (
        reg.get_writer_requirements("custom", domain="frame", graph_policy="coords")
        == Declared.writer_requirements
    )
    with pytest.raises(MissingExportData) as exc:
        reg.write_frame("custom", object(), graph_policy="coords")
    assert exc.value.fields == ("label",)
    assert reg.write_frame("custom", object(), graph_policy="coords", label="text") == ("text", {})
    with collect_writer_diagnostics() as diagnostics, pytest.raises(MissingExportData):
        reg.write_frame("custom", None)
    assert tuple(diagnostics.modes) == Declared.writer_requirements


@pytest.mark.parametrize(
    "module",
    [
        "molop.io.codec_registry",
        "molop.io.codecs",
        "molop.io.codecs.writer_requirements",
        "molop.io.codecs._shared.frame_data",
    ],
)
def test_import_defers_codec_loading_and_plugin_discovery(module: str) -> None:
    subprocess.run(
        [
            sys.executable,
            "-c",
            """
import importlib
import sys
from unittest.mock import patch

with patch("importlib.metadata.entry_points") as discover:
    importlib.import_module(sys.argv[1])
    # Pydantic can query its own plugin group while defining BaseModels.
    # Still reject both unfiltered discovery and any MolOP codec lookup.
    for lookup in discover.call_args_list:
        assert lookup.kwargs.get("group") == "pydantic", lookup

for name in ("catalog", "cml_codec", "openbabel_reader", "builtin_readers", "builtin_writers"):
    assert f"molop.io.codecs.{name}" not in sys.modules, name
""",
            module,
        ],
        check=True,
    )


def test_discovery_defers_format_schemas_until_first_use(tmp_path):
    # Run in a fresh interpreter so earlier parses cannot warm the schema cache.
    path = tmp_path / "helium.xyz"
    path.write_text("1\nhelium\nHe 0 0 0\n")
    subprocess.run(
        [
            sys.executable,
            "-c",
            """
import sys
from molop import AutoFileParser
from molop.io.codec_registry import get_supported_writer_formats
from molop.io.logic.coords.frame_models.XYZFileFrame import XYZFileFrameDisk
from molop.io.logic.coords.frame_parsers.XYZFileFrameParser import XYZFileFrameParserDisk
from molop.io.logic.coords.models.XYZFile import XYZFileDisk
from molop.io.logic.coords.parsers.XYZFileParser import XYZFileParserDisk
from molop.io.logic.gaussian.log.frame_models.G16LogFileFrame import G16LogFileFrameDisk

assert "xyz" in get_supported_writer_formats()
xyz = (XYZFileDisk, XYZFileFrameDisk, XYZFileParserDisk, XYZFileFrameParserDisk)
assert not any(model.__pydantic_complete__ for model in xyz)
assert AutoFileParser(sys.argv[1])[0].atoms == [2]
assert all(model.__pydantic_complete__ for model in xyz)
assert not G16LogFileFrameDisk.__pydantic_complete__
""",
            str(path),
        ],
        check=True,
    )


def test_reader_selection_deduplicates_hints_and_breaks_ties_by_registration_order() -> None:
    from dataclasses import dataclass
    from pathlib import Path
    from typing import Any

    from molop.io.codec_registry import Registry
    from molop.io.codec_types import ParseResult, StructureLevel

    @dataclass
    class DummyReader:
        format_id: str
        extensions: frozenset[str]
        priority: int

        def read(self, path: str | Path, **kwargs: Any) -> ParseResult[object]:
            return ParseResult(
                value=object(),
                level=StructureLevel.COORDS,
                detected_format=self.format_id,
            )

    reg = Registry(autoload_defaults=False)

    @reg.reader_factory(format_id="a", extensions={".x"}, priority=0)
    def make_a():
        return DummyReader("a", frozenset({".x"}), 0)

    assert [c.format_id for c in reg.select_reader("file.x", hint_format="a")] == ["a"]

    @reg.reader_factory(format_id="b", extensions={".x"}, priority=0)
    def make_b():
        return DummyReader("b", frozenset({".x"}), 0)

    codecs = reg.select_reader("file.x")
    assert [c.format_id for c in codecs] == ["a", "b"]


def test_default_activation_discovers_plugins_only_once() -> None:
    from unittest.mock import patch

    from molop.io.codec_registry import Registry

    registry = Registry()
    with patch("importlib.metadata.entry_points") as discover:
        discover.return_value.select.return_value = []
        registry.ensure_default_codecs_registered()
        before = sum(len(readers) for readers in registry._readers_by_format.values())
        assert before > 0
        registry.ensure_default_codecs_registered()

    discover.assert_called_once_with()
    discover.return_value.select.assert_called_once_with(group="molop.codecs")
    assert sum(len(readers) for readers in registry._readers_by_format.values()) == before


def test_lazy_registry_can_be_sent_to_a_worker_before_activation():
    import pickle

    from molop.io.codec_registry import Registry

    original = Registry()
    worker = pickle.loads(pickle.dumps(original))
    assert "sdf" in worker.get_supported_writer_formats()
    assert original._readers_by_format == {}
    assert original.get_supported_writer_formats() == worker.get_supported_writer_formats()


def test_catalog_builtin_scan_orders_and_dedups(monkeypatch) -> None:
    from molop.io.codec_registry import Registry
    from molop.io.codecs import catalog

    calls: list[str] = []

    monkeypatch.setattr(
        catalog,
        "_discover_builtin_codec_module_names",
        lambda: [
            "molop.io.codecs.readers.b",
            "molop.io.codecs.readers.a",
            "molop.io.codecs.readers.b",
        ],
    )
    monkeypatch.setattr(catalog, "_register_module_codecs", lambda name, reg: calls.append(name))

    reg = Registry(autoload_defaults=False)
    catalog.load_builtin_codecs(reg)
    assert calls == ["molop.io.codecs.readers.a", "molop.io.codecs.readers.b"]


def test_catalog_builtin_scan_discovers_logic_recursively() -> None:
    from molop.io.codecs import catalog

    module_names = catalog._discover_builtin_codec_module_names()

    assert "molop.io.logic.coords.parsers.XYZFileParser" in module_names
    assert "molop.io.logic.gaussian.input.parsers.GJFFileParser" in module_names
    assert "molop.io.logic.gaussian.log.parsers.G16LogFileParser" in module_names
    assert "molop.io.logic.orca.input.parsers.ORCAInpFileParser" in module_names
    assert "molop.io.logic.orca.log.parsers.ORCALogFileParser" in module_names
    assert "molop.io.logic.gaussian.input.models.GJFFile" in module_names
    assert "molop.io.logic.gaussian.log.models.G16LogFile" in module_names
    assert all(not part.startswith("_") for name in module_names for part in name.split("."))
    assert "molop.io.logic.coords.models.CMLFile" in module_names
    assert "molop.io.codecs.cml_codec" not in module_names
    assert "molop.io.logic.coords.parsers.CMLFileParser" in module_names
    assert "molop.io.logic.coords.parsers.OpenBabelFileParser" in module_names
    for name in module_names:
        assert name.startswith("molop.io.logic."), name
        _, role, module = name.rsplit(".", 2)
        assert (role == "models" and module.endswith("File")) or (
            role == "parsers" and module.endswith("FileParser")
        ), name


def test_catalog_builtin_scan_missing_register_fails(monkeypatch) -> None:
    import pytest

    from molop.io.codec_registry import Registry
    from molop.io.codecs import catalog

    monkeypatch.setattr(catalog, "_discover_builtin_codec_module_names", lambda: ["x.y.z"])
    monkeypatch.setattr(
        catalog,
        "_register_module_codecs",
        lambda name, reg: (_ for _ in ()).throw(AttributeError("no register")),
    )

    reg = Registry(autoload_defaults=False)
    with pytest.raises(AttributeError):
        catalog.load_builtin_codecs(reg)


def test_catalog_plugins_sorted_and_warn_on_failure(monkeypatch) -> None:
    import pytest

    from molop.io.codec_registry import Registry
    from molop.io.codecs import catalog

    events: list[str] = []

    def _make_register(label: str):
        def register(reg):
            events.append(f"register:{label}")

        return register

    class _EP:
        def __init__(self, name: str, value: str, register):
            self.name = name
            self.value = value
            self._register = register

        def load(self):
            events.append(f"load:{self.name}")
            return self._register

    class _BadEP:
        name = "bad"
        value = "oops"

        def load(self):
            raise RuntimeError("boom")

    monkeypatch.setattr(
        catalog,
        "_iter_entry_points",
        lambda group: [
            _EP("b", "2", _make_register("b")),
            _BadEP(),
            _EP("a", "1", _make_register("a")),
        ],
    )

    reg = Registry(autoload_defaults=False)
    with pytest.warns(catalog.CodecPluginWarning):
        catalog.load_plugin_codecs(reg)

    assert events == ["load:a", "register:a", "load:b", "register:b"]


def test_new_registries_are_independent_even_if_python_reuses_an_address(monkeypatch):
    from molop.io.codec_registry import Registry
    from molop.io.codecs import catalog, openbabel_reader

    # Simulate reuse deterministically, without relying on any Python allocator.
    for module in (catalog, openbabel_reader):
        monkeypatch.setattr(module, "id", lambda _: 7, raising=False)
    plugins = []
    monkeypatch.setattr(catalog, "_load_plugins_from_entry_points", plugins.append)
    one, two = Registry(), Registry()
    for registry in (one, two):
        assert "sdf" in registry.get_supported_writer_formats()
        assert registry.select_reader("unmatched.unknown")[-1].format_id == "openbabel"
        assert len(registry.select_reader("m.xyz", hint_format="xyz")) == 1
    assert plugins == [one, two]


def test_concurrent_activation_and_reentrant_plugin_query(monkeypatch):
    from concurrent.futures import ThreadPoolExecutor
    from threading import Barrier
    from time import sleep

    from molop.io.codec_registry import Registry
    from molop.io.codecs import catalog

    gate = Barrier(6)
    plugins = []
    scans = []
    discover = catalog._discover_builtin_codec_module_names

    def slow_discovery():
        scans.append(1)
        sleep(0.02)
        return discover()

    def plugin(registry):
        plugins.append(registry)
        if len(plugins) == 1:
            assert "sdf" in registry.get_supported_writer_formats()

    monkeypatch.setattr(catalog, "_discover_builtin_codec_module_names", slow_discovery)
    monkeypatch.setattr(catalog, "_load_plugins_from_entry_points", plugin)
    registry = Registry()

    def load(_):
        gate.wait(timeout=10)
        return len(registry.select_reader("m.xyz", hint_format="xyz"))

    with ThreadPoolExecutor(max_workers=6) as pool:
        assert list(pool.map(load, range(6))) == [1] * 6
    assert scans == [1] and plugins == [registry]


def test_builtin_registration_failure_can_retry_without_duplicate_codecs(monkeypatch):
    from molop.io.codec_registry import Registry
    from molop.io.codecs import catalog

    registry = Registry()
    catalog_register = catalog._register_module_codecs
    last_module = max(catalog._discover_builtin_codec_module_names())

    def fail_after_register(module, reg):
        catalog_register(module, reg)
        if module == last_module:
            assert reg._unmatched_reader is not None
            raise RuntimeError("late registration failure")

    with monkeypatch.context() as context:
        context.setattr(catalog, "_register_module_codecs", fail_after_register)
        with pytest.raises(RuntimeError, match="late registration failure"):
            registry.ensure_default_codecs_registered()
    assert not registry._readers_by_format and not registry._writers_by_format
    assert registry._unmatched_reader is None
    assert len(registry.select_reader("m.xyz", hint_format="xyz")) == 1
    assert registry.select_reader("unmatched.unknown")[-1].format_id == "openbabel"


def test_failed_entry_point_does_not_leave_partial_readers_or_writers(monkeypatch):
    from types import SimpleNamespace

    from molop.io.codec_registry import Registry
    from molop.io.codec_types import StructureLevel
    from molop.io.codecs import catalog

    def add(registry, name):
        registry.register_reader_factory(
            format_id=name, extensions={"." + name}, factory=lambda: None, fallback=True
        )
        registry.register_writer_factory(
            format_id=name, required_level=StructureLevel.COORDS, factory=lambda: None
        )

    def broken(registry):
        add(registry, "partial")
        raise ValueError("bad plugin")

    registry = Registry(autoload_defaults=False)
    add(registry, "existing")
    eps = [
        SimpleNamespace(name="bad", value="bad", load=lambda: broken),
        SimpleNamespace(name="ok", value="ok", load=lambda: lambda reg: add(reg, "good")),
    ]
    monkeypatch.setattr(catalog, "_iter_entry_points", lambda group: eps)
    with pytest.warns(catalog.CodecPluginWarning, match="bad plugin"):
        catalog.load_plugin_codecs(registry)
    assert registry.get_supported_writer_formats() == ["existing", "good"]
    assert set(registry._readers_by_format) == {"existing", "good"}
    assert ".partial" not in registry._readers_by_extension
    assert {spec.format_id for spec in registry._fallback_readers} == {"existing", "good"}
