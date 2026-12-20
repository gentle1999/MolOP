import subprocess
import sys

import pytest


@pytest.mark.parametrize("module", ["molop.io.codec_registry", "molop.io.codecs"])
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


def test_registry_deterministic_order_same_priority() -> None:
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

    @reg.reader_factory(format_id="b", extensions={".x"}, priority=0)
    def make_b():
        return DummyReader("b", frozenset({".x"}), 0)

    codecs = reg.select_reader("file.x")
    assert [c.format_id for c in codecs] == ["a", "b"]


def test_select_reader_dedup_hint_and_extension() -> None:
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

    @reg.reader_factory(format_id="foo", extensions={".x"}, priority=0)
    def make_foo():
        return DummyReader("foo", frozenset({".x"}), 0)

    codecs = reg.select_reader("file.x", hint_format="foo")
    assert len(codecs) == 1
    assert codecs[0].format_id == "foo"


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
    monkeypatch.setattr(
        catalog, "_register_openbabel_fallback", lambda reg: calls.append("openbabel")
    )

    reg = Registry(autoload_defaults=False)
    catalog.load_builtin_codecs(reg)
    assert calls == ["molop.io.codecs.readers.a", "molop.io.codecs.readers.b", "openbabel"]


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
    assert all(name.rsplit(".", 1)[-1].endswith(("File", "FileParser")) for name in module_names)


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
        assert registry._openbabel_fallback_factory is not None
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
    catalog_register = catalog._register_openbabel_fallback

    def fail_after_register(reg):
        catalog_register(reg)
        raise RuntimeError("late registration failure")

    with monkeypatch.context() as context:
        context.setattr(catalog, "_register_openbabel_fallback", fail_after_register)
        with pytest.raises(RuntimeError, match="late registration failure"):
            registry.ensure_default_codecs_registered()
    assert not registry._readers_by_format and not registry._writers_by_format
    assert registry._openbabel_fallback_factory is None
    assert len(registry.select_reader("m.xyz", hint_format="xyz")) == 1
    assert registry._openbabel_fallback_factory is not None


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
