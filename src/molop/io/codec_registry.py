"""Deterministic registry for IO reader/writer codecs.

Design goals:
- Deterministic precedence: sort by priority (desc), then registration order.
- Lazy activation: built-in codecs are registered only when first needed.
- Lazy instantiation: codecs are registered as factories and instantiated only when used.
"""

from __future__ import annotations

import inspect
import re
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass, replace
from pathlib import Path
from threading import RLock
from types import UnionType
from typing import Any, Literal, TypeVar, Union, cast, get_args, get_origin, get_type_hints

from molgr.config import CONFIG as MOLGR_CONFIG

from molop.config import molopconfig, moloplogger
from molop.io._output_paths import OutputLayout, WriterDestination
from molop.io.codec_exceptions import (
    ConversionError,
    MissingExportData,
    MissingOptionalDependencyError,
    UnsupportedFormatError,
)
from molop.io.codec_types import (
    ExportValue,
    FileBundle,
    GraphPolicy,
    MemoryReaderCodec,
    ParseResult,
    ReaderCodec,
    ReaderDetection,
    StructureLevel,
    WriterCodec,
    WriterDomain,
    WriterPlan,
    boolean_option,
    reader_filename_keys,
)
from molop.io.codecs._export.prepared import (
    immediately_rendering,
    observe_writer_dependencies,
    render_immediately,
    writer_preparation,
)
from molop.io.codecs._export.records import bind_record_cache
from molop.io.codecs._shared.export_diagnostics import ExportCheck
from molop.io.codecs.writer_requirements import WriterMode, declared_modes, requests_graph
from molop.io.export_report import declare_writer_modes
from molop.structure.topology_reconstruction import (
    config_for_policy,
    reconstruct_single_topology,
    xyz_to_rdmol,
)


ReaderFactory = Callable[[], ReaderCodec]
WriterFactory = Callable[[], WriterCodec]
_DEFAULT_DETECTION = ReaderDetection()

MAX_FALLBACK_READERS = 3
_PARAMETER_DOC_RE = re.compile(r"^([A-Za-z_]\w*)\s*(?:\([^)]*\))?\s*:\s*(.*)$")
_NUMPY_PARAMETER_DOC_RE = re.compile(r"^([A-Za-z_]\w*)\s*:\s*(.*)$")
_DEFAULT_SENTENCE_RE = re.compile(r"\s*Defaults? to .*$", re.IGNORECASE)


@dataclass(frozen=True, slots=True)
class _ReaderSpec:
    format_id: str
    extensions: tuple[str, ...]
    priority: int
    factory: ReaderFactory
    order: int
    detection: ReaderDetection


@dataclass(frozen=True, slots=True)
class _WriterSpec:
    format_id: str
    required_level: StructureLevel
    domain: WriterDomain
    default_graph_policy: GraphPolicy
    priority: int
    factory: WriterFactory
    order: int


@dataclass(frozen=True, slots=True)
class WriterOptionSpec:
    name: str
    option: str
    value_candidates: tuple[str, ...] = ()
    takes_value: bool = True
    supports_no: bool = False
    help: str = ""
    value_kinds: tuple[str, ...] = ()
    aliases: tuple[str, ...] = ()


@dataclass(slots=True)
class _LazyReaderCodec:
    format_id: str
    extensions: frozenset[str]
    priority: int
    _factory: ReaderFactory
    detection: ReaderDetection = _DEFAULT_DETECTION

    def probe_file_format(self, path: str | Path) -> bool:
        reader = self._factory()
        probe = getattr(reader, "probe_file_format", None)
        if callable(probe):
            return bool(probe(path))
        return True

    def read(self, path: str | Path, **kwargs: Any) -> ParseResult[object]:
        return self._factory().read(path, **kwargs)

    def probe_text(self, text: str) -> bool:
        reader = self._factory()
        probe = getattr(reader, "probe_text", None)
        if callable(probe):
            return bool(probe(text))
        return True

    def read_text(self, text: str, **kwargs: Any) -> ParseResult[object]:
        reader = self._factory()
        read_text = cast(
            Callable[..., ParseResult[object]] | None,
            getattr(reader, "read_text", None),
        )
        if not callable(read_text):
            raise UnsupportedFormatError(
                f"Reader {self.format_id!r} does not support in-memory text parsing."
            )
        return read_text(text, **kwargs)

    def read_bytes(self, raw_bytes: bytes, **kwargs: Any) -> ParseResult[object]:
        reader = self._factory()
        read_bytes = cast(
            Callable[..., ParseResult[object]] | None,
            getattr(reader, "read_bytes", None),
        )
        if not callable(read_bytes):
            raise UnsupportedFormatError(
                f"Reader {self.format_id!r} does not support in-memory byte parsing."
            )
        return read_bytes(raw_bytes, **kwargs)


class Registry:
    def __init__(self, *, autoload_defaults: bool = True) -> None:
        self._registration_counter = 0
        self._readers_by_format: dict[str, list[_ReaderSpec]] = {}
        self._readers_by_extension: dict[str, list[_ReaderSpec]] = {}
        self._readers_by_filename: dict[str, list[_ReaderSpec]] = {}
        self._fallback_readers: list[_ReaderSpec] = []
        self._writers_by_format: dict[str, list[_WriterSpec]] = {}
        self._unmatched_reader: _LazyReaderCodec | None = None
        self.export_metadata: tuple[ExportCheck, ...] = ()
        self._activation_lock = RLock()
        self._activation_groups: set[str] = set()
        self._autoload_defaults = autoload_defaults

    def __getstate__(self) -> dict[str, Any]:
        with self._activation_lock:
            return {k: v for k, v in vars(self).items() if k != "_activation_lock"}

    def __setstate__(self, state: dict[str, Any]) -> None:
        vars(self).update(state)
        self._activation_lock = RLock()

    def _next_order(self) -> int:
        with self._activation_lock:
            order = self._registration_counter
            self._registration_counter += 1
            return order

    @contextmanager
    def _registration(self, group: str | None = None) -> Iterator[bool]:
        """Register a group once, rolling back its additions on failure."""
        # A plugin can query this registry while registering. Let it see the
        # builtins, but make other threads wait for the entire activation.
        with self._activation_lock:
            if group is not None and group in self._activation_groups:
                yield False
                return
            groups = self._activation_groups.copy()
            counter = self._registration_counter
            readers = {key: specs.copy() for key, specs in self._readers_by_format.items()}
            extensions = {key: specs.copy() for key, specs in self._readers_by_extension.items()}
            filenames = {key: specs.copy() for key, specs in self._readers_by_filename.items()}
            writers = {key: specs.copy() for key, specs in self._writers_by_format.items()}
            fallback = self._fallback_readers.copy()
            unmatched = self._unmatched_reader
            metadata = self.export_metadata
            if group is not None:
                self._activation_groups.add(group)
            try:
                yield True
            except BaseException:
                self._activation_groups = groups
                self._registration_counter = counter
                self._readers_by_format = readers
                self._readers_by_extension = extensions
                self._readers_by_filename = filenames
                self._writers_by_format = writers
                self._fallback_readers = fallback
                self._unmatched_reader = unmatched
                self.export_metadata = metadata
                raise

    def ensure_default_codecs_registered(self) -> None:
        """Idempotently register default codecs.

        The registry is intentionally empty until this is called.
        """

        with self._registration("defaults") as needed:
            if needed:
                from molop.io.codecs import catalog

                catalog.load_builtin_codecs(self)
                catalog.load_plugin_codecs(self)

    def register_reader(self, codec: ReaderCodec, *, fallback: bool = False) -> None:
        self.register_reader_factory(
            lambda: codec,
            format_id=codec.format_id,
            extensions=codec.extensions,
            priority=codec.priority,
            fallback=fallback,
            detection=reader_detection(codec),
        )

    def register_reader_factory(
        self,
        factory: ReaderFactory,
        *,
        format_id: str,
        extensions: Iterable[str] = (),
        filenames: Iterable[str] = (),
        priority: int = 0,
        fallback: bool = False,
        detection: ReaderDetection = _DEFAULT_DETECTION,
    ) -> None:
        """Register by format id, extension, exact basename or a tagged basename (NAME.*)."""

        normalized_format_id = _normalize_format_id(format_id)
        normalized_extensions = _normalize_extensions(extensions)
        spec = _ReaderSpec(
            format_id=normalized_format_id,
            extensions=normalized_extensions,
            priority=priority,
            detection=detection,
            factory=factory,
            order=self._next_order(),
        )
        self._readers_by_format.setdefault(normalized_format_id, []).append(spec)
        self._readers_by_format[normalized_format_id].sort(key=_reader_sort_key)
        for extension in normalized_extensions:
            self._readers_by_extension.setdefault(extension, []).append(spec)
            self._readers_by_extension[extension].sort(key=_reader_sort_key)
        for filename in sorted({name.lower() for name in filenames if name}):
            self._readers_by_filename.setdefault(filename, []).append(spec)
            self._readers_by_filename[filename].sort(key=_reader_sort_key)
        if fallback:
            self._fallback_readers.append(spec)
            self._fallback_readers.sort(key=_reader_sort_key)

    def register_writer(self, codec: WriterCodec) -> None:
        self.register_writer_factory(
            lambda: codec,
            format_id=codec.format_id,
            required_level=codec.required_level,
            default_graph_policy=getattr(codec, "default_graph_policy", None),
            priority=codec.priority,
        )

    def register_writer_factory(
        self,
        factory: WriterFactory,
        *,
        format_id: str,
        required_level: StructureLevel,
        domain: WriterDomain = "file",
        default_graph_policy: GraphPolicy | None = None,
        priority: int = 0,
    ) -> None:
        normalized_format_id = _normalize_format_id(format_id)
        spec = _WriterSpec(
            format_id=normalized_format_id,
            required_level=required_level,
            domain=domain,
            default_graph_policy=default_graph_policy
            or _default_graph_policy_for_level(required_level),
            priority=priority,
            factory=factory,
            order=self._next_order(),
        )
        self._writers_by_format.setdefault(normalized_format_id, []).append(spec)
        self._writers_by_format[normalized_format_id].sort(key=_writer_sort_key)

    def register_export_metadata(self, check: ExportCheck) -> None:
        """Describe native fields that opt-in export profiles would otherwise drop."""
        if check not in self.export_metadata:
            self.export_metadata += (check,)

    def register_unmatched_reader(
        self,
        factory: ReaderFactory,
        *,
        format_id: str,
        priority: int = 0,
        detection: ReaderDetection = ReaderDetection(),
    ) -> None:
        """Set the last resort reader for unmatched or explicitly shared input."""
        self._unmatched_reader = _LazyReaderCodec(
            format_id=_normalize_format_id(format_id),
            extensions=frozenset(),
            priority=priority,
            _factory=factory,
            detection=detection,
        )

    def register_openbabel_fallback(self, factory: ReaderFactory) -> None:
        """Compatibility entry point for callers supplying their own backend."""
        from molop.io.codecs.openbabel_reader import set_fallback

        set_fallback(self, factory)

    def reader_factory(
        self,
        *,
        format_id: str,
        extensions: Iterable[str] = (),
        filenames: Iterable[str] = (),
        priority: int = 0,
        fallback: bool = False,
        detection: ReaderDetection = _DEFAULT_DETECTION,
    ):
        """Decorator that registers a reader factory into this registry."""

        def decorator(factory: ReaderFactory) -> ReaderFactory:
            self.register_reader_factory(
                factory,
                format_id=format_id,
                extensions=extensions,
                filenames=filenames,
                priority=priority,
                fallback=fallback,
                detection=detection,
            )
            return factory

        return decorator

    def writer_factory(
        self,
        *,
        format_id: str,
        required_level: StructureLevel,
        domain: WriterDomain = "file",
        default_graph_policy: GraphPolicy | None = None,
        priority: int = 0,
    ):
        """Decorator that registers a writer factory into this registry."""

        def decorator(factory: WriterFactory) -> WriterFactory:
            self.register_writer_factory(
                factory,
                format_id=format_id,
                required_level=required_level,
                domain=domain,
                default_graph_policy=default_graph_policy,
                priority=priority,
            )
            return factory

        return decorator

    def get_supported_writer_formats(self) -> list[str]:
        """Return a sorted list of all registered writer format IDs."""
        if self._autoload_defaults:
            self.ensure_default_codecs_registered()
        return sorted(self._writers_by_format.keys())

    def get_writer_output_extension(self, format_id: str) -> str:
        """Return the preferred filename extension for a writer format."""
        if self._autoload_defaults:
            self.ensure_default_codecs_registered()
        normalized_format_id = _normalize_format_id(format_id)
        writer_specs = self._writers_by_format.get(normalized_format_id, [])
        for spec in writer_specs:
            try:
                writer = spec.factory()
            except MissingOptionalDependencyError:
                continue
            return writer_output_extension(writer, normalized_format_id)
        return normalized_format_id

    def file_output_extensions(
        self, format_id: str, *, graph_policy: GraphPolicy | None = None
    ) -> tuple[str, ...]:
        layouts = self.file_output_layouts(format_id, graph_policy=graph_policy)
        return tuple(dict.fromkeys(layout.extension for layout in layouts))

    def file_output_layouts(
        self, format_id: str, *, graph_policy: GraphPolicy | None = None
    ) -> tuple[OutputLayout, ...]:
        """Plan a batch for the primary file codec and any reachable fallback."""
        if self._autoload_defaults:
            self.ensure_default_codecs_registered()
        specs = self._domain_writers(format_id, "file")
        primary, fallback = _writer_candidates(specs, _resolve_graph_policy(specs, graph_policy))
        spec, writer = _resolve_writer(primary)
        layout = _writer_layout(writer, spec.format_id)
        if fallback:
            try:
                spec, writer = _resolve_writer(fallback)
            except MissingOptionalDependencyError:
                return (layout,)
            alternate = _writer_layout(writer, spec.format_id)
            if alternate != layout:
                return layout, alternate
        return (layout,)

    def get_writer_option_specs(self, format_id: str) -> list[WriterOptionSpec]:
        """Return completion metadata for writer-specific format options."""
        if self._autoload_defaults:
            self.ensure_default_codecs_registered()
        normalized_format_id = _normalize_format_id(format_id)
        writer_specs = self._writers_by_format.get(normalized_format_id, [])
        result: dict[str, WriterOptionSpec] = {}

        # Only the first available codec of each domain and structure level
        # can be selected. Shadowed implementations must not leak options.
        available: set[tuple[WriterDomain, StructureLevel]] = set()
        for spec in writer_specs:
            key = (spec.domain, spec.required_level)
            if key in available:
                continue
            options = _writer_option_specs_from_factory(spec.factory)
            if options:
                available.add(key)
            for option_spec in options:
                result.setdefault(option_spec.name, option_spec)

        return sorted(result.values(), key=lambda item: item.option)

    def get_writer_requirements(
        self,
        format_id: str,
        *,
        domain: WriterDomain = "file",
        graph_policy: GraphPolicy | None = None,
    ) -> tuple[WriterMode, ...]:
        """Return an active writer's modes. Older plugins can omit the declaration."""
        return declared_modes(
            self.resolve_writer(format_id, domain=domain, graph_policy=graph_policy)
        )

    def resolve_writer(
        self,
        format_id: str,
        *,
        domain: WriterDomain = "file",
        graph_policy: GraphPolicy | None = None,
    ) -> WriterCodec:
        """Resolve the primary implementation with the same policy as rendering."""
        if self._autoload_defaults:
            self.ensure_default_codecs_registered()
        specs = self._domain_writers(format_id, domain)
        policy = _resolve_graph_policy(specs, graph_policy)
        primary, _ = _writer_candidates(specs, policy)
        _, writer = _resolve_writer(primary)
        return writer

    def _domain_writers(self, format_id: str, domain: WriterDomain) -> list[_WriterSpec]:
        normalized_format_id = _normalize_format_id(format_id)
        registered = self._writers_by_format.get(normalized_format_id, [])
        if not registered:
            raise UnsupportedFormatError(f"No writer codecs registered for {format_id}.")
        specs = [spec for spec in registered if spec.domain == domain]
        if not specs:
            raise UnsupportedFormatError(f"No {domain} writer codecs registered for {format_id}.")
        return specs

    def writer_requires_graph(
        self,
        format_id: str,
        *,
        graph_policy: GraphPolicy | None = None,
        domain: WriterDomain = "file",
        options: Mapping[str, object] | None = None,
    ) -> bool:
        """Return whether the selected writer path may require a molecular graph."""

        if self._autoload_defaults:
            self.ensure_default_codecs_registered()
        specs = self._domain_writers(format_id, domain)
        resolved_policy = _resolve_graph_policy(specs, graph_policy)
        if resolved_policy != "coords" and any(
            spec.required_level == StructureLevel.GRAPH for spec in specs
        ):
            return True
        if not options:
            return False
        modes = self.get_writer_requirements(format_id, domain=domain, graph_policy=resolved_policy)
        return requests_graph(modes, options)

    def select_reader(
        self, path: str | Path, hint_format: str | None = None
    ) -> tuple[ReaderCodec, ...]:
        """Return reader codecs ordered by deterministic precedence."""

        if self._autoload_defaults:
            self.ensure_default_codecs_registered()
        candidates: list[_ReaderSpec] = []
        seen: set[int] = set()

        if hint_format:
            normalized_hint = _normalize_format_id(hint_format)
            _extend_unique(candidates, self._readers_by_format.get(normalized_hint, ()), seen)

        filename = Path(path).name.lower()
        for key in reader_filename_keys(filename):
            _extend_unique(candidates, self._readers_by_filename.get(key, ()), seen)
        # A reserved basename takes precedence over a shared extension in auto mode.
        reserved = not hint_format and any(spec.detection.exclusive_filename for spec in candidates)
        # Prefer compound extensions (e.g. .molden.input) over generic ones.
        suffixes = [] if reserved else Path(filename).suffixes
        for start in range(len(suffixes)):
            extension = "".join(suffixes[start:])
            _extend_unique(candidates, self._readers_by_extension.get(extension, ()), seen)

        if self._fallback_readers:
            _extend_unique(candidates, self._fallback_readers[:MAX_FALLBACK_READERS], seen)

        lazy_codecs = [
            _LazyReaderCodec(
                format_id=spec.format_id,
                extensions=frozenset(spec.extensions),
                priority=spec.priority,
                _factory=spec.factory,
                detection=spec.detection,
            )
            for spec in candidates
        ]

        shared = (
            not hint_format
            and not reserved
            and any(
                spec.detection.allow_fallback is not None
                and spec.detection.allow_fallback(filename)
                for spec in candidates
            )
        )
        if (not lazy_codecs or shared) and self._unmatched_reader is not None:
            lazy_codecs.append(self._unmatched_reader)

        if not lazy_codecs:
            raise UnsupportedFormatError(f"No reader codecs registered for {path}.")
        return tuple(lazy_codecs)

    def select_memory_reader(self, hint_format: str | None = None) -> tuple[MemoryReaderCodec, ...]:
        """Return reader codecs that can be tried against loaded source data."""

        if self._autoload_defaults:
            self.ensure_default_codecs_registered()
        candidates: list[_ReaderSpec] = []
        seen: set[int] = set()

        if hint_format:
            normalized_hint = _normalize_format_id(hint_format)
            _extend_unique(candidates, self._readers_by_format.get(normalized_hint, ()), seen)
        else:
            for specs in self._readers_by_format.values():
                _extend_unique(candidates, specs, seen)
            candidates.sort(key=_reader_sort_key)

        if self._fallback_readers:
            _extend_unique(candidates, self._fallback_readers[:MAX_FALLBACK_READERS], seen)

        memory_readers: list[MemoryReaderCodec] = [
            _LazyReaderCodec(
                format_id=spec.format_id,
                extensions=frozenset(spec.extensions),
                priority=spec.priority,
                _factory=spec.factory,
                detection=spec.detection,
            )
            for spec in candidates
        ]

        if not memory_readers and self._unmatched_reader is not None:
            memory_readers.append(self._unmatched_reader)

        if not memory_readers:
            target = hint_format or "loaded source"
            raise UnsupportedFormatError(f"No reader codecs registered for {target}.")
        return tuple(memory_readers)

    def confirmed_memory_readers(
        self, readers: tuple[MemoryReaderCodec, ...], read_prefix: Callable[[], str]
    ) -> tuple[MemoryReaderCodec, ...]:
        """Allow a fallback to claim an explicit header, never arbitrary loaded text."""
        fallback = self._unmatched_reader
        if (
            fallback is not None
            and fallback.detection.confirm_header is not None
            and all(reader is not fallback for reader in readers)
        ):
            readers = (*readers, fallback)
        preferred = confirmed_format(readers, read_prefix)
        if preferred is None:
            return ()
        return tuple(reader for reader in readers if reader.format_id == preferred)

    def write(
        self,
        format_id: str,
        value: object,
        *,
        graph_policy: GraphPolicy | None = None,
        **kwargs: Any,
    ) -> object:
        """Write a value using registered writer codecs."""

        if self._autoload_defaults:
            self.ensure_default_codecs_registered()
        raw_value, structure_level = _unwrap_parse_result(value)
        file_writer_specs = self._domain_writers(format_id, "file")

        if "embed_in_one_file" in kwargs and not isinstance(kwargs["embed_in_one_file"], bool):
            kwargs["embed_in_one_file"] = boolean_option(
                kwargs["embed_in_one_file"], "embed_in_one_file"
            )
        return _write_with_domain_specs(
            file_writer_specs,
            raw_value,
            structure_level=structure_level,
            graph_policy=_resolve_graph_policy(file_writer_specs, graph_policy),
            **kwargs,
        )

    def write_frame(
        self,
        format_id: str,
        value: object,
        *,
        graph_policy: GraphPolicy | None = None,
        **kwargs: Any,
    ) -> object:
        if self._autoload_defaults:
            self.ensure_default_codecs_registered()
        raw_value, structure_level = _unwrap_parse_result(value)
        frame_writer_specs = self._domain_writers(format_id, "frame")

        return _write_with_domain_specs(
            frame_writer_specs,
            raw_value,
            structure_level=structure_level,
            graph_policy=_resolve_graph_policy(frame_writer_specs, graph_policy),
            **kwargs,
        )


default_registry = Registry(autoload_defaults=True)


def ensure_default_codecs_registered() -> None:
    default_registry.ensure_default_codecs_registered()


def register_reader(codec: ReaderCodec, *, fallback: bool = False) -> None:
    default_registry.register_reader(codec, fallback=fallback)


def register_reader_factory(
    factory: ReaderFactory,
    *,
    format_id: str,
    extensions: Iterable[str] = (),
    filenames: Iterable[str] = (),
    priority: int = 0,
    fallback: bool = False,
    detection: ReaderDetection = _DEFAULT_DETECTION,
) -> None:
    default_registry.register_reader_factory(
        factory,
        format_id=format_id,
        extensions=extensions,
        filenames=filenames,
        priority=priority,
        fallback=fallback,
        detection=detection,
    )


def register_writer(codec: WriterCodec) -> None:
    default_registry.register_writer(codec)


def register_writer_factory(
    factory: WriterFactory,
    *,
    format_id: str,
    required_level: StructureLevel,
    domain: WriterDomain = "file",
    default_graph_policy: GraphPolicy | None = None,
    priority: int = 0,
) -> None:
    default_registry.register_writer_factory(
        factory,
        format_id=format_id,
        required_level=required_level,
        domain=domain,
        default_graph_policy=default_graph_policy,
        priority=priority,
    )


def register_openbabel_fallback(factory: ReaderFactory) -> None:
    default_registry.register_openbabel_fallback(factory)


def reader_factory(
    *,
    format_id: str,
    extensions: Iterable[str] = (),
    filenames: Iterable[str] = (),
    priority: int = 0,
    fallback: bool = False,
    detection: ReaderDetection = _DEFAULT_DETECTION,
):
    return default_registry.reader_factory(
        format_id=format_id,
        extensions=extensions,
        filenames=filenames,
        priority=priority,
        fallback=fallback,
        detection=detection,
    )


def writer_factory(
    *,
    format_id: str,
    required_level: StructureLevel,
    domain: WriterDomain = "file",
    default_graph_policy: GraphPolicy | None = None,
    priority: int = 0,
):
    return default_registry.writer_factory(
        format_id=format_id,
        required_level=required_level,
        domain=domain,
        default_graph_policy=default_graph_policy,
        priority=priority,
    )


def get_supported_writer_formats() -> list[str]:
    return default_registry.get_supported_writer_formats()


def writer_output_extension(writer: WriterCodec, format_id: str) -> str:
    extension = getattr(writer, "output_extension", None)
    if isinstance(extension, str) and extension.strip():
        return _normalize_format_id(extension.strip().removeprefix("."))
    return _normalize_format_id(format_id)


def get_writer_output_extension(format_id: str) -> str:
    return default_registry.get_writer_output_extension(format_id)


def _writer_layout(writer: WriterCodec, format_id: str) -> OutputLayout:
    members = getattr(writer, "output_members", ())
    if isinstance(members, (str, bytes)) or not isinstance(members, Sequence):
        raise TypeError("output_members must be a sequence of filenames")
    return OutputLayout(
        writer_output_extension(writer, format_id),
        tuple(members),
        getattr(writer, "additional_inputs", None),
    )


def get_writer_option_specs(format_id: str) -> list[WriterOptionSpec]:
    return default_registry.get_writer_option_specs(format_id)


def get_writer_requirements(
    format_id: str, *, domain: WriterDomain = "file", graph_policy: GraphPolicy | None = None
) -> tuple[WriterMode, ...]:
    """Inspect the writer's required data, optional data and export arguments."""
    return default_registry.get_writer_requirements(
        format_id, domain=domain, graph_policy=graph_policy
    )


def writer_requires_graph(
    format_id: str,
    *,
    graph_policy: GraphPolicy | None = None,
    domain: WriterDomain = "file",
    options: Mapping[str, object] | None = None,
) -> bool:
    return default_registry.writer_requires_graph(
        format_id,
        graph_policy=graph_policy,
        domain=domain,
        options=options,
    )


def select_reader(path: str | Path, hint_format: str | None = None) -> tuple[ReaderCodec, ...]:
    return default_registry.select_reader(path, hint_format=hint_format)


def select_memory_reader(hint_format: str | None = None) -> tuple[MemoryReaderCodec, ...]:
    return default_registry.select_memory_reader(hint_format=hint_format)


def reader_detection(reader: object) -> ReaderDetection:
    """Keep readers with just the original probe/read protocol usable."""
    detection = getattr(reader, "detection", None)
    return detection if isinstance(detection, ReaderDetection) else _DEFAULT_DETECTION


def confirmed_format(readers: Sequence[object], read_prefix: Callable[[], str]) -> str | None:
    """Resolve overlapping probes in registry order, loading the prefix at most once."""
    if len(readers) < 2:
        return None
    prefix = None
    for reader in readers:
        confirm = reader_detection(reader).confirm_header
        if confirm is None:
            continue
        if prefix is None:
            try:
                prefix = read_prefix()
            except (LookupError, OSError, UnicodeError):
                return None
        try:
            if confirm(prefix):
                return getattr(reader, "format_id", None)
        except Exception as exc:
            moloplogger.debug("Reader header check failed, retaining candidates. %s", exc)
    return None


def write(
    format_id: str,
    value: object,
    *,
    graph_policy: GraphPolicy | None = None,
    **kwargs: Any,
) -> object:
    return default_registry.write(format_id, value, graph_policy=graph_policy, **kwargs)


def write_frame(
    format_id: str,
    value: object,
    *,
    graph_policy: GraphPolicy | None = None,
    **kwargs: Any,
) -> object:
    return default_registry.write_frame(format_id, value, graph_policy=graph_policy, **kwargs)


def upgrade_coords_to_graph(
    value: object,
    *,
    total_charge: int | None = None,
    total_radical_electrons: int | None = None,
) -> object:
    """Upgrade a coordinate-level value to a graph-level representation."""

    raw_value, _ = _unwrap_parse_result(value)
    rdmol = _try_get_attr(raw_value, "rdmol")
    if rdmol is not None:
        return rdmol
    omol = _try_get_attr(raw_value, "omol")
    if omol is not None:
        return omol

    from molop.io.codecs.xyz_codec import graph_upgrade_xyz

    xyz_block = graph_upgrade_xyz(raw_value)
    charge, radical_electrons = _resolve_charge_and_radicals(
        raw_value,
        total_charge=total_charge,
        total_radical_electrons=total_radical_electrons,
    )

    graph_value = reconstruct_single_topology(
        xyz_block,
        total_charge=charge,
        spin_multiplicity=radical_electrons + 1,
        backend=molopconfig.graph_reconstruction_backend,
        make_dative_bonds=molopconfig.make_dative_bonds,
        make_stereochemistry=molopconfig.make_stereochemistry,
        config=config_for_policy(MOLGR_CONFIG, molopconfig.reconstruction_failure_policy),
        reconstructor=xyz_to_rdmol,
    )
    if graph_value is None:
        raise ConversionError("Graph reconstruction failed from coordinates.")
    return graph_value


def _legacy_graph_input(value: object, level: StructureLevel | None) -> object:
    """Preserve the raw graph contract of third-party graph-only codecs."""
    if level == StructureLevel.GRAPH:
        return value
    if _is_structured_render_value(value):
        return value
    return upgrade_coords_to_graph(value)


def _is_structured_render_value(value: object) -> bool:
    return hasattr(value, "model_dump") and (hasattr(value, "frames") or hasattr(value, "_render"))


def _writer_candidates(
    specs: Sequence[_WriterSpec], graph_policy: GraphPolicy
) -> tuple[list[_WriterSpec], list[_WriterSpec]]:
    """Use identical graph policy and priority for introspection and rendering."""
    graph = [spec for spec in specs if spec.required_level == StructureLevel.GRAPH]
    coords = [spec for spec in specs if spec.required_level == StructureLevel.COORDS]
    if graph_policy == "coords" and not coords:
        raise ConversionError("No coords-level writers registered.")
    if graph_policy == "strict" and not graph:
        raise ConversionError("No graph-level writers registered.")
    if graph_policy == "prefer" and graph:
        return graph, coords
    return (graph if graph_policy == "strict" else coords), []


_WriterResult = TypeVar("_WriterResult")


def _with_writer_candidates(
    specs: Sequence[_WriterSpec],
    graph_policy: GraphPolicy,
    apply: Callable[[Sequence[_WriterSpec]], _WriterResult],
) -> tuple[_WriterResult, bool]:
    """Run the chosen operation and report whether a fallback is still available."""
    primary, fallback = _writer_candidates(specs, graph_policy)
    try:
        return apply(primary), bool(fallback)
    except ConversionError:
        if fallback:
            return apply(fallback), False
        if graph_policy == "prefer" and primary[0].required_level == StructureLevel.GRAPH:
            raise ConversionError("Unable to upgrade value for graph writers.") from None
        raise


def _write_with_domain_specs(
    specs: Sequence[_WriterSpec],
    value: object,
    *,
    structure_level: StructureLevel | None,
    graph_policy: GraphPolicy,
    **kwargs: Any,
) -> object:
    result, _ = _with_writer_candidates(
        specs,
        graph_policy,
        lambda candidates: _write_with_specs(candidates, value, structure_level, **kwargs),
    )
    return result


def _default_graph_policy_for_level(required_level: StructureLevel) -> GraphPolicy:
    if required_level == StructureLevel.GRAPH:
        return "prefer"
    return "coords"


def _resolve_graph_policy(
    specs: Sequence[_WriterSpec], graph_policy: GraphPolicy | None
) -> GraphPolicy:
    if graph_policy is not None:
        if graph_policy not in ("prefer", "strict", "coords"):
            raise ValueError("graph_policy must be 'prefer', 'strict' or 'coords'")
        return graph_policy
    return specs[0].default_graph_policy


def _resolve_writer(specs: Sequence[_WriterSpec]) -> tuple[_WriterSpec, WriterCodec]:
    last_missing: MissingOptionalDependencyError | None = None
    for spec in specs:
        try:
            return spec, spec.factory()
        except MissingOptionalDependencyError as exc:
            last_missing = exc
    if last_missing is not None:
        raise last_missing
    raise UnsupportedFormatError("No usable writer codecs available.")


_COMMON_OPTIONS = frozenset({"file_path", "frame", "embed_in_one_file", "graph_policy"})


def _check_writer_options(
    format_id: str, modes: tuple[WriterMode, ...], options: Mapping[str, Any]
) -> None:
    if not modes:
        return
    # A file may mix modes. Check mode-specific combinations as the writer
    # resolves each frame, after rejecting names it never accepts.
    unknown = options.keys() - _COMMON_OPTIONS
    for mode in modes:
        unknown.difference_update(mode.allowed_args)
        unknown.difference_update(alias for alias, _ in mode.aliases)
    if unknown:
        raise TypeError(f"Unknown {format_id.capitalize()} options: {', '.join(sorted(unknown))}")
    if len(modes) == 1 and (missing := modes[0].missing_args(options)):
        raise MissingExportData(f"Missing {format_id} arguments: {', '.join(missing)}", *missing)


# The declaration check above depends only on names and which values are non-None.
# Real option values and frame fields are always validated by the selected codec.
@dataclass(slots=True)
class BatchWriterOptions:
    """Share the option-name check only between equivalent file preparations."""

    _checked: tuple[str, tuple[WriterMode, ...], dict[str, bool]] | None = None

    def validate(
        self, format_id: str, modes: tuple[WriterMode, ...], options: Mapping[str, Any]
    ) -> None:
        supplied = {k: v is not None for k, v in options.items() if k not in _COMMON_OPTIONS}
        key = (_normalize_format_id(format_id), modes, supplied)
        if key != self._checked:
            _check_writer_options(key[0], modes, options)
            self._checked = key

    @contextmanager
    def for_file(self) -> Iterator[None]:
        token = _batch_options.set(self)
        try:
            yield
        finally:
            _batch_options.reset(token)


_batch_options: ContextVar[BatchWriterOptions | None] = ContextVar("batch_options", default=None)


def _bind_writer(
    specs: Sequence[_WriterSpec], kwargs: dict[str, Any]
) -> tuple[_WriterSpec, WriterCodec, OutputLayout]:
    """Bind writer, keywords and layout exactly once for either entry point."""
    spec, codec = _resolve_writer(specs)
    # The registered spec is stable. Its factory may return a fresh codec.
    bind_record_cache(spec)
    modes = declared_modes(codec)
    profile = getattr(codec, "export_profile", None)
    declare_writer_modes(
        modes,
        profile=profile,
        needs_graph=spec.required_level == StructureLevel.GRAPH or requests_graph(modes, kwargs),
    )
    destination = kwargs.get("file_path")
    layout = _writer_layout(codec, spec.format_id)
    if isinstance(destination, WriterDestination):
        kwargs["file_path"] = destination.resolve(layout, getattr(codec, "output_basenames", ()))
    # A fallback, a replacement plugin or a nested export is independent.
    batch = _batch_options.get()
    if batch is None:
        _check_writer_options(spec.format_id, modes, kwargs)
    else:
        _batch_options.set(None)
        batch.validate(spec.format_id, modes, kwargs)
    # Before this point no frame data or mutable argument contents have
    # been used. Editing an array cannot fix an unknown option name.
    observe_writer_dependencies(modes, profile)
    return spec, codec, layout


def _invoke_writer(
    spec: _WriterSpec,
    codec: WriterCodec,
    value: object,
    level: StructureLevel | None,
    kwargs: dict[str, Any],
) -> object:
    # Frame-aware writers select and validate their own inputs. A reader's
    # original structure level says nothing about later edits to a frame.
    if spec.required_level == StructureLevel.GRAPH and not getattr(
        codec, "accepts_frame_data", False
    ):
        value = _legacy_graph_input(value, level)
    return codec.write(value, **kwargs)


def _checked_layout(result: object, members: tuple[str, ...]) -> ExportValue:
    records = result if isinstance(result, list) else [result]
    if members:
        if not records or any(
            not isinstance(record, FileBundle) or not set(record).issubset(members)
            for record in records
        ):
            raise ValueError("Directory writer returned an invalid or undeclared member")
    elif any(isinstance(record, FileBundle) for record in records):
        raise TypeError("A writer returning FileBundle must declare output_members")
    return cast(ExportValue, result)


def _write_with_specs(
    specs: Sequence[_WriterSpec],
    value: object,
    level: StructureLevel | None,
    /,
    **kwargs: Any,
) -> object:
    if immediately_rendering():
        # format_transform(name) uses exactly the writer preflight used by
        # check_export. Execute it without retaining output or wrapping errors.
        destination = kwargs.get("file_path")
        plan = _prepare_with_specs(specs, value, level, kwargs)
        if isinstance(destination, WriterDestination):
            destination.check_selection(
                value, plan.bundles, overwrite=kwargs.get("overwrite") is True
            )
        with writer_preparation():
            return render_immediately(plan, specs[0].domain)
    # Low-level registry calls and legacy to_* methods keep the raw codec contract.
    spec, codec, layout = _bind_writer(specs, kwargs)
    return _checked_layout(_invoke_writer(spec, codec, value, level, kwargs), layout.members)


def _checked_plan(
    plan: WriterPlan[ExportValue], members: tuple[str, ...]
) -> WriterPlan[ExportValue]:
    """Check the declared members now and the writer's actual output on execution."""
    if any(not set(bundle.members).issubset(members) for bundle in plan.bundles):
        raise ValueError("Directory writer planned an undeclared member")

    def render() -> ExportValue:
        return _checked_layout(plan.render(), members)

    return replace(plan, render=render)


def _prepare_with_specs(
    specs: Sequence[_WriterSpec],
    value: object,
    level: StructureLevel | None,
    kwargs: dict[str, Any],
) -> WriterPlan[ExportValue]:
    spec, codec, layout = _bind_writer(specs, kwargs)
    prepare = getattr(codec, "prepare", None)
    if callable(prepare):
        plan = prepare(value, **kwargs)
        if not isinstance(plan, WriterPlan):
            raise TypeError("Writer.prepare must return a WriterPlan")
        return _checked_plan(plan, layout.members)
    # Older plugins only implement write. Bind their signature now, but leave
    # graph upgrades, writer-specific checks and rendering to the first use.
    try:
        signature = inspect.signature(codec.write)
    except (ValueError, TypeError):
        pass
    else:
        signature.bind(value, **kwargs)

    def render() -> ExportValue:
        return _checked_layout(_invoke_writer(spec, codec, value, level, kwargs), layout.members)

    return WriterPlan(render)


def prepare_writer(
    format_id: str,
    value: object,
    *,
    domain: WriterDomain,
    graph_policy: GraphPolicy | None = None,
    **kwargs: Any,
) -> tuple[WriterPlan[ExportValue], bool]:
    """Select a writer and indicate whether a distinct fallback must also be planned."""
    registry = default_registry
    if registry._autoload_defaults:
        registry.ensure_default_codecs_registered()
    specs = registry._domain_writers(format_id, domain)
    policy = _resolve_graph_policy(specs, graph_policy)
    source, level = _unwrap_parse_result(value)
    return _with_writer_candidates(
        specs,
        policy,
        lambda candidates: _prepare_with_specs(candidates, source, level, dict(kwargs)),
    )


def _unwrap_parse_result(value: object) -> tuple[object, StructureLevel | None]:
    if isinstance(value, ParseResult):
        return value.value, value.level
    return value, None


def _resolve_charge_and_radicals(
    value: object,
    *,
    total_charge: int | None,
    total_radical_electrons: int | None,
) -> tuple[int, int]:
    charge = total_charge
    if charge is None:
        charge_attr = _try_get_attr(value, "charge")
        if charge_attr is not None:
            try:
                charge = int(cast(Any, charge_attr))
            except (TypeError, ValueError):
                charge = None
    radicals = total_radical_electrons
    if radicals is None:
        multiplicity_attr = _try_get_attr(value, "multiplicity")
        if multiplicity_attr is not None:
            try:
                radicals = int(cast(Any, multiplicity_attr)) - 1
            except (TypeError, ValueError):
                radicals = None
    return charge or 0, radicals or 0


def _try_get_attr(value: object, name: str) -> object | None:
    try:
        return getattr(value, name)
    except Exception:
        return None


def _reader_sort_key(spec: _ReaderSpec) -> tuple[int, int]:
    return -spec.priority, spec.order


def _writer_sort_key(spec: _WriterSpec) -> tuple[int, int]:
    return -spec.priority, spec.order


def _extend_unique(target: list[_ReaderSpec], specs: Sequence[_ReaderSpec], seen: set[int]) -> None:
    for spec in specs:
        spec_id = id(spec)
        if spec_id in seen:
            continue
        seen.add(spec_id)
        target.append(spec)


def _writer_option_specs_from_factory(factory: WriterFactory) -> list[WriterOptionSpec]:
    try:
        writer = factory()
    except MissingOptionalDependencyError:
        return []

    specs: dict[str, WriterOptionSpec] = {
        "graph_policy": WriterOptionSpec(
            name="graph_policy",
            option="--graph-policy",
            value_candidates=("prefer", "strict", "coords"),
            help="Molecular graph policy used before rendering.",
        )
    }
    option_help = getattr(writer, "option_help", {})
    option_kinds = getattr(writer, "option_kinds", {})
    _collect_signature_options(specs, getattr(writer, "write", None), option_help, option_kinds)

    for attr_name in ("file_cls", "frame_cls"):
        cls = getattr(writer, attr_name, None)
        if cls is None:
            continue
        _collect_signature_options(specs, getattr(cls, "_render", None), option_help, option_kinds)

    if modes := declared_modes(writer):
        # Signatures supply types and help. The declaration controls availability.
        names = dict.fromkeys(name for mode in modes for name in mode.allowed_args)
        aliases = dict(pair for mode in modes for pair in mode.aliases)
        options = [specs["graph_policy"]]
        for key in names:
            spec = specs.get(key) or WriterOptionSpec(
                key,
                "--" + key.replace("_", "-"),
                help=option_help.get(key, ""),
                value_kinds=option_kinds.get(key, ()),
            )
            if aliases:
                spec = replace(spec, aliases=tuple(k for k, v in aliases.items() if v == key))
            options.append(spec)
        return options
    return list(specs.values())


def _collect_signature_options(
    target: dict[str, WriterOptionSpec],
    callable_obj: Callable[..., object] | None,
    option_help: Mapping[str, str],
    option_kinds: Mapping[str, tuple[str, ...]],
) -> None:
    if callable_obj is None:
        return
    try:
        signature = inspect.signature(callable_obj)
    except (TypeError, ValueError):
        return
    try:
        type_hints = get_type_hints(callable_obj)
    except (NameError, TypeError):
        type_hints = {}

    parameter_docs = _extract_parameter_docs(callable_obj)
    parameter_docs.update(option_help)
    for parameter in signature.parameters.values():
        if parameter.name in {
            "self",
            "value",
            "kwargs",
            "file_path",
            "frame",
            "embed_in_one_file",
        }:
            continue
        if parameter.kind in {
            inspect.Parameter.VAR_KEYWORD,
            inspect.Parameter.VAR_POSITIONAL,
            inspect.Parameter.POSITIONAL_ONLY,
        }:
            continue
        annotation = type_hints.get(parameter.name, parameter.annotation)
        option = f"--{parameter.name.replace('_', '-')}"
        target.setdefault(
            parameter.name,
            WriterOptionSpec(
                name=parameter.name,
                option=option,
                value_candidates=_literal_value_candidates(annotation),
                takes_value=not _annotation_is_bool_only(annotation),
                supports_no=_annotation_accepts_bool(annotation),
                help=_writer_option_help(parameter, parameter_docs.get(parameter.name, "")),
                value_kinds=option_kinds.get(parameter.name) or _option_value_kinds(annotation),
            ),
        )


def _option_value_kinds(annotation: object) -> tuple[str, ...]:
    """Describe the outer value only. Nested items are validated by the writer."""
    origin = get_origin(annotation)
    if origin in {UnionType, Union}:
        return tuple(
            dict.fromkeys(
                kind for member in get_args(annotation) for kind in _option_value_kinds(member)
            )
        )
    if annotation is str or (
        origin is Literal and all(isinstance(value, str) for value in get_args(annotation))
    ):
        return ("text",)
    if (origin or annotation) in {Mapping, dict}:
        return ("object",)
    if (origin or annotation) in {Sequence, tuple, list}:
        return ("array",)
    if annotation in {bool, int, float}:
        return ("scalar",)
    return ()


def _literal_value_candidates(annotation: object) -> tuple[str, ...]:
    origin = get_origin(annotation)
    if origin is Literal:
        return tuple(str(value) for value in get_args(annotation) if value is not None)
    if origin in {UnionType, Union}:
        values: list[str] = []
        for arg in get_args(annotation):
            values.extend(_literal_value_candidates(arg))
        return tuple(dict.fromkeys(values))
    return ()


def _annotation_is_bool_only(annotation: object) -> bool:
    if annotation is bool:
        return True
    origin = get_origin(annotation)
    if origin is Literal:
        return set(get_args(annotation)) <= {True, False}
    if origin in {UnionType, Union}:
        return set(get_args(annotation)) <= {bool, type(None)}
    return False


def _annotation_accepts_bool(annotation: object) -> bool:
    if annotation is bool:
        return True
    origin = get_origin(annotation)
    if origin is Literal:
        return bool(set(get_args(annotation)) & {True, False})
    if origin in {UnionType, Union}:
        return bool in get_args(annotation)
    return False


def _extract_parameter_docs(callable_obj: Callable[..., object]) -> dict[str, str]:
    doc = inspect.getdoc(callable_obj)
    if not doc:
        return {}

    docs: dict[str, str] = {}
    lines = doc.splitlines()
    for index, line in enumerate(lines):
        stripped = line.strip()
        match = _PARAMETER_DOC_RE.match(stripped) or _NUMPY_PARAMETER_DOC_RE.match(stripped)
        if match is None:
            continue
        name = match.group(1)
        description_parts = [match.group(2).strip()]
        for follow_line in lines[index + 1 :]:
            follow_stripped = follow_line.strip()
            if not follow_stripped:
                if any(description_parts):
                    break
                continue
            if _PARAMETER_DOC_RE.match(follow_stripped) or _NUMPY_PARAMETER_DOC_RE.match(
                follow_stripped
            ):
                break
            if follow_line.startswith((" ", "\t")):
                description_parts.append(follow_stripped)
                continue
            break
        description = _clean_option_help(" ".join(part for part in description_parts if part))
        if description:
            docs[name] = description
    return docs


def _writer_option_help(parameter: inspect.Parameter, doc_help: str = "") -> str:
    default_help = _writer_option_default_help(parameter)
    if doc_help and default_help:
        return f"{doc_help} {default_help}"
    return doc_help or default_help


def _writer_option_default_help(parameter: inspect.Parameter) -> str:
    if parameter.default is inspect.Parameter.empty:
        return ""
    return f"Default: {parameter.default!r}."


def _clean_option_help(value: str) -> str:
    compact = " ".join(value.split())
    compact = _DEFAULT_SENTENCE_RE.sub("", compact).strip()
    if not compact:
        return ""
    return compact[0].upper() + compact[1:]


def _normalize_format_id(format_id: str) -> str:
    normalized = format_id.strip().lower()
    if not normalized:
        raise ValueError("format_id must be non-empty")
    return normalized


def _normalize_extension(extension: str) -> str:
    normalized = extension.strip().lower()
    if not normalized:
        return ""
    if not normalized.startswith("."):
        normalized = f".{normalized}"
    return normalized


def _normalize_extensions(extensions: Iterable[str]) -> tuple[str, ...]:
    normalized = {_normalize_extension(ext) for ext in extensions if ext}
    return tuple(sorted(ext for ext in normalized if ext))


__all__ = [
    "MAX_FALLBACK_READERS",
    "Registry",
    "default_registry",
    "ensure_default_codecs_registered",
    "get_supported_writer_formats",
    "get_writer_output_extension",
    "get_writer_option_specs",
    "get_writer_requirements",
    "writer_requires_graph",
    "reader_factory",
    "register_openbabel_fallback",
    "register_reader",
    "register_reader_factory",
    "register_writer",
    "register_writer_factory",
    "select_reader",
    "select_memory_reader",
    "upgrade_coords_to_graph",
    "write",
    "write_frame",
    "writer_factory",
    "WriterOptionSpec",
]
