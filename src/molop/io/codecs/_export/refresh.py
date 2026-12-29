"""Keep a checked selection current without retaining a second copy of its data."""

from __future__ import annotations

import weakref
from collections import UserList, deque
from collections.abc import Callable, Iterator, Sequence
from contextlib import contextmanager, suppress
from contextvars import ContextVar
from dataclasses import dataclass, field, replace
from pathlib import Path
from threading import RLock
from typing import TYPE_CHECKING, Any


if TYPE_CHECKING:
    from molop.io._output_paths import PreparedPaths, WriterDestination
    from molop.io.codec_types import WriterDomain
    from molop.io.codecs._export.prepared import PreparedExport
    from molop.io.codecs._export.records import RecordCache
    from molop.io.codecs._export.revision import Revision
    from molop.io.codecs._shared.export_diagnostics import DiagnosticProbe, ExportProfile
    from molop.io.codecs.writer_requirements import WriterMode
    from molop.io.export_report import ExportOutcome, GeometryHint


_shared: ContextVar[BatchRevisions | None] = ContextVar("export_revisions", default=None)


@dataclass(slots=True, repr=False)
class BatchRevisions:
    """Scan shared writer arguments at most once per batch operation."""

    _options: dict[str, Any] | None = None
    _paths: frozenset[str] | None = None
    _strict: bool = False
    _version: Revision | None = None

    @contextmanager
    def for_file(self) -> Iterator[None]:
        token = _shared.set(self)
        try:
            yield
        finally:
            _shared.reset(token)

    def version(
        self, options: dict[str, Any], strict: bool, paths: frozenset[str] | None = None
    ) -> Revision:
        from molop.io.codecs._export.revision import options_revision

        # **kwargs creates a fresh mapping per file. Compare its values by
        # identity so custom checks with distinct, equal-looking arrays are safe.
        previous = self._options
        if (
            self._version is not None
            and self._strict == strict
            and self._paths == paths
            and previous is not None
            and tuple(previous) == tuple(options)
            and all(previous[key] is value for key, value in options.items())
        ):
            return self._version
        self._version = options_revision(options, strict=strict, paths=paths)
        self._paths = paths
        self._options = options
        self._strict = strict
        return self._version


@dataclass(slots=True, repr=False)
class ExportDependencies:
    """Watch all candidate writers, including a deferred graph fallback."""

    modes: tuple[WriterMode, ...] = ()
    include_storage: bool = False
    diagnostics: list[tuple[bool, tuple[DiagnosticProbe, ...]]] = field(default_factory=list)
    input_base: Path | None = None
    input_stamps: dict[Path, tuple[int, ...]] = field(default_factory=dict)

    @property
    def bound(self) -> bool:
        """A writer accepted the request, with or without field declarations."""
        return bool(self.modes) or self.include_storage

    def option_paths(self, options: dict[str, Any]) -> frozenset[str] | None:
        """Every candidate must opt in before a shared argument can be skipped."""
        if self.include_storage or not self.modes:
            return None
        paths: set[str] = set()
        seen: set[int] = set()
        for mode in self.modes:
            select = mode.option_dependencies
            if select is None:
                return None
            # Several modes can share an identical argument selector. It
            # has no frame or mode inputs, so one pass covers all of them.
            if id(select) in seen:
                continue
            seen.add(id(select))
            try:
                selected = select(options)
                paths.update((selected,) if isinstance(selected, str) else selected)
            except (ArithmeticError, AttributeError, LookupError, TypeError, ValueError):
                # Keep malformed arguments observable before and after repair.
                return None
        return frozenset(paths)

    def observe(self, modes: tuple[WriterMode, ...], profile: ExportProfile | None) -> None:
        from molop.io.codec_registry import default_registry
        from molop.io.codecs._shared.export_diagnostics import ExportProfile

        if not modes:
            self.include_storage = True
        if profile is not None:
            probes = (
                profile.probes(default_registry.export_metadata)
                if isinstance(profile, ExportProfile)
                else None
            )
            if probes is None:
                self.include_storage = True
            elif (profile.periodic, probes) not in self.diagnostics:
                self.diagnostics.append((profile.periodic, probes))
        # A legacy hook can also inspect other storage. Keep the declared
        # paths, including class attributes that are absent from vars(frame).
        self.modes += tuple(mode for mode in modes if mode not in self.modes)

    def revision(
        self,
        frame: object,
        strict: bool,
        options: dict[str, Any],
        *,
        notices: bool = True,
        reuse_inputs: Revision | None = None,
    ) -> Revision:
        from molop.io.codecs._export.revision import frame_revision

        return frame_revision(
            frame,
            self.modes,
            strict=strict,
            options=options,
            diagnostics=self.diagnostics if notices else (),
            include_storage=self.include_storage,
            reuse_inputs=reuse_inputs,
        )


@dataclass(slots=True)
class PreflightCache:
    """Data shared by successive checks of the same writer and fixed selection."""

    records: RecordCache | None = None
    dependencies: ExportDependencies = field(default_factory=ExportDependencies)
    destination_request: WriterDestination | None = None
    destination: PreparedPaths | None = None
    fallback: PreflightCache | None = None
    geometry_hints: dict[int, GeometryHint] | None = None
    checked_profile: bool = False

    @classmethod
    def for_indices(
        cls, indices: tuple[int, ...], dependencies: ExportDependencies | None = None
    ) -> PreflightCache:
        from molop.io.codecs._export.records import RecordCache

        return cls(
            RecordCache() if len(set(indices)) > 1 else None,
            dependencies or ExportDependencies(),
        )

    def discard(self, changed: set[int] | None) -> None:
        """Remove stale records even if selection fails before a writer is reached."""
        # A new check can succeed or stop at a different frame.
        self.geometry_hints = None
        if self.records is not None:
            if not self.checked_profile:
                # No warning inputs were observed while this check failed.
                self.records.forget_warnings()
            self.records.discard(changed)
        self.checked_profile = False
        if self.fallback is not None:
            self.fallback.discard(changed)

    def hint_changed(self, index: int, frame: object) -> bool:
        if self.geometry_hints and (hint := self.geometry_hints.get(index)) and hint.changed(frame):
            return True
        return self.fallback is not None and self.fallback.hint_changed(index, frame)

    def uses_notices(self) -> bool:
        return self.checked_profile or (self.fallback is not None and self.fallback.uses_notices())


@dataclass(slots=True, repr=False)
class ExportWatch:
    """Bind a replayable request to the versions of its selected frames."""

    check: Callable[..., ExportOutcome]
    indices: tuple[int, ...]
    options: dict[str, Any]
    strict: bool
    cache: PreflightCache
    _versions: dict[int, Revision | None] = field(default_factory=dict)
    _options_version: Revision | None = None
    _lazy: dict[int, weakref.ReferenceType[Any]] = field(default_factory=dict)

    def _read_options(self) -> Revision:
        from molop.io.codecs._export.revision import options_revision

        shared = _shared.get()
        paths = self.cache.dependencies.option_paths(self.options)
        if shared is not None:
            return shared.version(self.options, self.strict, paths)
        return options_revision(self.options, strict=self.strict, paths=paths)

    def capture(self, selected: Sequence[Any]) -> None:
        self._options_version = self._read_options()
        notices = self.cache.uses_notices()
        for index, frame in zip(self.indices, selected, strict=True):
            if index in self._versions:
                continue
            self._versions[index] = self.cache.dependencies.revision(
                frame, self.strict, self.options, notices=notices
            )
            with suppress(TypeError):
                self._lazy[index] = weakref.ref(frame)

    def _observed(
        self, source: Any, domain: WriterDomain
    ) -> Iterator[tuple[int, Revision | None, Any]]:
        """Visit the fixed selection without asking a lazy provider to parse again."""
        from molop.io.base_models.ChemFile import BaseChemFile
        from molop.io.codecs._shared.export_diagnostics import StoredFields

        frames = None
        if domain == "file":
            # Access the backing collection without triggering a lazy parse.
            frames = (
                source._frames_
                if isinstance(source, BaseChemFile)
                else getattr(StoredFields(source), "frames", None)
            )
        for index, old in self._versions.items():
            if domain == "frame":
                frame = source
            elif isinstance(frames, (tuple, list, deque, UserList)):
                frame = frames[index] if index < len(frames) else None
            else:
                # Lazy sequences can produce a new object on every access.
                # Observe the checked object only while it remains available.
                ref = self._lazy.get(index)
                if ref is None or (frame := ref()) is None:
                    continue
            yield index, old, frame

    def changes(self, source: Any, domain: WriterDomain) -> tuple[bool, set[int] | None]:
        """Return the edited indices. A shared option change affects every record."""
        updates: dict[int, Revision | None] = {}
        notices = self.cache.uses_notices()
        for index, old, frame in self._observed(source, domain):
            version = (
                None
                if frame is None
                else self.cache.dependencies.revision(
                    frame, self.strict, self.options, notices=notices
                )
            )
            same = (
                version == old
                if notices or version is None or old is None
                else version.same_inputs(old)
            )
            if not same or self.cache.hint_changed(index, frame):
                updates[index] = version
        options = self._read_options()
        shared = options != self._options_version
        if not shared and not updates:
            return False, set()
        self._versions.update(updates)
        self._options_version = options
        return True, None if shared else set(updates)

    def refresh(
        self, source: object, changed: set[int] | None, domain: WriterDomain
    ) -> ExportOutcome:
        try:
            notices = self.cache.uses_notices()
            self.cache.discard(changed)
            result = self.check(source, cache=self.cache)
            if not notices and self.cache.uses_notices():
                # A previously blocked check now has loss information. Only
                # collect these new signals, preserving the data signatures.
                for index, version, frame in self._observed(source, domain):
                    if version is not None and frame is not None:
                        self._versions[index] = self.cache.dependencies.revision(
                            frame, self.strict, self.options, reuse_inputs=version
                        )
            return result
        except BaseException:
            # An interruption before a replacement report exists must retry
            # the check, even if the next call sees the same inputs.
            self._options_version = None
            raise


@dataclass(slots=True, repr=False)
class ExportSelection:
    """Keep the public check immutable while replacing its private execution plan."""

    domain: WriterDomain
    work: PreparedExport | None
    watch: ExportWatch | None = None
    latest: ExportOutcome | None = None
    lock: RLock = field(default_factory=RLock)

    def current(self, source: object, original: ExportOutcome) -> ExportOutcome:
        """Called under the owning selection or batch lock, before any output is used."""
        if self.watch is not None:
            stale, changed = self.watch.changes(source, self.domain)
            if stale:
                # Discard both successful renders and cached failures before a
                # replacement can fail. Never fall back to old bytes on error.
                self.work = None
                checked = self.watch.refresh(source, changed, self.domain)
                self.latest = replace(checked)
                if checked._prepared is not None:
                    self.work = checked._prepared.work
        return self.latest if self.latest is not None else original
