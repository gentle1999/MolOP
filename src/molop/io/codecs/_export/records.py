"""Reuse checked records while letting each writer assemble and validate its file."""

from __future__ import annotations

from collections.abc import Callable, Iterator, Mapping, Sequence
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass, replace
from typing import Any, Generic, TypeVar

from molop.io.codec_exceptions import ConversionError
from molop.io.codecs._export.prepared import raise_export_failure, record_inputs, require_in_process
from molop.io.codecs._shared.export_diagnostics import (
    ExportAnalysis,
    ExportCheck,
    ExportProfile,
    StoredFields,
)
from molop.io.export_report import (
    CachedWriterFailure,
    ExportFailure,
    WriterDiagnostics,
    current_diagnostics,
    export_failure,
    record_diagnostics,
)

from ...codec_types import ConversionWarning, WriterPlan


_Fields = TypeVar("_Fields")
_Value = TypeVar("_Value")
_Notes = tuple[tuple[str, ...], tuple[str, ...], tuple[ConversionWarning, ...]]
_active: ContextVar[tuple[RecordCache, WriterDiagnostics | None] | None] = ContextVar(
    "export_records", default=None
)


@dataclass(slots=True)
class RenderedRecord(Generic[_Value]):
    value: _Value
    diagnostics: WriterDiagnostics | None

    def __call__(self) -> _Value:
        if self.diagnostics is not None:
            self.diagnostics.replay()
        return self.value


@dataclass(slots=True)
class ExportRecord(Generic[_Fields, _Value]):
    fields: _Fields
    work: WriterPlan[_Value]
    diagnostics: WriterDiagnostics | None
    in_process: bool

    @property
    def result(self) -> RenderedRecord[_Value] | None:
        return self.work.render if isinstance(self.work.render, RenderedRecord) else None

    def remember(self, result: RenderedRecord[_Value]) -> None:
        # Drop working graphs, guards and the projection in the owning
        # process, including when another process rendered this record.
        self.work = WriterPlan(result, bundles=self.work.bundles, in_process=self.work.in_process)

    def render(self) -> _Value:
        if (cached := self.result) is not None:
            return cached()
        with record_diagnostics() as diagnostics:
            value = self.work.render()
        messages = diagnostics if diagnostics.warnings or diagnostics.modes else None
        self.remember(RenderedRecord(value, messages))
        return value

    def plan(self) -> WriterPlan[_Value]:
        if isinstance(self.work.render, RenderedRecord):
            return self.work
        return replace(self.work, render=self.render)


class RecordCache:
    """One fixed file selection and writer configuration, keyed by source index.

    Only the selected record plans travel to a worker. The cache and its
    invalidation state belong to the owning check, which serializes updates.
    """

    def __init__(self) -> None:
        self._writer: object | None = None
        self._records: dict[int, ExportRecord[Any, Any]] = {}
        self._notes: dict[int, _Notes] = {}
        self._failed: dict[int, tuple[ExportFailure, WriterDiagnostics]] = {}

    def pending(self) -> tuple[ExportRecord[Any, Any], ...]:
        return tuple(record for record in self._records.values() if record.result is None)

    def forget_warnings(self) -> None:
        """Retain checked data and rendered records while a failure hides warnings."""
        self._notes.clear()

    def discard(self, changed: set[int] | None) -> None:
        # Drop all changed entries first. A failure preparing one of them
        # must not leave an older version of a later entry in the cache.
        if changed is None:
            self._records.clear()
            self._notes.clear()
            self._failed.clear()
        else:
            for index in changed:
                self._records.pop(index, None)
                self._notes.pop(index, None)
                self._failed.pop(index, None)

    @contextmanager
    def preparing(self) -> Iterator[None]:
        token = _active.set((self, current_diagnostics()))
        try:
            yield
        finally:
            _active.reset(token)

    def warnings(
        self,
        profile: ExportProfile,
        indices: Sequence[int],
        selected: Sequence[Any],
        options: dict[str, Any],
        metadata: tuple[ExportCheck, ...],
    ) -> tuple[ConversionWarning, ...]:
        """Merge field sets before formatting notes, including duplicate selections."""
        if type(profile) is not ExportProfile:
            return profile.warnings(selected, options, metadata)
        combined = ExportAnalysis(options, profile.periodic)
        checks = profile.rules(metadata)
        for index, source in zip(indices, selected, strict=True):
            findings = self._notes.get(index)
            if findings is None:
                analysis = ExportAnalysis(options, profile.periodic)
                record = self._records.get(index)
                if record is not None and record.diagnostics is not None:
                    modes = record.diagnostics.frame_modes
                    if len(modes) == 1:
                        analysis.selection = modes[0]
                frame = StoredFields(source)
                for check in checks:
                    check(analysis, frame)
                # Keep just the findings, never the options or the source.
                findings = (
                    tuple(analysis.omitted),
                    tuple(analysis.placeholders),
                    tuple(analysis.notes),
                )
                self._notes[index] = findings
            omitted, placeholders, notes = findings
            combined.omitted.update(omitted)
            combined.placeholders.update(placeholders)
            for note in notes:
                combined.note(note.code, note.message, note.fields)
        return combined.warnings()


def _cache() -> RecordCache | None:
    # A nested conversion inside a provider owns its own diagnostic scope.
    active = _active.get()
    return active[0] if active is not None and active[1] is current_diagnostics() else None


def bind_record_cache(writer: object) -> None:
    """A fallback or replacement writer cannot consume a previous candidate's records."""
    cache = _cache()
    if cache is not None and writer is not cache._writer:
        cache.discard(None)
        cache._writer = writer


def reusing_records() -> bool:
    return _cache() is not None


def prepare_part(
    index: int,
    prepare: Callable[[int], tuple[_Fields, WriterPlan[_Value]]],
) -> tuple[_Fields, WriterPlan[_Value]]:
    """Retain per-record work plus the fields needed for file-level constraints."""
    cache = _cache()
    if cache is None:
        return prepare(index)
    if index in cache._failed:
        failure, notes = cache._failed[index]
        notes.replay()
        if failure.code == "missing_data":
            # Recalculate the hint in the context of the current selection.
            raise_export_failure(failure)
        raise CachedWriterFailure(failure)
    record = cache._records.get(index)
    if record is None:
        # An internal helper may itself support independent record selections.
        token = _active.set(None)
        try:
            with record_inputs() as inputs, record_diagnostics() as diagnostics:
                try:
                    fields, work = prepare(index)
                except (TypeError, ValueError, ArithmeticError, IndexError) as exc:
                    # ConversionError lets the registry try a fallback writer.
                    if not isinstance(exc, ConversionError):
                        cache._failed[index] = export_failure(exc), diagnostics
                    raise
        finally:
            _active.reset(token)
        messages = diagnostics if diagnostics.warnings or diagnostics.modes else None
        record = ExportRecord(fields, work, messages, inputs.in_process)
        cache._records[index] = record
    else:
        if record.diagnostics is not None:
            record.diagnostics.replay()
        if record.in_process:
            require_in_process()
    return record.fields, record.plan()


def prepare_record(index: int, prepare: Callable[[int], WriterPlan[_Value]]) -> WriterPlan[_Value]:
    """A record without cross-frame constraints needs only its own writer plan."""
    if _active.get() is None:
        return prepare(index)
    return prepare_part(index, lambda i: (None, prepare(i)))[1]


def render_records(
    indices: Sequence[int], plans: Mapping[int, WriterPlan[_Value]]
) -> Iterator[_Value]:
    """Replay selected records in order, rendering each source index once.

    Plans are keyed by the distinct indices in the selection. File headers
    and other context-sensitive output belong to the consuming writer.
    """
    if len(plans) == len(indices):
        for index in indices:
            yield plans[index].render()
        return
    results = {i: task.render() for i, task in plans.items()}
    for index in indices:
        yield results[index]
