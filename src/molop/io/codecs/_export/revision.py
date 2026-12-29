"""Detect edits to the inputs borrowed by a reusable export plan.

Revisions contain only dependencies selected by the writer. A missing dependency
is itself observable. Undeclared writers retain the conservative full-record
fallback. No signature owns a frame, an array or a computed property.
"""

from __future__ import annotations

import hashlib
import weakref
from collections import OrderedDict, UserDict, UserList, deque
from collections.abc import Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass
from functools import cached_property, lru_cache
from inspect import getattr_static
from types import GetSetDescriptorType, MappingProxyType, MemberDescriptorType
from typing import Any

import numpy as np
from pint.facets.plain import PlainQuantity

from molop.io.base_models._export_tracking import revision_of
from molop.io.base_models.Bases import BaseDataClassWithUnit
from molop.io.codecs._shared.export_diagnostics import (
    DiagnosticInputs,
    DiagnosticProbe,
    StoredFields,
    static_field,
)
from molop.io.codecs._shared.graph_revision import graph_records
from molop.io.codecs.writer_requirements import WriterMode
from molop.utils.arrays import iter_array_chunks


_MISSING = object()
_SMALL_ARRAY_BYTES = 4096
_SELECTION_ERRORS = (ArithmeticError, AttributeError, LookupError, TypeError, ValueError)
_Paths = dict[str, Any]


@dataclass(frozen=True, slots=True, repr=False, eq=False)
class Revision:
    """An immutable digest with non-owning identities for the original arrays.

    After a render, neither the previous array nor its allocation need be alive.
    A replacement can reuse both addresses. Compare live referents by identity
    instead of comparing weak references, which would call ndarray.__eq__.
    """

    _digest: bytes
    _arrays: tuple[weakref.ReferenceType[np.ndarray], ...]
    _diagnostics: Revision | None = None

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, Revision):
            return NotImplemented
        return self.same_inputs(other) and self._diagnostics == other._diagnostics

    def same_inputs(self, other: Revision) -> bool:
        """Compare the inputs used before the optional loss report is reached."""
        return self is other or (
            self._digest == other._digest
            and len(self._arrays) == len(other._arrays)
            and all(
                (array := before()) is not None and array is after()
                for before, after in zip(self._arrays, other._arrays, strict=True)
            )
        )

    def __hash__(self) -> int:
        return hash((self._digest, self._diagnostics))


@lru_cache(maxsize=512)
def _paths(paths: frozenset[str]) -> _Paths:
    """Build a read-only projection tree. A None leaf selects its entire subtree."""
    result: _Paths = {}
    for path in sorted(paths):
        *parents, name = path.split(".")
        node = result
        for parent in parents:
            child = node.setdefault(parent, {})
            if child is None:
                break
            node = child
        else:
            node[name] = None
    return result


def _stored(value: object, name: str) -> Any:
    """Read ordinary class fields and slots without evaluating any property."""
    member = static_field(value, name, _MISSING)
    if isinstance(member, MemberDescriptorType) or (
        name == "__dict__" and isinstance(member, GetSetDescriptorType)
    ):
        try:
            return member.__get__(value)
        except AttributeError:
            return _MISSING
    if hasattr(type(member), "__get__"):
        return _MISSING
    return member


def _members(value: object) -> Iterator[tuple[str, Any]]:
    """Prefer actual storage over properties, including on Pydantic models."""
    declared = vars(type(value)).get("__pydantic_fields__", ())
    # Native models already expose validated storage. Reserve descriptor
    # inspection for objects with unknown storage and dynamically loaded data.
    if isinstance(value, BaseDataClassWithUnit):
        stores = (value.__dict__, value.__pydantic_extra__)
    else:
        stores = (_stored(value, "__dict__"), _stored(value, "__pydantic_extra__"))
    for fields in stores:
        if isinstance(fields, dict):
            for key, item in dict.items(fields):
                if (
                    isinstance(key, str)
                    and not key.startswith("_")
                    and (
                        key in declared
                        or not isinstance(getattr_static(type(value), key, None), cached_property)
                    )
                ):
                    yield key, item
    for cls in type(value).__mro__:
        slots = vars(cls).get("__slots__", ())
        for name in (slots,) if isinstance(slots, str) else slots:
            if not name.startswith("_") and (item := _stored(value, name)) is not _MISSING:
                yield name, item


def _revision(value: object) -> int | str | bytes | None:
    if type(value) in (np.ndarray, list):
        return None
    tracked = revision_of(value)
    if tracked is not None:
        return tracked
    # A third-party provider can advertise a counter without running a getter.
    for name in ("__molop_revision__", "revision"):
        stored = _stored(value, name)
        if type(stored) in (str, bytes, int):
            return stored
        if isinstance(stored, np.integer):
            return int(stored)
    return None


class _Signature:
    def __init__(self, strict: bool):
        self.strict = strict
        self.digest = hashlib.blake2b(digest_size=24)
        self.active: set[int] = set()
        self.arrays: list[weakref.ReferenceType[np.ndarray]] = []

    def finish(self, diagnostics: Revision | None = None) -> Revision:
        return Revision(self.digest.digest(), tuple(self.arrays), diagnostics)

    def _tag(self, *metadata: Any) -> None:
        # Only small, built-in metadata. Never repr() a model, provider or array.
        self.digest.update(repr(metadata).encode("utf-8", "surrogatepass"))
        self.digest.update(b"\0")

    def unresolved(self, error: Exception) -> None:
        # Consecutive invalid values can yield distinct diagnostics of the
        # same type. Keep plain messages without formatting arbitrary objects.
        self._tag("unresolved", type(error).__name__)
        for arg in error.args:
            if type(arg) in (str, bytes, int, float, bool, type(None)):
                self.add(arg)
            else:
                self._tag(id(type(arg)))

    def project(self, frame: object, paths: set[str]) -> None:
        # Two modes can select different paths with equally absent leaves.
        self._tag(id(frame), tuple(sorted(paths)))
        self.add(frame, paths=None if "" in paths else _paths(frozenset(paths)))

    def _array_contents(self, array: np.ndarray) -> None:
        if array.dtype.names:
            for name in array.dtype.names:
                self._array_contents(array[name])
            return
        for chunk in iter_array_chunks(array):
            if array.dtype.hasobject:
                for item in chunk:
                    self.add(item)
            else:
                # A memory-order span is not necessarily C contiguous. Bound
                # conversions by bytes as well, for wide fixed-width strings.
                size = max(1, (512 * 1024) // max(1, chunk.itemsize))
                for start in range(0, chunk.size, size):
                    block = np.ascontiguousarray(chunk[start : start + size])
                    self.digest.update(block.view(np.uint8).data)

    def _array(self, value: np.ndarray) -> None:
        array = np.asarray(value)
        version = _revision(value)
        self._tag(array.shape, array.strides, str(array.dtype), array.ctypes.data, version)
        if self.strict or (version is None and array.nbytes <= _SMALL_ARRAY_BYTES):
            self._array_contents(array)
        if isinstance(value, np.ma.MaskedArray):
            self.add(_stored(value, "_mask"))

    def _project(self, value: object, paths: _Paths) -> None:
        """Read only selected storage, including slots, extras and explicit private paths."""
        if isinstance(value, UserDict):
            value = value.data
        mapping = value if isinstance(value, (dict, MappingProxyType)) else None
        data: object
        if isinstance(value, BaseDataClassWithUnit):
            data, extra = value.__dict__, value.__pydantic_extra__
        elif mapping is not None:
            data, extra = mapping, None
        elif isinstance(value, Mapping):
            # A custom mapping may compute values in __getitem__. Observe its
            # stored state instead of calling arbitrary lookups during reuse.
            self._record(value)
            return
        else:
            data = _stored(value, "__dict__")
            extra = _stored(value, "__pydantic_extra__")
        for name, subpaths in paths.items():
            if mapping is not None and name == "*":
                # A writer may emit a column per key in insertion order.
                # Keep dotted and numeric keys intact, selecting only the
                # fields it reads from each record.
                self._tag(name)
                if subpaths is None:
                    for key in mapping:
                        self.add(key)
                    self._tag("end")
                else:
                    self._record(value, paths=subpaths)
                continue
            if isinstance(data, dict):
                item = dict.get(data, name, _MISSING)
            elif isinstance(data, MappingProxyType):
                item = data.get(name, _MISSING)
            else:
                item = _MISSING
            if item is _MISSING and isinstance(extra, dict):
                item = dict.get(extra, name, _MISSING)
            if item is _MISSING and mapping is None:
                item = _stored(value, name)
            self._tag(name, item is not _MISSING)
            if item is not _MISSING:
                self.add(item, paths=subpaths)
        self._tag("end")

    def _record(self, value: object, *, paths: _Paths | None = None) -> None:
        members: Iterable[tuple[Any, Any]]
        if isinstance(value, OrderedDict):
            # move_to_end changes iteration order without moving the keys in
            # the underlying dict. Some writers emit entries in that order.
            members = OrderedDict.items(value)
        elif isinstance(value, dict):
            members = dict.items(value)
        elif isinstance(value, MappingProxyType):
            members = value.items()
        else:
            members = _members(value)
        for name, item in members:
            self.add(name)
            self.add(item, paths=paths)
        self._tag("end")

    def _rows(self, value: Sequence[Any], paths: _Paths) -> None:
        """Select row indices, named columns, or a position in every row via *.index."""
        columns = {key: path for key, path in paths.items() if key != "*" and not key.isdecimal()}
        if "*" in paths:
            self._tag(len(value))
            if (subpaths := paths["*"]) is not None:
                for row in value:
                    self.add(row, paths=subpaths)
        if columns:
            self._tag(len(value))
            for row in value:
                self.add(row, paths=columns)
        for name, subpaths in paths.items():
            if name.isdecimal():
                index = int(name)
                self._tag(name, index < len(value))
                if index < len(value):
                    self.add(value[index], paths=subpaths)
        self._tag("end")

    def add(self, value: Any, *, paths: _Paths | None = None, root: bool = False) -> None:
        kind = type(value)
        if value is None or kind in (bool, int, float, complex):
            self._tag(value)
            return
        if kind in (str, bytes) and len(value) > 256 and not self.strict:
            # Python caches the hash of immutable text and byte strings. In
            # particular, do not re-encode long inputs on every cache lookup.
            self._tag(id(kind), len(value), hash(value))
            return
        if kind is str:
            if len(value) <= 256:
                self._tag(value)
                return
            self._tag("text", len(value))
            for start in range(0, len(value), 65536):
                self.digest.update(value[start : start + 65536].encode("utf-8", "surrogatepass"))
            return
        if kind is bytes:
            self._tag("bytes", len(value))
            self.digest.update(value)
            return
        if isinstance(value, np.generic):
            self._tag(str(value.dtype))
            self._array_contents(np.asarray(value))
            return

        identity = id(value)
        self._tag(id(kind), None if root or paths is not None else identity)
        if identity in self.active:
            self._tag("cycle")
            return
        self.active.add(identity)
        try:
            if isinstance(value, np.ndarray):
                self.arrays.append(weakref.ref(value))
                self._array(value)
            elif isinstance(value, PlainQuantity):
                self._tag(tuple(value._units.items()))
                self.add(value._magnitude)
            elif isinstance(value, (bytearray, memoryview)):
                self._array(np.asarray(value))
            elif paths and isinstance(value, (list, tuple, UserList)):
                self._rows(value, paths)
            elif isinstance(value, (list, tuple, set, frozenset, deque, UserList)):
                version = _revision(value) if isinstance(value, list) else None
                self._tag(len(value), version)
                if self.strict or version is None:
                    for item in value:
                        self.add(item, paths=paths)
            elif isinstance(value, (dict, MappingProxyType)):
                if paths is not None:
                    self._project(value, paths)
                else:
                    self._tag(len(value))
                    self._record(value)
            else:
                self._tag(_revision(value))
                if paths is not None:
                    self._project(value, paths)
                elif (records := graph_records(value, strict=self.strict)) is None:
                    self._record(value)
                else:
                    for row in records:
                        if isinstance(row, str):
                            self.add(row)
                        else:
                            self._tag(*row)
        finally:
            self.active.remove(identity)


def _covered(path: str, selected: frozenset[str]) -> bool:
    """A selected parent already covers all the fields beneath it."""
    while path:
        if path in selected:
            return True
        path = path.rpartition(".")[0]
    return "" in selected


def frame_revision(
    frame: object,
    modes: tuple[WriterMode, ...],
    *,
    strict: bool,
    options: dict[str, Any] | None = None,
    diagnostics: Sequence[tuple[bool, tuple[DiagnosticProbe, ...]]] = (),
    include_storage: bool = False,
    reuse_inputs: Revision | None = None,
) -> Revision:
    """Use the active paths for a request and all candidates for a static inspection."""
    signature = _Signature(strict)
    if not modes:
        if reuse_inputs is not None:
            return reuse_inputs
        signature.add(frame)
        return signature.finish()

    source = StoredFields(frame)
    paths: set[str] = set()
    for mode in modes:
        try:
            paths.update(mode.paths if options is None else mode.dependency_paths(source, options))
        except _SELECTION_ERRORS as error:
            # Let the writer report malformed inputs. Keep all candidates for
            # the affected mode so that a repair can change the selected mode.
            signature.unresolved(error)
            paths.update(mode.paths)
    if include_storage:
        # A plugin without a diagnostic declaration may read any stored
        # field. Merge its fallback with the projection to scan each once.
        paths.update(name for name, _ in _members(frame))
    notices = None
    if diagnostics:
        # A failed input check can stop before any omission rules run. Keep
        # those signals separate, so they cannot invalidate the failure.
        notices = _Signature(strict)
        selected = frozenset(paths)
        extra: set[str] = set()
        for periodic, probes in diagnostics:
            inputs = DiagnosticInputs(options or {}, periodic, selected_paths=selected)
            for probe in probes:
                try:
                    probe(inputs, source)
                except _SELECTION_ERRORS as error:
                    notices.unresolved(error)
            notices._tag(
                tuple(sorted(inputs.omitted)),
                tuple(sorted(inputs.placeholders)),
                tuple((note.code, note.message, note.fields) for note in inputs.notes),
            )
            extra.update(path for path in inputs.paths if not _covered(path, selected))
        if extra:
            notices.project(frame, extra)

    report = notices.finish() if notices is not None else None
    if reuse_inputs is not None:
        # Repair reached the warning phase for the first time. The refresh
        # already checked these arrays, including any strict fingerprints.
        return Revision(reuse_inputs._digest, reuse_inputs._arrays, report)
    signature.project(frame, paths)
    return signature.finish(report)


def options_revision(
    options: object, *, strict: bool, paths: frozenset[str] | None = None
) -> Revision:
    """Check the caller's mutable argument values, independent of a kwargs wrapper."""
    signature = _Signature(strict)
    if paths is not None:
        signature._tag(tuple(sorted(paths)))
    signature.add(
        options,
        root=isinstance(options, dict),
        paths=_paths(paths) if paths is not None else None,
    )
    return signature.finish()
