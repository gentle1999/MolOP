"""Small mutation counters shared by native array views used in export plans."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from typing import Any, SupportsIndex, get_args, get_origin

import numpy as np
from pint.facets.plain import PlainQuantity


@dataclass(slots=True)
class _Revision:
    value: int = 0


class RevisionList(list[Any]):
    """Base for validated lists whose elements are immutable."""

    __slots__ = ("_export_revision",)

    def __init__(self, values: Iterable[Any] = ()) -> None:
        super().__init__(values)
        self._export_revision = 0

    def _written(self) -> None:
        self._export_revision += 1


class _ArrayList(list[Any]):
    """Wrap new rows appended to an array-valued field, e.g. normal modes."""

    __slots__ = ()

    def __setitem__(self, index: Any, value: Any) -> None:
        if isinstance(index, slice):
            super().__setitem__(index, (track_field(item) for item in value))
        else:
            super().__setitem__(index, track_field(value))

    def append(self, value: Any) -> None:
        super().append(track_field(value))

    def extend(self, values: Iterable[Any]) -> None:
        super().extend([track_field(item) for item in values])

    def insert(self, index: SupportsIndex, value: Any) -> None:
        super().insert(index, track_field(value))

    def __iadd__(self, values: Iterable[Any]) -> _ArrayList:  # type: ignore[misc]
        self.extend(values)
        return self


class _ArrayDict(dict[Any, Any]):
    """Keep replacement matrices tracked when a field is edited by key."""

    __slots__ = ()

    def __setitem__(self, key: Any, value: Any) -> None:
        super().__setitem__(key, track_field(value))

    def update(self, *args: Any, **kwargs: Any) -> None:
        for key, value in dict(*args, **kwargs).items():
            self[key] = value

    def setdefault(self, key: Any, default: Any = None) -> Any:
        if key not in self:
            self[key] = default
        return self[key]

    def __ior__(self, other: Any) -> _ArrayDict:  # type: ignore[misc]
        self.update(other)
        return self


class _FlatView:
    """Delegate to NumPy's non-subclassable flat iterator, observing its writes."""

    __slots__ = ("_iterator",)

    def __init__(self, iterator: Any) -> None:
        self._iterator = iterator

    def __getattr__(self, name: str) -> Any:
        return getattr(self._iterator, name)

    def __iter__(self) -> _FlatView:
        return self

    def __next__(self) -> Any:
        return next(self._iterator)

    def __len__(self) -> int:
        return len(self._iterator)

    def __getitem__(self, index: Any) -> Any:
        return self._iterator[index]

    def __setitem__(self, index: Any, value: Any) -> None:
        self._iterator[index] = value
        self._iterator.base._written()

    def __array__(self, *args: Any, **kwargs: Any) -> Any:
        return self._iterator.__array__(*args, **kwargs)

    def __eq__(self, other: object) -> Any:
        return self._iterator == other

    def __ne__(self, other: object) -> Any:
        return self._iterator != other

    def __lt__(self, other: Any) -> Any:
        return self._iterator < other

    def __gt__(self, other: Any) -> Any:
        return self._iterator > other

    def __le__(self, other: Any) -> Any:
        return self._iterator <= other

    def __ge__(self, other: Any) -> Any:
        return self._iterator >= other


class RevisionArray(np.ndarray):
    """A view over a model's numeric storage, with one counter per alias family.

    Plain ndarray aliases, including np.asarray(view), may bypass these hooks.
    Strict export checking fingerprints their contents independently.
    """

    __slots__ = ("_export_revision",)
    _export_revision: _Revision

    def __array_finalize__(self, source: Any) -> None:
        if isinstance(source, RevisionArray) and np.may_share_memory(self, source):
            self._export_revision = source._export_revision
        else:
            self._export_revision = _Revision()

    def _written(self) -> None:
        self._export_revision.value += 1

    def __setattr__(self, name: str, value: Any) -> None:
        super().__setattr__(name, value)
        if name in ("real", "imag"):
            self._written()

    def __setitem__(self, index: Any, value: Any) -> None:
        super().__setitem__(index, value)
        self._written()

    @property
    def flat(self) -> Any:
        return _FlatView(super().flat)

    @flat.setter
    def flat(self, values: Any) -> None:
        self.flat[:] = values

    def fill(self, value: Any) -> None:
        super().fill(value)
        self._written()

    def put(self, indices: Any, values: Any, mode: Any = "raise") -> None:
        # A bad index can fail after writes to earlier items.
        try:
            super().put(indices, values, mode=mode)
        finally:
            self._written()

    def sort(self, *args: Any, **kwargs: Any) -> None:
        super().sort(*args, **kwargs)
        self._written()

    def partition(self, *args: Any, **kwargs: Any) -> None:
        super().partition(*args, **kwargs)
        self._written()

    def setfield(self, *args: Any, **kwargs: Any) -> None:
        super().setfield(*args, **kwargs)
        self._written()

    def byteswap(self, inplace: bool = False) -> Any:
        result = super().byteswap(inplace)
        if inplace:
            self._written()
        return result

    def __array_ufunc__(self, ufunc: Any, method: Any, *args: Any, **kwargs: Any) -> Any:
        """Observe out= and ufunc.at writes that bypass ndarray.__setitem__."""
        outputs = kwargs.get("out", ())
        if outputs:
            kwargs["out"] = tuple(_plain_array(value) for value in outputs)
        inputs = tuple(_plain_array(value) for value in args)
        try:
            result = super().__array_ufunc__(ufunc, method, *inputs, **kwargs)
        except FloatingPointError:
            # Under np.errstate(raise), errors are reported after outputs changed.
            for target in args[:1] if method == "at" else outputs:
                if isinstance(target, RevisionArray):
                    target._written()
            raise
        if result is NotImplemented:
            return result
        if method == "at":
            if isinstance(args[0], RevisionArray):
                args[0]._written()
            return result
        results = result if isinstance(result, tuple) else (result,)
        returned = []
        for index, value in enumerate(results):
            target = outputs[index] if outputs else None
            if isinstance(target, RevisionArray):
                target._written()
            returned.append(target if target is not None else _track_array(value))
        return returned[0] if len(returned) == 1 else tuple(returned)

    def __array_function__(self, function: Any, types: Any, args: Any, kwargs: Any) -> Any:
        result = super().__array_function__(function, types, args, kwargs)
        if result is not NotImplemented:
            target = kwargs.get("out")
            if function in (np.copyto, np.putmask, np.place, np.fill_diagonal, np.put_along_axis):
                target = args[0] if args else kwargs.get("dst", kwargs.get("a", kwargs.get("arr")))
            if isinstance(target, RevisionArray):
                target._written()
        return result

    def __reduce_ex__(self, protocol: SupportsIndex) -> tuple[Any, tuple[Any, ...]]:
        # Keep the underlying array visible to joblib's NumPy transport.
        return _track_array, (np.asarray(self),)


def _plain_array(value: Any) -> Any:
    return np.asarray(value) if isinstance(value, RevisionArray) else value


def as_native_array(value: Any) -> np.ndarray:
    """Like np.asarray, preserving the shared counter of native inputs."""
    return value if isinstance(value, RevisionArray) else np.asarray(value)


def _track_array(value: Any) -> Any:
    # Do not discard masks, memory mapping or behavior of third-party subclasses.
    if type(value) is np.ndarray:
        return value.view(RevisionArray)
    return value


def revision_of(value: object) -> int | None:
    """Return the current native mutation count, or None for an untracked value."""
    if isinstance(value, PlainQuantity):
        value = value.magnitude
    if isinstance(value, RevisionArray):
        return value._export_revision.value
    if isinstance(value, RevisionList):
        return value._export_revision
    return None


def contains_array(annotation: Any) -> bool:
    """Identify array-bearing fields once, when a model class is defined."""
    origin = get_origin(annotation)
    cls = origin or annotation
    if isinstance(cls, type) and issubclass(cls, (np.ndarray, PlainQuantity)):
        return True
    return any(contains_array(arg) for arg in get_args(annotation))


def track_field(value: Any) -> Any:
    """Wrap declared native inputs at model construction or field replacement."""
    if isinstance(value, PlainQuantity):
        magnitude = value.magnitude
        tracked = _track_array(magnitude)
        return value if tracked is magnitude else type(value)(tracked, value.units)
    if type(value) is list:
        return _ArrayList(track_field(item) for item in value)
    if type(value) is tuple:
        return tuple(track_field(item) for item in value)
    if type(value) is dict:
        return _ArrayDict((key, track_field(item)) for key, item in value.items())
    return _track_array(value)
