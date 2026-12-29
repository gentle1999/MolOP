"""Non-evaluating frame inspection and composable export diagnostics.

An implementation opts in by declaring a profile. Source codecs may describe
native fields that other writers would discard, even on a duck-typed frame.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from inspect import getattr_static
from types import MemberDescriptorType
from typing import Any, TypeVar

from pydantic import BaseModel

from molop.io.codec_types import ConversionWarning


_MISSING = object()
_PROBE = "_diagnostic_inputs"
_PYDANTIC_LOOKUP = vars(BaseModel).get("__getattr__")


def static_field(source: object, name: str, default: Any) -> Any:
    """Read stored fields and descriptors without invoking a provider's getters."""
    if not isinstance(source, BaseModel):
        return getattr_static(source, name, default)
    # Pydantic exposes extras via __getattr__, which getattr_static cannot see.
    # Look in the model's storage first, even if a property masks a field.
    value = source.__dict__.get(name, _MISSING)
    if value is not _MISSING:
        return value
    extra = source.__pydantic_extra__
    if extra is not None and name in extra:
        return extra[name]
    for cls in type(source).__mro__:
        if name in cls.__dict__:
            return cls.__dict__[name]
    return default


class StoredFields:
    """A diagnostic must not load data that the writer never requested.

    Inspect instance fields, ordinary class attributes and slots. Skip properties
    and dynamic lookups, which may reconstruct a graph or open a companion file.
    """

    __slots__ = ("_source",)

    def __init__(self, source: Any):
        self._source = source

    def is_instance(self, cls: type | tuple[type, ...]) -> bool:
        return isinstance(self._source, cls)

    def static(self, name: str, default: Any = None) -> Any:
        """Check for a descriptor without triggering a calculation."""
        return static_field(self._source, name, default)

    def is_dynamic(self, name: str) -> bool:
        """A descriptor or custom fallback may supply an unobservable value."""
        member = self.static(name, _MISSING)
        if member is _MISSING:
            # Native Pydantic extras were inspected by static_field already.
            # A third-party provider can supply an otherwise missing input
            # without storing it in the instance dictionary.
            provider = getattr_static(type(self._source), "__getattr__", None)
            return provider is not None and provider is not _PYDANTIC_LOOKUP
        return not isinstance(member, MemberDescriptorType) and hasattr(type(member), "__get__")

    def __getattr__(self, name: str) -> Any:
        value = static_field(self._source, name, _MISSING)
        if isinstance(value, MemberDescriptorType):
            return value.__get__(self._source)
        if value is _MISSING or hasattr(type(value), "__get__"):
            raise AttributeError(name)
        return value


def has_items(value: Any) -> bool:
    """Inspect a discarded column without testing the truth of a NumPy array."""
    if value is None:
        return False
    try:
        return len(value) > 0
    except TypeError:
        # A scalar in place of a column is still information we did not write.
        return True


@dataclass(frozen=True, slots=True)
class FrameMode:
    """The mode and conditional fields a writer selected for one frame."""

    name: str
    fields: tuple[str, ...] = ()


@dataclass(slots=True)
class ExportAnalysis:
    options: dict[str, Any]
    periodic: bool
    omitted: set[str] = field(default_factory=set)
    placeholders: set[str] = field(default_factory=set)
    notes: list[ConversionWarning] = field(default_factory=list)
    # Known after preparation. Static inspection and revision probes must
    # allow for every mode a lazy provider could have selected.
    selection: FrameMode | None = field(default=None, kw_only=True)

    @property
    def mode(self) -> str | None:
        return self.selection.name if self.selection is not None else None

    def note(self, code: str, message: str, fields: tuple[str, ...]) -> None:
        if not any(note.code == code for note in self.notes):
            self.notes.append(ConversionWarning(code, message, fields))

    def warnings(self) -> tuple[ConversionWarning, ...]:
        if self.omitted:
            names = tuple(sorted(self.omitted))
            self.note("information_loss", "Not preserved: " + ", ".join(names), names)
        if self.placeholders:
            names = tuple(sorted(self.placeholders))
            self.note(
                "zero_placeholder",
                "Missing values written as flagged zeros: " + ", ".join(names),
                names,
            )
        return tuple(self.notes)


ExportCheck = Callable[[ExportAnalysis, StoredFields], None]
_Check = TypeVar("_Check", bound=ExportCheck)


@dataclass(slots=True)
class DiagnosticInputs(ExportAnalysis):
    """The minimum information needed to tell whether a diagnostic may change.

    A loss of an entire column only depends on its presence. A diagnostic
    comparing values can request their normal version tracking in `paths`.
    """

    selected_paths: frozenset[str] = frozenset()
    paths: set[str] = field(default_factory=set)


DiagnosticProbe = Callable[[DiagnosticInputs, StoredFields], None]


def diagnostic_inputs(probe: DiagnosticProbe | None = None) -> Callable[[_Check], _Check]:
    """Declare additional diagnostic inputs beyond the mode's own dependencies.

    An empty declaration means all relevant values are already selected by
    the mode or its arguments. A legacy check without a declaration requires
    conservative tracking of the frame.
    """

    def declare(check: _Check) -> _Check:
        setattr(check, _PROBE, probe)
        return check

    return declare


def loss_flags(check: _Check) -> _Check:
    """Share a presence-only omission rule between a report and its revision."""
    return diagnostic_inputs(check)(check)


@dataclass(frozen=True, slots=True)
class ExportProfile:
    """Checks applied to a successful export, independent of its registered name."""

    checks: tuple[ExportCheck, ...]
    periodic: bool = False
    # This writer handles its own native fields, including conditional losses.
    native_metadata: ExportCheck | None = None

    def rules(self, metadata: tuple[ExportCheck, ...]) -> tuple[ExportCheck, ...]:
        return self.checks + tuple(c for c in metadata if c is not self.native_metadata)

    def probes(self, metadata: tuple[ExportCheck, ...]) -> tuple[DiagnosticProbe, ...] | None:
        """Unknown plugins keep full tracking, even when mixed with built-in checks."""
        rules = self.rules(metadata)
        if type(self) is not ExportProfile or any(not hasattr(c, _PROBE) for c in rules):
            return None
        return tuple(
            probe for check in rules if (probe := getattr(check, _PROBE, None)) is not None
        )

    def warnings(
        self,
        frames: Sequence[Any],
        options: dict[str, Any],
        metadata: tuple[ExportCheck, ...] = (),
        *,
        frame_modes: Sequence[FrameMode] | None = None,
    ) -> tuple[ConversionWarning, ...]:
        result = ExportAnalysis(options, self.periodic)
        checks = self.rules(metadata)
        for i, source in enumerate(frames):
            if frame_modes:
                result.selection = frame_modes[i]
            frame = StoredFields(source)
            for check in checks:
                check(result, frame)
        return result.warnings()


_OMITTED_RESULTS = (
    "hessian",
    "forces",
    "vibrations",
    "thermal_informations",
    "polarizability",
    "electronic_states",
    "multireference_result",
)


@loss_flags
def discarded_site_data(result: ExportAnalysis, frame: StoredFields) -> None:
    for name in ("stress", "fermi_energy"):
        if getattr(frame, name, None) is not None:
            result.omitted.add(name)
    for name in ("periodic_bonds", "site_properties"):
        if has_items(getattr(frame, name, None)):
            result.omitted.add(name)


@loss_flags
def discarded_cell(result: ExportAnalysis, frame: StoredFields) -> None:
    cell = getattr(frame, "cell", None)
    if cell is not None:
        result.omitted.add("cell")
    if getattr(frame, "pbc", None) is not None or (
        cell is not None and getattr(StoredFields(cell), "pbc", None) is not None
    ):
        result.omitted.add("pbc")


@loss_flags
def discarded_bonds(result: ExportAnalysis, frame: StoredFields) -> None:
    if getattr(frame, "topology_reconstruction_status", None) in {"provided", "succeeded"}:
        result.omitted.add("bonds")


@loss_flags
def discarded_results(
    result: ExportAnalysis, frame: StoredFields, *, vibrations: bool = True
) -> None:
    result.omitted.update(
        name
        for name in _OMITTED_RESULTS
        if (vibrations or name != "vibrations") and getattr(frame, name, None) is not None
    )


@loss_flags
def discarded_orbitals(result: ExportAnalysis, frame: StoredFields) -> None:
    for name in ("molecular_orbitals", "wavefunction"):
        if getattr(frame, name, None) is not None:
            result.omitted.add(name)


@loss_flags
def discarded_energies(result: ExportAnalysis, frame: StoredFields) -> None:
    if getattr(frame, "energies", None) is not None:
        result.omitted.add("energies")


@loss_flags
def discarded_grid(result: ExportAnalysis, frame: StoredFields) -> None:
    if getattr(frame, "grid", None) is not None:
        result.omitted.add("grid")


STRUCTURE_CHECKS: tuple[ExportCheck, ...] = (
    discarded_site_data,
    discarded_results,
    discarded_orbitals,
    discarded_energies,
    discarded_grid,
)
MOLECULE_CHECKS = (*STRUCTURE_CHECKS, discarded_cell)
GRAPH_PROFILE = ExportProfile(MOLECULE_CHECKS)
