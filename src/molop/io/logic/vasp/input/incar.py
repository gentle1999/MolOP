"""Create INCAR controls without inferring any electronic or numerical settings."""

from __future__ import annotations

from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass
from math import isfinite
from numbers import Real
from typing import TypeAlias

import numpy as np

from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codecs._export.prepared import note_array_view
from molop.io.logic.qm.numeric import number
from molop.io.logic.vasp.input._text import control_lines
from molop.utils.arrays import all_finite


IncarScalar: TypeAlias = str | bool | int | float
IncarValue: TypeAlias = IncarScalar | Sequence[IncarScalar] | np.ndarray
IncarInput: TypeAlias = str | Mapping[str, IncarValue]
_VALUE = MolOPPattern(content_pattern=r"\S+", content_repeat=0)


def _tag(name: str) -> str:
    if not isinstance(name, str):
        raise TypeError("INCAR tag names must be strings")
    # VASP allows slash-delimited namespaces such as PLUGINS/STRUCTURE.
    for part in name.split("/"):
        if not (part and part.isascii() and part[0].isalpha() and part.replace("_", "").isalnum()):
            raise ValueError(f"Invalid INCAR tag {name!r}")
    return name.upper()


def _statements(text: str) -> Iterator[tuple[str, str]]:
    """Split unquoted assignments, preserving quoted blocks and continued values."""
    buffer: list[str] = []
    quoted = continued = False
    for line in control_lines(text, "INCAR"):
        # Long, plain MAGMOM rows need no character-by-character buffer.
        if not quoted and not continued and not any(char in line for char in '#!;{}"\\'):
            yield line.strip(), "\n"
            continue
        if continued and (not line.strip() or line.lstrip().startswith(("#", "!"))):
            raise ValueError("Missing INCAR continuation line")
        continued = False
        for char in line:
            if char == '"':
                quoted = not quoted
            if not quoted and char in "#!":
                break
            if not quoted and char in ";{}":
                yield "".join(buffer).strip(), char
                buffer.clear()
            else:
                buffer.append(char)
        if quoted:
            buffer.append("\n")
        elif buffer and buffer[-1] == "\\" and line.endswith("\\"):
            buffer[-1] = " "
            continued = True
        else:
            yield "".join(buffer).strip(), "\n"
            buffer.clear()
    if quoted:
        raise ValueError("Unclosed quoted INCAR value")
    if continued:
        raise ValueError("Missing INCAR continuation line")


def _check_value(tag: str, value: str) -> None:
    if not value:
        raise ValueError(f"Missing INCAR value for {tag}")
    quoted = value.startswith('"') and value.endswith('"') and value.count('"') == 2
    # A KSPACING assignment can be the entire sampling specification.
    if tag.rsplit("/", 1)[-1] in {"KSPACING", "KSPACING_OPT"}:
        message = f"INCAR {tag} must be a finite positive k-point spacing"
        try:
            spacing = number(value[1:-1] if quoted else value)
        except ValueError as exc:
            raise ValueError(message) from exc
        if not isfinite(spacing) or spacing <= 0:
            raise ValueError(message)
        return
    if quoted:
        return
    if any(char in value for char in '="\\'):
        raise ValueError(f"Invalid INCAR assignment for {tag}")
    if tag == "SYSTEM":
        return
    # Values may also be keywords or lists with a Fortran repeat count.
    for match in _VALUE.find_iter(value) or ():
        numeric = match.group().rsplit("*", 1)[-1]
        try:
            parsed = number(numeric)
        except ValueError:
            continue
        if not isfinite(parsed):
            raise ValueError(f"INCAR {tag} values must be finite")


def _assignments(rendered: str) -> Iterator[tuple[str, str]]:
    """Yield qualified names in source order, ignoring comments and quoted text."""
    if not isinstance(rendered, str):
        raise TypeError("INCAR text must be a string")
    groups: list[str] = []
    previous = "\n"
    for statement, separator in _statements(rendered):
        standalone = previous == separator == "\n"
        previous = separator
        if separator == "{":
            groups.append(_tag(statement))
            continue
        if statement:
            name, equals, value = statement.partition("=")
            if not equals:
                # Plain headings without reserved characters are comments in INCAR.
                if not standalone or '"' in statement or "\\" in statement:
                    raise ValueError(f"Invalid INCAR statement {statement!r}")
                continue
            yield "/".join([*groups, _tag(name.strip())]), value.strip()
        if separator == "}":
            if not groups:
                raise ValueError("Unexpected closing brace in INCAR")
            groups.pop()
    if groups:
        raise ValueError("Unclosed INCAR tag group")


def incar_tags(rendered: str) -> frozenset[str]:
    """Validate a complete INCAR and return upper-case, fully qualified tag names."""
    tags: set[str] = set()
    for tag, value in _assignments(rendered):
        if tag in tags:
            raise ValueError(f"Duplicate INCAR tag {tag}")
        _check_value(tag, value)
        tags.add(tag)
    if not tags:
        raise ValueError("INCAR requires at least one tag assignment")
    return frozenset(tags)


def uses_spacing(incar: object) -> bool:
    """Inspect just the active sampling directive, without validating its values."""
    if isinstance(incar, str):
        return any(name == "KSPACING" for name, _ in _assignments(incar))
    if isinstance(incar, Mapping):
        return any(isinstance(name, str) and name.upper() == "KSPACING" for name in incar)
    return False


def _scalar(value: object) -> IncarScalar:
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, (int, np.integer)):
        return int(value)
    if isinstance(value, (Real, np.floating)):
        scalar = float(value)
        if not isfinite(scalar):
            raise ValueError("INCAR numeric values must be finite")
        return scalar
    if isinstance(value, str):
        if not value.strip() or "\0" in value or value.splitlines() != [value]:
            raise ValueError("INCAR mapping values must be non-empty single-line strings")
        if any(char in value for char in '#!;={}\\"'):
            raise ValueError("Use INCAR text for comments, quoted values or multiple statements")
        return value.strip()
    raise TypeError("INCAR values must be strings, booleans, real numbers or flat sequences")


def _encode(value: IncarScalar) -> str:
    if isinstance(value, bool):
        return ".TRUE." if value else ".FALSE."
    return str(value)


@dataclass(frozen=True, slots=True)
class IncarPlan:
    tags: frozenset[str]
    entries: tuple[tuple[str, Sequence[IncarScalar] | np.ndarray], ...] = ()
    text: str | None = None

    def render(self) -> str:
        if self.text is not None:
            return self.text
        return "".join(
            f"{tag} = {' '.join(_encode(_scalar(item)) for item in values)}\n"
            for tag, values in self.entries
        )


def prepare_incar(incar: IncarInput) -> IncarPlan:
    """Validate raw input or normalize assignments without creating an INCAR file."""
    if isinstance(incar, str):
        return IncarPlan(incar_tags(incar), text=incar)
    if not isinstance(incar, Mapping):
        raise TypeError("incar must be a mapping or INCAR text")
    entries: dict[str, Sequence[IncarScalar] | np.ndarray] = {}
    for name, value in incar.items():
        tag = _tag(name)
        if tag in entries:
            raise ValueError(f"Duplicate INCAR tag {tag}")
        if isinstance(value, np.ndarray) and value.ndim != 1:
            raise ValueError(f"INCAR {tag} requires a one-dimensional sequence")
        if isinstance(value, (Sequence, np.ndarray)) and not isinstance(
            value, (str, bytes, bytearray)
        ):
            if not len(value):
                raise ValueError(f"Empty INCAR sequence for {tag}")
            values = value
        else:
            values = (_scalar(value),)
        if tag.rsplit("/", 1)[-1] in {"KSPACING", "KSPACING_OPT"}:
            if len(values) != 1 or isinstance(scalar := _scalar(values[0]), bool):
                raise ValueError(f"INCAR {tag} must be a finite positive k-point spacing")
            _check_value(tag, str(scalar))
        elif (
            isinstance(values, np.ndarray)
            and values.dtype.kind in "biuf"
            and values.itemsize <= 8
            and not np.ma.is_masked(values)
        ):
            if not all_finite(values):
                raise ValueError("INCAR numeric values must be finite")
        else:
            for item in map(_scalar, values):
                if isinstance(item, str):
                    _check_value(tag, item)
        note_array_view(values)
        entries[tag] = values
    if not entries:
        raise ValueError("INCAR requires at least one tag assignment")
    return IncarPlan(frozenset(entries), tuple(entries.items()))


def render_incar(incar: IncarInput) -> str:
    """Write one assignment per mapping entry, or validate and preserve supplied text."""
    return prepare_incar(incar).render()
