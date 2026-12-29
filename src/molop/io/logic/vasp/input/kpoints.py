"""VASP k-point meshes, weighted lists and complete user-supplied KPOINTS text."""

from __future__ import annotations

from collections.abc import Iterator, Mapping, Sequence
from itertools import chain, islice
from math import isfinite
from numbers import Real
from typing import TypeAlias

import numpy as np

from molop.io.codec_types import WriterPlan
from molop.io.codecs._export.prepared import note_array_view
from molop.io.logic.qm.numeric import integer_token, number
from molop.io.logic.vasp.input._text import control_lines
from molop.utils.arrays import all_finite
from molop.utils.functions import integer_index


KpointsInput: TypeAlias = str | Sequence[int] | np.ndarray | Mapping[str, object]


def _line(value: object, label: str) -> str:
    if not isinstance(value, str):
        raise TypeError(f"KPOINTS {label} must be a string")
    if "\0" in value or (value and value.splitlines() != [value]):
        raise ValueError(f"KPOINTS {label} must occupy one line")
    return value


def _sequence(value: object, label: str) -> Sequence[object] | np.ndarray:
    if isinstance(value, np.ndarray) and value.ndim == 0:
        raise ValueError(f"KPOINTS {label} must be a sequence")
    if not isinstance(value, (Sequence, np.ndarray)) or isinstance(value, (str, bytes, bytearray)):
        raise TypeError(f"KPOINTS {label} must be a sequence")
    return value


def _real(value: object) -> float:
    if isinstance(value, (bool, np.bool_)) or not isinstance(
        value, (Real, np.integer, np.floating)
    ):
        raise TypeError("KPOINTS coordinates, weights and shifts must be real numbers")
    scalar = float(value)
    if not isfinite(scalar):
        raise ValueError("KPOINTS numbers must be finite")
    return scalar


def _numbers_line(row: Sequence[float]) -> str:
    return " ".join(str(value).removesuffix(".0") for value in row)


def _numeric_array(values: object) -> bool:
    return (
        isinstance(values, np.ndarray)
        and values.dtype.kind in "iuf"
        and values.itemsize <= 8
        and not np.ma.is_masked(values)
    )


def _grid(options: Mapping[str, object], title: str) -> WriterPlan[str]:
    scheme = _line(options.get("scheme", "Gamma"), "scheme").strip().lower()
    scheme = scheme.replace("_", "-").replace(" ", "-")
    if scheme in {"g", "γ", "gamma", "gamma-centered", "gamma-centred"}:
        mode = "Gamma"
    elif scheme in {"m", "mp", "monkhorst", "monkhorst-pack"}:
        mode = "Monkhorst-Pack"
    else:
        raise ValueError("KPOINTS scheme must be Gamma or Monkhorst-Pack")
    mesh = _sequence(options["mesh"], "mesh")
    shift = _sequence(options.get("shift", (0, 0, 0)), "shift")
    if len(mesh) != 3 or len(shift) != 3:
        raise ValueError("KPOINTS mesh and shift must each have three components")
    message = "KPOINTS mesh requires three positive integers"
    divisions = [integer_index(value, message=message) for value in mesh]
    if min(divisions) < 1:
        raise ValueError(message)
    shifts = tuple(map(_real, shift))

    def render() -> str:
        mesh = " ".join(map(str, divisions))
        return f"{title}\n0\n{mode}\n{mesh}\n{_numbers_line(shifts)}\n"

    return WriterPlan(render)


def _weighted_points(options: Mapping[str, object], title: str) -> WriterPlan[str]:
    mode = _line(options.get("coordinate_mode", "Reciprocal"), "coordinate_mode").strip().lower()
    if mode in {"r", "reciprocal", "f", "fractional", "d", "direct"}:
        mode = "Reciprocal"
    elif mode in {"c", "cartesian", "k"}:
        mode = "Cartesian"
    else:
        raise ValueError("KPOINTS coordinate_mode must be Reciprocal or Cartesian")
    points = _sequence(options["points"], "points")
    note_array_view(points)
    if not len(points):
        raise ValueError("KPOINTS requires at least one explicit point")
    weights = _sequence(options["weights"], "weights") if "weights" in options else None
    note_array_view(weights)
    if weights is not None and len(weights) != len(points):
        raise ValueError("KPOINTS needs exactly one weight per point")
    width = 3 if weights is not None else 4
    width_error = (
        "Use only three coordinates per point with separate weights"
        if weights is not None
        else "KPOINTS requires three coordinates and a weight per point"
    )

    def numbers(index: int) -> tuple[float, ...]:
        point = _sequence(points[index], "point")
        if len(point) != width:
            raise ValueError(width_error)
        row = tuple(map(_real, point))
        return (*row, _real(weights[index])) if weights is not None else row

    if (
        isinstance(points, np.ndarray)
        and _numeric_array(points)
        and (weights is None or isinstance(weights, np.ndarray) and _numeric_array(weights))
    ):
        if points.shape != (len(points), width):
            raise ValueError(width_error)
        column = points[:, 3] if weights is None else weights
        if column.ndim != 1:
            raise TypeError("KPOINTS weights must be real numbers")
        if not all_finite(points) or (weights is not None and not all_finite(weights)):
            raise ValueError("KPOINTS numbers must be finite")
        valid = column.min() >= 0 and column.max() > 0
    else:
        positive = negative = False
        for i in range(len(points)):
            weight = numbers(i)[3]
            positive |= weight > 0
            negative |= weight < 0
        valid = positive and not negative
    if not valid:
        raise ValueError("KPOINTS weights must be nonnegative with a positive total")

    def render() -> str:
        rows = (_numbers_line(numbers(i)) for i in range(len(points)))
        return "\n".join([title, str(len(points)), mode, *rows, ""])

    return WriterPlan(render)


def _numbers(line: str, width: int) -> list[float]:
    tokens = line.split()
    if len(tokens) != width or not line.isascii():
        raise ValueError(f"KPOINTS expected {width} numbers in {line!r}")
    values = [number(token) for token in tokens]
    if not all(map(isfinite, values)):
        raise ValueError("KPOINTS numbers must be finite")
    return values


def _check_tetrahedra(lines: Iterator[str], count: int) -> None:
    marker = next(lines, None)
    if marker is None:
        return
    if not marker.lower().startswith("t"):
        raise ValueError("Unexpected content after KPOINTS weighted points")
    header = next(lines, "").split()
    if len(header) != 2 or _numbers(header[1], 1)[0] <= 0:
        raise ValueError("Invalid KPOINTS tetrahedron count or volume weight")
    expected = integer_token(header[0], "tetrahedron count", minimum=1)
    actual = 0
    for line in lines:
        actual += 1
        fields = [integer_token(token, "tetrahedron index", minimum=1) for token in line.split()]
        if len(fields) != 5 or max(fields[1:]) > count:
            raise ValueError("Invalid KPOINTS tetrahedron weight or corner indices")
    if actual != expected:
        raise ValueError("Invalid KPOINTS tetrahedron count or volume weight")


def _check_points(rows: Iterator[str], count: int) -> None:
    positive = False
    for _ in range(count):
        row = next(rows, None)
        if row is None:
            raise ValueError("Incomplete list of explicit KPOINTS")
        weight = _numbers(row, 4)[3]
        if weight < 0:
            raise ValueError("KPOINTS weights must be nonnegative with a positive total")
        positive |= weight > 0
    if not positive:
        raise ValueError("KPOINTS weights must be nonnegative with a positive total")
    _check_tetrahedra(rows, count)


def _check_text(text: str) -> str:
    """Check the declared mode and row counts while keeping comments and labels intact."""
    lines = control_lines(text, "KPOINTS")
    title = next(lines, "")
    body = (line.partition("!")[0].partition("#")[0].strip() for line in lines)
    header = list(islice(body, 3))
    if len(header) != 3:
        raise ValueError("Incomplete KPOINTS header or missing point data")
    count = integer_token(header[0], "KPOINTS count", minimum=0)
    mode = header[1][:1].lower()
    rows = (row for row in chain([header[2]], body) if row)
    first = next(rows, None)
    if not mode or first is None:
        raise ValueError("KPOINTS requires a mode and point data")
    if not count and mode in {"g", "m"}:
        shift = next(rows, None)
        if next(rows, None) is not None or len(first.split()) != 3:
            raise ValueError("Invalid KPOINTS mesh or shift")
        for token in first.split():
            integer_token(token, "KPOINTS mesh subdivision", minimum=1)
        if shift is not None:
            _numbers(shift, 3)
    elif not count and mode == "a":
        if next(rows, None) is not None or _numbers(first, 1)[0] <= 0:
            raise ValueError("Invalid KPOINTS automatic length")
    elif count and mode == "l":
        endpoints = 0
        for row in rows:
            endpoints += 1
            _numbers(" ".join(row.split()[:3]), 3)
        if first[0].lower() not in "rfdck" or not endpoints or endpoints % 2:
            raise ValueError("KPOINTS line mode requires a coordinate system and endpoint pairs")
    elif mode in {"r", "f", "d", "c", "k"}:
        if not count:
            vectors = [first, *islice(rows, 4)]
            if len(vectors) != 4:
                raise ValueError("KPOINTS generating vectors require three rows and a shift")
            for row in vectors:
                _numbers(row, 3)
        else:
            _check_points(chain([first], rows), count)
    else:
        raise ValueError(f"Invalid KPOINTS mode {header[1]!r} for count {count}")
    return title


def kpoints_option_error(options: Mapping[str, object]) -> str | None:
    """The mapping's keys alone determine whether any point columns are read."""
    if ("mesh" in options) == ("points" in options):
        return "KPOINTS requires exactly one of mesh or points"
    allowed = (
        {"mesh", "scheme", "shift"}
        if "mesh" in options
        else {"points", "weights", "coordinate_mode"}
    )
    extra = set(options) - allowed - {"title"}
    if extra:
        return f"Unexpected KPOINTS options: {', '.join(sorted(map(str, extra)))}"
    return None


def prepare_kpoints(kpoints: KpointsInput, *, title: str | None = None) -> WriterPlan[str]:
    """Check the selected mesh or weighted list without expanding array rows."""
    if isinstance(kpoints, str):
        original = _check_text(kpoints)
        if title is None:
            return WriterPlan(lambda: kpoints)
        replacement = _line(title, "title")
        return WriterPlan(lambda: replacement + kpoints[len(original) :])
    options = kpoints if isinstance(kpoints, Mapping) else {"mesh": kpoints}
    if error := kpoints_option_error(options):
        raise ValueError(error)
    heading = title if title is not None else options.get("title", "MolOP KPOINTS")
    label = _line(heading, "title")
    return _grid(options, label) if "mesh" in options else _weighted_points(options, label)


def render_kpoints(kpoints: KpointsInput, *, title: str | None = None) -> str:
    """Create a mesh or explicit weighted list, or preserve validated KPOINTS text.

    A triple abbreviates a Gamma mesh with no shift. Explicit coordinates are
    reciprocal by default. Cartesian input uses VASP's native units of 2π/a.
    """
    return prepare_kpoints(kpoints, title=title).render()
