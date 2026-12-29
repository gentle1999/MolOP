"""Read counted XYZ records and project explicit extended XYZ columns."""

from __future__ import annotations

import warnings
from collections.abc import Iterator
from dataclasses import dataclass
from typing import Any

import numpy as np

from molop.io.codec_exceptions import FormatMismatchError, ParseError
from molop.io.logic.coords._xyz_comment import (
    XYZProperties,
    xyz_boundaries,
    xyz_properties,
    xyz_state,
)
from molop.io.logic.coords.frame_parsers._xyz_patterns import xyz_patterns
from molop.structure.utils import atomic_number, pt
from molop.unit import atom_ureg


@dataclass(frozen=True, slots=True)
class XYZRecord:
    count: int
    comment: str
    rows: str


def _xyz_atomic_number(symbol: str) -> int:
    return atomic_number(int(symbol) if symbol.isdecimal() else symbol.capitalize())


def xyz_atom_count(line: str) -> int:
    header = line.strip()
    try:
        count = int(header)
    except ValueError as exc:
        raise FormatMismatchError("Not an XYZ frame: first line is not an atom count.") from exc
    if count <= 0 or not header.removeprefix("+").isdecimal():
        raise FormatMismatchError("Not an XYZ frame: atom count must be a positive integer.")
    return count


def read_xyz_header(block: str) -> XYZRecord:
    first = block.find("\n")
    second = block.find("\n", first + 1)
    if first < 0 or second < 0 or second + 1 == len(block):
        raise FormatMismatchError("Not an XYZ frame: missing header or coordinate lines.")
    count = xyz_atom_count(block[:first])
    comment = block[first + 1 : second].strip()
    return XYZRecord(count, comment, block[second + 1 :])


def _xyz_geometry_rows(text: str, properties: XYZProperties) -> str:
    """Project declared fields onto the same four columns as plain XYZ."""
    species = properties.offsets.get("species")
    z = properties.offsets.get("Z")
    pos = properties.offsets["pos"]
    rows = []
    for row in text.rstrip().split("\n"):
        columns = row.split()
        if len(columns) != properties.width:
            raise FormatMismatchError("Atom row width does not match XYZ Properties.")
        try:
            element = atomic_number(columns[species].capitalize()) if species is not None else None
            if z is not None:
                if not columns[z].removeprefix("+").isdecimal():
                    raise ValueError("Z must be an integer")
                number = atomic_number(int(columns[z]))
                if element is not None and element != number:
                    raise ValueError("species and Z disagree")
                element = number
        except ValueError as exc:
            raise FormatMismatchError(f"Invalid XYZ Properties element: {exc}") from exc
        rows.append(" ".join([str(element), *columns[pos : pos + 3]]))
    return "\n".join(rows)


def xyz_geometry(record: XYZRecord) -> dict[str, Any]:
    text, count, comment = record.rows, record.count, record.comment
    result: dict[str, Any] = {"comment": comment, "charge": 0, "multiplicity": 1}
    if matched := xyz_state(comment):
        result.update(
            charge=int(matched.group("charge")), multiplicity=int(matched.group("multiplicity"))
        )
    if properties := xyz_properties(result["comment"]):
        text = _xyz_geometry_rows(text, properties)
    matches = xyz_patterns.ATOMS.find_matches(text)
    if not matches:
        raise FormatMismatchError("Not an XYZ frame: no valid atom coordinates found.")
    if len(matches) != count or text.rstrip().count("\n") + 1 != count:
        raise FormatMismatchError("Not an XYZ frame: atom number does not match.")
    try:
        result["atoms"] = [_xyz_atomic_number(match.group("symbol")) for match in matches]
    except ValueError as exc:
        raise FormatMismatchError("Not an XYZ frame: unknown element symbol.") from exc
    coords = np.array(
        [
            [
                float(match.group(axis).replace("D", "E").replace("d", "e"))
                for axis in ("x", "y", "z")
            ]
            for match in matches
        ],
        dtype=float,
    )
    if not np.isfinite(coords).all():
        raise FormatMismatchError("Not an XYZ frame: coordinates must be finite.")
    result["coords"] = coords * atom_ureg.angstrom
    return result


def add_xyz_boundaries(result: dict[str, Any]) -> None:
    """Interpret lattice and boundary declarations for a standalone XYZ record."""
    if bounds := xyz_boundaries(result["comment"]):
        if bounds.zero_axes:
            warnings.warn(
                "XYZ Lattice has a zero nonperiodic vector. Kept the original comment and pbc. "
                "Supply a complete cell for fractional coordinates or periodic export.",
                RuntimeWarning,
                stacklevel=3,
            )
        result.update(cell=bounds.cell, pbc=bounds.pbc)


def iter_xyz_records(lines: Iterator[str]) -> Iterator[str]:
    """Read each declared atom row or report a truncated trajectory."""
    recognized = False
    for header in lines:
        if not header.strip():
            continue
        if not recognized and not header.strip().removeprefix("+").isdecimal():
            return
        count = xyz_atom_count(header)
        recognized = True
        record = [header]
        for _ in range(count + 1):
            row = next(lines, None)
            if row is None:
                raise ParseError("Incomplete XYZ record.")
            record.append(row)
        yield "".join(record)


def plain_xyz_record(payload: dict[str, Any]) -> str:
    """Project a validated geometry for readers requiring conventional XYZ columns."""
    # Extended XYZ can store forces before positions or use reordered
    # species. Supply Open Babel only the actual geometry for perception.
    coords = payload["coords"].m_as("angstrom")
    rows = [
        f"{pt.GetElementSymbol(z)} {x} {y} {zcoord}"
        for z, (x, y, zcoord) in zip(payload["atoms"], coords, strict=True)
    ]
    return "\n".join([str(len(rows)), payload["comment"], *rows, ""])
