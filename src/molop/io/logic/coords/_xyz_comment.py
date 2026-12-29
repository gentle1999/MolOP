"""Shared state, unit cell and column declarations in XYZ comments."""

import json
from dataclasses import dataclass
from typing import Any

import numpy as np
from pint.facets.plain import PlainQuantity

from molop.io.base_models.data_classes.periodic_cell import PeriodicCell, _validate_pbc
from molop.io.base_models.SearchPattern import MolOPMatch, MolOPPattern
from molop.io.codec_exceptions import FormatMismatchError


CHARGE_MULTIPLICITY = MolOPPattern(
    content_pattern=r"(?i)^\s*(?:comment\s+)*charge\s+(?P<charge>[+-]?\d+)"
    r"\s+multiplicity\s+(?P<multiplicity>[+-]?\d+)(?!\S)",
    description="Charge and multiplicity at the start of an XYZ comment.",
)

STATE_PREFIX = MolOPPattern(
    content_pattern=r"(?i)^\s*(?:comment\s+)*charge\s+(?:\S+\s+)?multiplicity(?!\S)",
    description="An attempted charge/multiplicity declaration, including malformed values.",
)

# Skip quoted text in other metadata, e.g. note="old Properties=...".
_QUOTED = (
    r"""(?:"(?:\\.|[^"\\])*"|'(?:\\.|[^'\\])*'"""
    r"""|\[(?:[^\[\]]|\[[^\[\]]*\])*\]|\{[^}]*\})"""
)
_SKIP_VALUE = r"""|(?<![^\s=])""" + _QUOTED
_PROPERTIES = MolOPPattern(
    content_pattern=r"""(?<!\S)(?:Properties|"Properties"|'Properties')\s*=\s*(?P<schema>\S*)"""
    + _SKIP_VALUE,
    content_repeat=0,
)
_GEOMETRY_COLUMNS = {"species": ("S", 1), "Z": ("I", 1), "pos": ("R", 3)}

# Match whole declarations. Skip text inside other quoted values so a note
# like note="old pbc=F" cannot accidentally change this frame's boundaries.
_BOUNDARIES = MolOPPattern(
    content_pattern=r"""(?<!\S)(?P<key>Lattice|pbc|"Lattice"|"pbc"|'Lattice'|'pbc')\s*=\s*"""
    + rf"""(?P<value>{_QUOTED}|\S*)"""
    + _SKIP_VALUE,
    content_repeat=0,
)
_FLAGS = {"t": True, "true": True, "1": True, "f": False, "false": False, "0": False}


@dataclass(frozen=True)
class XYZBoundaries:
    cell: PlainQuantity | None
    pbc: tuple[bool, bool, bool]
    spans: tuple[tuple[str, int, int], ...]
    zero_axes: tuple[int, ...]

    def matches_cell(self, cell: PlainQuantity | None) -> bool:
        if cell is None or self.cell is None:
            return cell is self.cell
        return np.array_equal(cell.m_as("angstrom"), self.cell.m_as("angstrom"))

    def updated_comment(self, comment: str, frame: Any) -> str:
        """Reflect edits to the live frame without changing unrelated metadata."""
        if self.matches_cell(frame.cell) and self.pbc == frame.pbc:
            return comment
        for key, start, end in reversed(self.spans):
            if key == "Lattice" and self.zero_axes and frame.cell is None:
                if frame.pbc is None or any(frame.pbc[axis] for axis in self.zero_axes):
                    raise FormatMismatchError(
                        "Cannot enable periodicity along a zero XYZ Lattice vector. "
                        "Supply a complete cell or disable the missing axis."
                    )
                continue
            comment = (comment[:start].rstrip() + " " + comment[end:].lstrip()).strip()
        if frame.cell is not None:
            vectors = PeriodicCell(vectors=frame.cell, pbc=frame.pbc).vectors
            values = " ".join(str(float(x)) for x in vectors.m_as("angstrom").flat)
            comment += f' Lattice="{values}"'
        if frame.pbc is not None:
            flags = " ".join("T" if axis else "F" for axis in frame.pbc)
            comment += f' pbc="{flags}"'
        return comment.strip()


def _values(key: str, raw: str) -> list[str]:
    if raw[0] in "'\"[{":
        if len(raw) < 2 or raw[-1] != {"[": "]", "{": "}"}.get(raw[0], raw[0]):
            raise FormatMismatchError(f"Unclosed XYZ {key} declaration.")
        raw = raw[1:-1].strip()
    if key == "Lattice" and raw.startswith("["):
        try:
            rows = json.loads(f"[{raw}]")
        except ValueError as exc:
            raise FormatMismatchError("Malformed XYZ Lattice matrix.") from exc
        if len(rows) != 3 or not all(isinstance(row, list) and len(row) == 3 for row in rows):
            raise FormatMismatchError("XYZ Lattice must contain three vectors.")
        return [str(x) for row in rows for x in row]
    return raw.replace(",", " ").split()


def xyz_boundary_keys(comment: str) -> frozenset[str]:
    """Recognize live boundary declarations without parsing cell values."""
    if "Lattice" not in comment and "pbc" not in comment:
        return frozenset()
    return frozenset(
        key.strip("'\"")
        for match in _BOUNDARIES.find_iter(comment) or ()
        if (key := match.group("key"))
    )


def xyz_boundaries(comment: str) -> XYZBoundaries | None:
    """Read three successive lattice vectors in Å and optional per-axis flags."""
    if "Lattice" not in comment and "pbc" not in comment:
        return None
    spans = []
    fields: dict[str, list[str]] = {}
    for match in _BOUNDARIES.find_iter(comment) or ():
        if not match.group("key"):
            continue
        key = match.group("key").strip("'\"")
        if key in fields:
            raise FormatMismatchError(f"Duplicate XYZ {key} declarations.")
        raw = match.group("value").strip()
        if not raw or (match.end() < len(comment) and not comment[match.end()].isspace()):
            raise FormatMismatchError(f"Invalid XYZ {key} declaration.")
        fields[key] = _values(key, raw)
        spans.append((key, match.start(), match.end()))
    if not spans:
        return None
    pbc = (True, True, True)
    if "pbc" in fields:
        flags = [value.lower() for value in fields["pbc"]]
        if len(flags) == 1:
            flags *= 3
        if len(flags) != 3 or not all(flag in _FLAGS for flag in flags):
            raise FormatMismatchError("XYZ pbc requires a boolean or three boolean flags.")
        pbc = _FLAGS[flags[0]], _FLAGS[flags[1]], _FLAGS[flags[2]]
    cell = None
    zero_axes: tuple[int, ...] = ()
    if "Lattice" in fields:
        try:
            numbers = [float(x.replace("D", "E").replace("d", "e")) for x in fields["Lattice"]]
            vectors = np.asarray(numbers).reshape(3, 3)
            # ASE can use a zero vector for a nonperiodic slab or wire axis.
            # Keep those rows in the original comment. A PeriodicCell needs a
            # full basis for fractional coordinates, including nonperiodic axes.
            present = np.any(vectors != 0, axis=1)
            if (
                not present.all()
                and not np.any(np.asarray(pbc) & ~present)
                and np.isfinite(vectors).all()
                and (not present.any() or np.linalg.matrix_rank(vectors[present]) == present.sum())
            ):
                zero_axes = tuple(i for i in range(3) if not present[i])
            else:
                cell = PeriodicCell(vectors=vectors, pbc=pbc).vectors
        except ValueError as exc:
            raise FormatMismatchError(
                "Invalid XYZ Lattice. Expected three finite cell vectors."
            ) from exc
    return XYZBoundaries(cell, pbc, tuple(spans), zero_axes)


def stored_xyz_comment(frame: Any) -> str:
    """Read a native title or the first shared coordinate comment."""
    comment = getattr(frame, "comment", None)
    if not comment:
        first = getattr(getattr(frame, "comments", None), "first_text", None)
        comment = first(kind="comment") if callable(first) else None
    if comment is None:
        return ""
    if not isinstance(comment, str):
        raise TypeError("An XYZ comment must be a string")
    return comment


def xyz_cell_and_axes(frame: Any, original: XYZBoundaries | None = None) -> tuple[Any, Any]:
    """A typed cell supplies both fields, including an explicitly unknown PBC."""
    cell = getattr(frame, "cell", original.cell if original else None)
    if isinstance(cell, PeriodicCell):
        return cell.vectors, cell.pbc
    return cell, getattr(frame, "pbc", original.pbc if original else None)


def xyz_boundary_losses(frame: Any, comment: str | None) -> set[str]:
    """Follow the writer's handling of stored metadata and explicit comments."""
    # Only the original comment may contain a slab's zero lattice vector.
    # A replacement must work even if the discarded declaration is malformed.
    stored = getattr(frame, "comment", None) if comment else stored_xyz_comment(frame)
    try:
        original = xyz_boundaries(stored) if isinstance(stored, str) else None
    except FormatMismatchError:
        original = None
    cell, axes = xyz_cell_and_axes(frame, original)
    if cell is None and axes is None:
        return set()
    bounds = xyz_boundaries(comment) if comment else original
    if bounds is not None and not comment:
        # Stored cell data is regenerated from live values on edits.
        return {"pbc"} if cell is not None and axes is None else set()
    omitted = set()
    if comment and cell is None and comment != stored and original and original.zero_axes:
        omitted.add("cell")
    if cell is not None:
        # Values actually emitted from the source have already been
        # validated. Replaced or omitted fields must not block a report.
        try:
            if bounds is None or not bounds.matches_cell(PeriodicCell(vectors=cell).vectors):
                omitted.add("cell")
        except ValueError:
            omitted.add("cell")
    try:
        if (bounds.pbc if bounds else None) != _validate_pbc(axes):
            omitted.add("pbc")
    except ValueError:
        omitted.add("pbc")
    return omitted


@dataclass(frozen=True)
class XYZProperties:
    offsets: dict[str, int]
    width: int
    start: int
    end: int

    def coordinate_comment(self, comment: str) -> str:
        """Keep other metadata but declare only columns emitted by the writer."""
        return comment[: self.start] + "Properties=species:S:1:pos:R:3" + comment[self.end :]


def xyz_properties(comment: str) -> XYZProperties | None:
    """Resolve zero-based column offsets for a single extended XYZ frame."""
    if "Properties" not in comment:
        return None
    matches = [m for m in _PROPERTIES.find_iter(comment) or () if m.group("schema") is not None]
    if not matches:
        return None
    if len(matches) != 1:
        raise FormatMismatchError("Duplicate XYZ Properties declarations.")
    match = matches[0]
    schema = match.group("schema")
    if schema.startswith(("'", '"')):
        if len(schema) < 2 or schema[-1] != schema[0]:
            raise FormatMismatchError("Unclosed XYZ Properties declaration.")
        schema = schema[1:-1]
    fields = schema.split(":")
    if len(fields) % 3:
        raise FormatMismatchError("XYZ Properties must contain name:type:count triples.")
    offsets: dict[str, int] = {}
    width = 0
    for index in range(0, len(fields), 3):
        name, kind, size = fields[index : index + 3]
        if not name or name in offsets or kind not in {"S", "I", "R", "L"}:
            raise FormatMismatchError("Invalid or duplicate XYZ Properties field.")
        try:
            count = int(size)
        except ValueError as exc:
            raise FormatMismatchError("Invalid XYZ Properties column count.") from exc
        if not size.isdecimal() or count <= 0:
            raise FormatMismatchError("XYZ Properties column counts must be positive integers.")
        if name in _GEOMETRY_COLUMNS and (kind, count) != _GEOMETRY_COLUMNS[name]:
            raise FormatMismatchError(f"Unsupported XYZ Properties declaration for {name}.")
        offsets[name] = width
        width += count
    if "pos" not in offsets or not ({"species", "Z"} & offsets.keys()):
        raise FormatMismatchError("XYZ Properties requires pos:R:3 and species:S:1 or Z:I:1.")
    return XYZProperties(offsets, width, match.start(), match.end())


def xyz_state(comment: str) -> MolOPMatch | None:
    """Validate declarations consistently in supplied and rendered comments."""
    matched = CHARGE_MULTIPLICITY.match(comment)
    if matched:
        if int(matched.group("multiplicity")) < 1:
            raise FormatMismatchError("Not an XYZ frame: multiplicity must be positive.")
    elif STATE_PREFIX.match(comment):
        raise FormatMismatchError("Not an XYZ frame: invalid charge or multiplicity.")
    return matched


def xyz_state_losses(frame: Any, comment: str | None) -> set[str]:
    """Compare the known parts of the state with what an XYZ reader will recover."""
    charge = getattr(frame, "charge", None)
    multiplicity = getattr(frame, "multiplicity", None)
    if charge is None and multiplicity is None:
        return set()
    if not comment and charge is not None and multiplicity is not None:
        # The renderer updates the native declaration when both values exist.
        return set()
    state = xyz_state(comment or stored_xyz_comment(frame))
    missing = set()
    if charge is not None and charge != (int(state.group("charge")) if state else 0):
        missing.add("charge")
    if multiplicity is not None and multiplicity != (
        int(state.group("multiplicity")) if state else 1
    ):
        missing.add("multiplicity")
    return missing
