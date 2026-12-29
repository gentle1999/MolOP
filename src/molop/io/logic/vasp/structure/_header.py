"""Read the POSCAR-style header shared by one or more ionic configurations."""

from __future__ import annotations

from dataclasses import dataclass
from math import frexp, isfinite

import numpy as np

from molop.io.base_models.data_classes.periodic_cell import PeriodicCell
from molop.io.base_models.ParseContainers import TextParseContext
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import FormatMismatchError
from molop.io.logic.qm.numeric import number
from molop.structure.utils import atomic_number


CONFIGURATION = MolOPPattern(
    content_pattern=r"(?i)^\s*(?P<mode>direct|cartesian|kartesian)\s+configuration\s*=\s*"
    r"(?P<index>\d+)\s*(?:[!#].*)?$",
)
_FORMULA = MolOPPattern(content_pattern=r"(?P<symbol>[A-Z][a-z]?)(?P<count>\d*)", content_repeat=0)


@dataclass(frozen=True, slots=True)
class _CartesianScale:
    """Shared scale for lattice rows and Cartesian ion positions."""

    factors: np.ndarray
    exponent: int = 0

    def apply(self, values: np.ndarray) -> np.ndarray:
        if self.exponent == 0:
            return values * self.factors
        # A target-volume scale may itself be outside the float range even
        # when both the unscaled and physical coordinates are representable.
        mantissa, powers = np.frexp(values)
        return np.ldexp(mantissa * self.factors, powers + self.exponent)


@dataclass(frozen=True, slots=True)
class StructureHeader:
    title: str
    scale: _CartesianScale
    cell: PeriodicCell
    species: tuple[int, ...] | None
    counts: tuple[int, ...]
    selective: bool
    mode: str
    mode_line: int


def without_comment(row: str) -> str:
    return row.partition("!")[0].partition("#")[0]


def fields(row: str) -> list[str]:
    return without_comment(row).split()


def numbers(tokens: list[str], field: str) -> list[float]:
    try:
        values = [number(token) for token in tokens]
    except ValueError as exc:
        raise FormatMismatchError(f"Invalid VASP {field} value") from exc
    if not all(isfinite(value) for value in values):
        raise FormatMismatchError(f"VASP {field} values must be finite")
    return values


def _read_lattice(text: TextParseContext) -> tuple[_CartesianScale, PeriodicCell]:
    tokens = fields(text.readline())
    if len(tokens) not in (1, 3):
        raise FormatMismatchError("Expected one or three VASP scaling factors")
    factors = np.asarray(numbers(tokens, "scale"))
    vectors = [fields(text.readline()) for _ in range(3)]
    if any(len(row) != 3 for row in vectors):
        raise FormatMismatchError("Expected three VASP lattice vectors")
    raw = np.asarray([numbers(row, "lattice") for row in vectors])
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        if len(factors) == 1 and factors[0] < 0:
            # A single negative number specifies the target volume in Å³.
            # Normalize before taking the determinant. Its cubic scale can
            # overflow or underflow even when the final cell is well behaved.
            extent = float(np.abs(raw).max())
            if not extent:
                raise FormatMismatchError("Expected nonzero VASP lattice vectors")
            volume = abs(np.linalg.det(raw / extent))
            base, exponent = frexp(extent)
            scale = _CartesianScale(np.cbrt(-factors) / np.cbrt(volume) / base, -exponent)
        else:
            if (factors <= 0).any():
                raise FormatMismatchError("VASP scaling factors must be positive")
            # Three numbers scale Cartesian components (columns), not lattice rows.
            scale = _CartesianScale(factors)
        vectors = scale.apply(raw)
    try:
        cell = PeriodicCell(vectors=vectors)
    except ValueError as exc:
        raise FormatMismatchError("Expected three independent finite VASP lattice vectors") from exc
    return scale, cell


def element(label: str) -> int:
    """Recognize common potential names like Fe_pv and indexed labels like Si1."""
    symbol = label.partition("_")[0].rstrip("0123456789")
    if not symbol.isalpha():
        raise FormatMismatchError(f"Invalid VASP element label {label!r}")
    try:
        return atomic_number(symbol.capitalize())
    except ValueError as exc:
        raise FormatMismatchError(f"Unknown VASP element label {label!r}") from exc


def _title_species(title: str, counts: tuple[int, ...]) -> tuple[int, ...] | None:
    """Only use bare element lists or compatible formulas for a VASP 4 title."""
    formula = "".join(title.split())
    parts = _FORMULA.find_matches(formula)
    if len(parts) != len(counts) or sum(p.end() - p.start() for p in parts) != len(formula):
        return None
    if any(p.group("count") for p in parts):
        if any(len(p.group("count")) > 9 for p in parts):
            return None
        sizes = [int(p.group("count") or 1) for p in parts]
        if any(s < 1 or n * sizes[0] != counts[0] * s for n, s in zip(counts, sizes, strict=True)):
            return None
    try:
        return tuple(element(p.group("symbol")) for p in parts)
    except FormatMismatchError:
        return None


def read_header(text: TextParseContext) -> StructureHeader:
    title = text.readline().strip()
    scale, cell = _read_lattice(text)
    labels = fields(text.readline())
    if not labels:
        raise FormatMismatchError("Missing VASP species or counts")
    legacy = labels[0].removeprefix("+").isdecimal()
    tokens = labels if legacy else fields(text.readline())
    if not tokens or any(
        len(token) > 10 or not token.removeprefix("+").isdecimal() for token in tokens
    ):
        raise FormatMismatchError("Invalid VASP species counts")
    counts = tuple(map(int, tokens))
    if sum(counts) == 0:
        raise FormatMismatchError("VASP structure must have at least one atom")
    if not legacy and len(labels) != len(counts):
        raise FormatMismatchError("VASP species and count columns must match")
    species = _title_species(title, counts) if legacy else tuple(map(element, labels))
    mode = " ".join(fields(text.readline()))
    selective = mode.lower().startswith("s")
    if selective:
        mode = " ".join(fields(text.readline()))
        if mode.lower() in {"s", "selective", "selective dynamics"}:
            raise FormatMismatchError("Duplicate VASP selective dynamics marker")
    if not mode or not mode[0].isalpha():
        raise FormatMismatchError("Missing VASP coordinate mode")
    mode_line = (6 if legacy else 7) + int(selective)
    return StructureHeader(title, scale, cell, species, counts, selective, mode, mode_line)
