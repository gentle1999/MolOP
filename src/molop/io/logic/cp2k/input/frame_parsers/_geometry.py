"""Read CP2K lattice vectors and explicit &COORD records in source atom order."""

from __future__ import annotations

from math import cos, exp, isfinite, log, log10, radians, sin, sqrt, tan
from typing import Any

import numpy as np

from molop.io.base_models.data_classes.periodic_cell import PeriodicCell
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import ParseError
from molop.io.logic.cp2k.input.locators import Section
from molop.io.logic.qm.numeric import NUMBER, number
from molop.structure.utils import ATOMIC_NUMBERS
from molop.unit import atom_ureg


_REAL = MolOPPattern(content_pattern=NUMBER + r"\Z")
_INTEGER = MolOPPattern(content_pattern=r"[+-]?\d+\Z")
_KIND = MolOPPattern(content_pattern=r"(?P<symbol>[A-Za-z]{1,2})(?:\d+|[_-].+)?\Z")
_FUNCTION = MolOPPattern(
    content_pattern=rf"(?P<sign>[-+]?)(?P<name>COS|EXP|LOG|LOG10|SIN|SQRT|TAN)\((?P<arg>{NUMBER})\)\Z"
)
_FUNCTIONS = {
    "COS": cos,
    "EXP": exp,
    "LOG": log,
    "LOG10": log10,
    "SIN": sin,
    "SQRT": sqrt,
    "TAN": tan,
}
_LENGTHS = {
    "angstrom": 1.0,
    "bohr": atom_ureg.Quantity(1, "bohr").m_as("angstrom"),
    "m": 1e10,
    "nm": 10.0,
    "pm": 0.01,
}


def _real(token: str) -> float:
    if not _REAL.match(token) or not isfinite(value := number(token)):
        raise ParseError(f"Invalid CP2K number {token!r}")
    return value


def _factor(token: str) -> float:
    if "(" not in token or not (match := _FUNCTION.match(token)):
        return _real(token)
    argument = _real(match["arg"])
    name = match["name"]
    if name in {"COS", "SIN", "TAN"}:
        argument = radians(argument)
    try:
        value = _FUNCTIONS[name](argument)
    except (OverflowError, ValueError) as exc:
        raise ParseError(f"Invalid CP2K coordinate factor {token!r}") from exc
    return -value if match["sign"] == "-" else value


def _coordinate(token: str) -> float:
    # The static grammar permits a single product or fraction of literal factors.
    if "/" in token or "*" in token:
        left, operator, right = token.partition("/" if "/" in token else "*")
        a, b = _factor(left), _factor(right)
        if operator == "/" and b == 0:
            raise ParseError(f"Invalid CP2K coordinate {token!r}")
        return a / b if operator == "/" else a * b
    return _factor(token)


def _integer(token: str) -> int:
    if not _INTEGER.match(token):
        raise ParseError(f"Expected a CP2K integer, got {token!r}")
    return int(token)


def _length_scale(unit: str) -> float:
    key = unit[1:-1].lower() if unit.startswith("[") and unit.endswith("]") else unit.lower()
    if key in {"length", "au", "a.u."}:
        key = "bohr"
    if key not in _LENGTHS:
        raise ParseError(f"Unknown CP2K length unit {unit!r}")
    return _LENGTHS[key]


def _triple(fields: tuple[str, ...], *, angles: bool = False) -> np.ndarray:
    unit = "deg" if angles else "angstrom"
    if fields and fields[0].startswith("[") and fields[0].endswith("]"):
        unit = fields[0][1:-1].lower()
        fields = fields[1:]
    if len(fields) != 3:
        raise ParseError("Expected three values in a CP2K cell record")
    values = np.array([_real(token) for token in fields])
    with np.errstate(over="ignore"):
        if not angles:
            return values * _length_scale(unit)
        if unit in {"rad", "angle"}:
            return np.rad2deg(values)
    if unit != "deg":
        raise ParseError(f"Unknown CP2K angular unit {unit!r}")
    return values


def _repetitions(section: Section) -> np.ndarray:
    values = section.values("MULTIPLE_UNIT_CELL")
    if values is None:
        return np.ones(3, dtype=int)
    if len(values) != 3 or not all(_INTEGER.match(s) and int(s) > 0 for s in values):
        raise ParseError("CP2K MULTIPLE_UNIT_CELL requires three positive integers")
    return np.array([int(s) for s in values], dtype=float)


def _cell(section: Section) -> tuple[PeriodicCell | None, tuple[bool, bool, bool] | None]:
    if section.start < 0:
        return None, None
    if section.values("CELL_FILE_NAME") is not None:
        raise ParseError("External CP2K cell files are unsupported")
    periodic = section.scalar("PERIODIC", default="XYZ").upper()
    if periodic not in {"X", "Y", "Z", "XY", "XZ", "YZ", "XYZ", "NONE"}:
        raise ParseError(f"Invalid CP2K PERIODIC value {periodic!r}")
    pbc = ("X" in periodic, "Y" in periodic, "Z" in periodic)
    lengths = section.values("ABC")
    angles = section.values("ALPHA_BETA_GAMMA", "ANGLES")
    if lengths is not None:
        sides = _triple(lengths)
        degrees = _triple(angles, angles=True) if angles is not None else (90, 90, 90)
        try:
            return PeriodicCell.from_parameters(lengths=sides, angles=degrees, pbc=pbc), pbc
        except ValueError as exc:
            raise ParseError(f"Invalid CP2K cell parameters. {exc}") from exc
    if angles is not None:
        raise ParseError("CP2K cell angles require ABC lengths")
    rows = [section.values(key) for key in "ABC"]
    if all(row is None for row in rows):
        return None, pbc
    if any(row is None for row in rows):
        raise ParseError("Incomplete CP2K cell vectors A, B, C")
    vectors = np.asarray([_triple(row) for row in rows if row is not None])
    try:
        return PeriodicCell(vectors=vectors, pbc=pbc), pbc
    except ValueError as exc:
        raise ParseError("Expected three independent CP2K cell vectors") from exc


def _kinds(subsystem: Section) -> dict[str, Section]:
    kinds = {}
    for kind in subsystem.sections("KIND"):
        if len(kind.arguments) != 1 or not kind.arguments[0].strip():
            raise ParseError("CP2K &KIND requires a label")
        key = kind.arguments[0].upper()
        if key in kinds:
            raise ParseError(f"Duplicate CP2K &KIND {key!r}")
        kinds[key] = kind
    return kinds


def _element(label: str, kind: Section | None) -> int:
    if kind and (kind.enabled("GHOST") or kind.enabled("FLOATING_BASIS_CENTER")):
        raise ParseError(f"Unsupported CP2K ghost or floating basis center {label!r}")
    symbol = kind.scalar("ELEMENT", "ELEMENT_SYMBOL") if kind else ""
    if not symbol and (match := _KIND.match(label)):
        symbol = match["symbol"]
    atomic_number = ATOMIC_NUMBERS.get(symbol.capitalize())
    if not atomic_number:
        raise ParseError(f"Unknown CP2K element for kind {label!r}")
    return atomic_number


def geometry_fields(force_eval: Section, *, evidence: bool) -> dict[str, Any]:
    subsystem = force_eval.section("SUBSYS", required=True)
    topology = subsystem.section("TOPOLOGY")
    coord_file = topology.scalar("COORD_FILE_NAME", "COORD_FILE")
    coord_format = topology.scalar("COORD_FILE_FORMAT", "COORDINATE", default="OFF").upper()
    expected_atoms = None
    if coord_file or coord_format != "OFF":
        # A CP2K restart can retain its original XYZ reference. CP2K
        # overwrites the XYZ positions with &COORD after checking the count.
        # Require the saved count to verify completeness without opening it.
        count = topology.scalar("NUMBER_OF_ATOMS")
        if coord_format != "XYZ" or not count or not subsystem.sections("COORD"):
            raise ParseError("External CP2K coordinate files are unsupported")
        expected_atoms = _integer(count)
    if (_repetitions(topology) != 1).any():
        raise ParseError("CP2K &TOPOLOGY coordinate replication is unsupported")
    cell = subsystem.section("CELL")
    unit_cell, pbc = _cell(cell)
    coords = subsystem.section("COORD", required=True)
    scaled = coords.enabled("SCALED")
    unit = coords.scalar("UNIT", default="angstrom").lower()
    scale = _length_scale(unit)
    kinds = _kinds(subsystem)
    labels = []
    suffixes = []
    atoms = []
    points = []
    for row in coords.records:
        if row[0].upper() in {"UNIT", "SCALED"}:
            continue
        if len(row) == 1:
            row = tuple(row[0].split())
        if len(row) < 4:
            raise ParseError(f"Incomplete CP2K coordinate record {row!r}")
        label = row[0]
        atoms.append(_element(label, kinds.get(label.upper())))
        labels.append(label)
        suffixes.append(row[4:])
        points.append([_coordinate(token.removesuffix(",")) for token in row[1:4]])
    if not atoms:
        raise ParseError("Empty CP2K &COORD section")
    if expected_atoms is not None and len(atoms) != expected_atoms:
        raise ParseError("CP2K &COORD atom count does not match &TOPOLOGY NUMBER_OF_ATOMS")
    xyz = np.asarray(points)
    vectors = None
    with np.errstate(over="ignore", invalid="ignore"):
        if scaled:
            if unit_cell is None:
                raise ParseError("CP2K SCALED coordinates require a cell")
            try:
                xyz = unit_cell.to_cartesian(xyz).m_as("angstrom")
            except ValueError as exc:
                raise ParseError("Non-finite CP2K coordinates") from exc
        else:
            xyz *= scale
        # SCALED uses the original unit cell. CELL/MULTIPLE_UNIT_CELL
        # enlarges the box independently of TOPOLOGY coordinate replication.
        if unit_cell is not None:
            vectors = unit_cell.vectors.m_as("angstrom") * _repetitions(cell)[:, None]
    if not np.isfinite(xyz).all():
        raise ParseError("Non-finite CP2K coordinates")
    if vectors is not None and not np.isfinite(vectors).all():
        raise ParseError("Non-finite CP2K cell vectors")
    dft = force_eval.section("DFT")
    charge = _integer(dft.scalar("CHARGE", default="0"))
    spin = _integer(dft.scalar("MULTIPLICITY", "MULTIP", default="0"))
    if spin < 0:
        raise ParseError("Invalid CP2K multiplicity")
    result = {
        "atoms": atoms,
        "kind_labels": labels,
        "coords": xyz * atom_ureg.angstrom,
        "charge": charge,
        "multiplicity": spin or 1 + (sum(atoms) - charge) % 2,
        "cell": None if vectors is None else vectors * atom_ureg.angstrom,
        "pbc": pbc,
    }
    if any(suffixes):
        result["coordinate_suffixes"] = suffixes
    if evidence:
        result.update(
            coordinate_source="derived" if scaled else "observed",
            coordinate_provenance="CP2K &COORD SCALED" if scaled else f"CP2K &COORD {unit}",
        )
    return result
