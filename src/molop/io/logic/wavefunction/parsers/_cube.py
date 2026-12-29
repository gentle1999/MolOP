"""Gaussian Cube scalar fields, including interleaved values and orbital datasets."""

from __future__ import annotations

import warnings
from enum import Enum, auto
from math import prod
from typing import Any

import numpy as np

from molop.io.base_models.data_classes.grid import GridKind, ScalarGrid
from molop.io.base_models.DataClasses import Comment, CommentContainer
from molop.io.base_models.ParseContainers import TextParseContext
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import FormatMismatchError
from molop.io.logic.wavefunction.parsers._common import integer, number
from molop.unit import atom_ureg


_LOOP_START = MolOPPattern(content_pattern=r"(?i)OUTER\s+LOOP\s*:", content_repeat=0)
_LOOPS = MolOPPattern(
    content_pattern=r"(?i)OUTER\s+LOOP\s*:\s*(?P<outer>[XYZ])\s*,?\s*"
    r"MIDDLE\s+LOOP\s*:\s*(?P<middle>[XYZ])\s*,?\s*INNER\s+LOOP\s*:\s*(?P<inner>[XYZ])\b",
    content_repeat=0,
)


def _row(stream: TextParseContext, size: int, *, optional: bool = False) -> list[str]:
    tokens = stream.readline().split()
    if not size <= len(tokens) <= size + int(optional):
        raise ValueError("Invalid or incomplete Cube header or geometry")
    return tokens


def check_cube(text: str) -> None:
    # A Cube has no magic string. Probe only its short numeric header.
    stream = TextParseContext(text[:8192])
    stream.readline()
    stream.readline()
    try:
        for i in range(4):
            row = _row(stream, 4, optional=i == 0)
            integer(row[0])
            for value in row[1:4]:
                number(value)
            if len(row) == 5:
                integer(row[4])
    except ValueError as exc:
        raise FormatMismatchError("Missing Cube origin or grid vectors") from exc


def _order(comments: list[str]) -> tuple[int, ...]:
    order = None
    for line in comments:
        matches = _LOOPS.find_matches(line)
        if len(matches) != len(_LOOP_START.find_matches(line)):
            raise ValueError("Incomplete or invalid Cube loop order")
        for match in matches:
            axes = tuple("XYZ".index(match.group(k).upper()) for k in ("outer", "middle", "inner"))
            if len(set(axes)) != 3:
                raise ValueError("Cube loop order must be a permutation of X, Y, Z")
            if order is not None and axes != order:
                raise ValueError("Conflicting Cube loop orders")
            order = axes
    return order or (0, 1, 2)


def _kind(description: str) -> GridKind:
    label = " ".join(description.lower().replace("_", " ").split())
    if any(key in label for key in ("laplacian", "gradient", "hessian", "derivative")):
        return "unknown"
    if "spin density" in label or "spin-density" in label:
        return "spin_density"
    if "electrostatic potential" in label or "esp potential" in label:
        return "electrostatic_potential"
    if any(key in label for key in ("electron density", "electronic density", "total scf density")):
        return "electron_density"
    if "molecular orbital" in label or "orbital value" in label or "mo coefficients" in label:
        return "orbital"
    return "unknown"


def _datasets(stream: TextParseContext) -> tuple[int, ...]:
    first = stream.readline().split()
    if not first or (count := integer(first[0])) <= 0:
        raise ValueError("Expected Cube dataset identifiers")
    ids = first[1:]
    while len(ids) < count:
        line = stream.readline().split()
        if not line:
            raise ValueError("Incomplete Cube dataset identifiers")
        ids.extend(line)
    if len(ids) != count:
        raise ValueError("Incorrect Cube dataset count")
    return tuple(map(integer, ids))


def _values(data: str, shape: list[int], order: tuple[int, ...], channels: int) -> np.ndarray:
    # Parse in NumPy instead of materializing millions of Python float objects.
    # Older NumPy releases only warn when fromstring stops at a malformed token.
    if not data or data.isspace() or "\x00" in data:
        raise ValueError("Missing or invalid Cube grid data")
    with warnings.catch_warnings():
        warnings.simplefilter("error", DeprecationWarning)
        try:
            values = np.fromstring(data.replace("D", "E").replace("d", "e"), sep=" ")
        except (ValueError, DeprecationWarning) as exc:
            raise ValueError("Invalid numeric data in Cube grid") from exc
    expected = prod(shape) * channels
    if values.size != expected:
        raise ValueError(f"Expected {expected} Cube values, found {values.size}")
    dims = [shape[i] for i in order]
    return values.reshape(*dims, channels).transpose(*(order.index(i) for i in range(3)), 3)


class CubeParsePhase(Enum):
    ATOMS = auto()
    DATASETS = auto()
    GRID = auto()
    DONE = auto()


def _run_atoms_phase(
    stream: TextParseContext, count: int, length: Any, comments: list[str]
) -> tuple[dict[str, Any], list[float]]:
    atoms, charges, coords = [], [], []
    for _ in range(count):
        atom, charge, *xyz = _row(stream, 5)
        atoms.append(integer(atom))
        charges.append(number(charge))
        coords.append([number(v) for v in xyz])
    fields: dict[str, Any] = {
        "atoms": atoms,
        "coords": np.asarray(coords, dtype=float).reshape(-1, 3) * length,
        "comments": CommentContainer(
            items=[
                Comment(
                    text=line.strip(),
                    raw=line,
                    kind="title" if i == 0 else "comment",
                    source_format="cube",
                    source_line=i,
                )
                for i, line in enumerate(comments)
            ]
        ),
    }
    return fields, charges


def extract_cube(text: str, *, structure_only: bool) -> dict[str, Any]:
    stream = TextParseContext(text)
    comments = [stream.readline(), stream.readline()]
    header = _row(stream, 4, optional=True)
    natoms = integer(header[0])
    origin = [number(v) for v in header[1:4]]
    channels = integer(header[4]) if len(header) == 5 else 1
    if channels < 1 or (natoms < 0 and channels != 1):
        raise ValueError("Invalid Cube NVAL for the given atom count")
    rows = [_row(stream, 4) for _ in range(3)]
    counts = [integer(row[0]) for row in rows]
    if not all(v > 0 for v in counts) and not all(v < 0 for v in counts):
        raise ValueError("Cube axis counts must be nonzero and have the same sign")
    # Accept the legacy all-negative Angstrom convention. Writers always use Bohr.
    length = atom_ureg.bohr if counts[0] > 0 else atom_ureg.angstrom
    axes = [[number(v) for v in row[1:]] for row in rows]
    fields: dict[str, Any] = {}
    charges: list[float] = []
    ids: tuple[int, ...] | None = None
    phase = CubeParsePhase.ATOMS
    while phase is not CubeParsePhase.DONE:
        if phase is CubeParsePhase.ATOMS:
            fields, charges = _run_atoms_phase(stream, abs(natoms), length, comments)
            if structure_only:
                phase = CubeParsePhase.DONE
            elif natoms < 0:
                phase = CubeParsePhase.DATASETS
            else:
                phase = CubeParsePhase.GRID
        elif phase is CubeParsePhase.DATASETS:
            ids = _datasets(stream)
            phase = CubeParsePhase.GRID
        elif phase is CubeParsePhase.GRID:
            fields["grid"] = ScalarGrid(
                origin=np.asarray(origin) * length,
                axes=np.asarray(axes) * length,
                values=_values(
                    stream.content,
                    list(map(abs, counts)),
                    _order(comments),
                    len(ids) if ids else channels,
                ),
                channel_ids=ids,
                nuclear_charges=tuple(charges),
                kind=_kind(" ".join(comments)),
            )
            phase = CubeParsePhase.DONE
        else:
            raise AssertionError(f"Unexpected Cube phase {phase!r}")
    return fields
