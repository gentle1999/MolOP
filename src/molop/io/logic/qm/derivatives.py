"""Cartesian derivatives written by more than one electronic structure program."""

from __future__ import annotations

from collections.abc import Iterable, Iterator, Sequence
from enum import Enum, auto
from itertools import islice
from math import isfinite
from typing import Any

import numpy as np

from molop.io.base_models.DataClasses import Energies
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.structure.utils import ATOMIC_NUMBERS
from molop.unit import atom_ureg


def finite_number(token: str) -> float:
    value = float(token.replace("D", "E").replace("d", "e"))
    if not isfinite(value) or "_" in token:
        raise ValueError(f"Invalid numeric field {token!r}")
    return value


def is_engrad(text: str) -> bool:
    prefix = text[:1024].lstrip("\ufeff \t\r\n").lower()
    return (
        prefix.partition("\n")[0].strip() == "#"
        and "# number of atoms" in prefix
        and "# the current gradient in eh/bohr" in prefix
    )


class EngradParsePhase(Enum):
    COUNT = auto()
    SKIP_DERIVATIVES = auto()
    ENERGY = auto()
    GRADIENT = auto()
    ATOMS = auto()
    DONE = auto()


_ENGRAD_COMMENT = MolOPPattern(content_pattern=r"(?<=^[ \t]*)#[^\r\n]*")
_ATOMIC_NUMBERS = frozenset(ATOMIC_NUMBERS.values()) - {0}


def numeric_columns(rows: Iterable[str]) -> list[tuple[str, ...]]:
    """Split one rectangular print block, retaining integer labels as tokens."""
    block = "\n".join(rows)
    if "_" in block:
        # float() and NumPy both accept Python's digit separator.
        raise ValueError("Invalid numeric field in derivative table")
    lines = block.replace("D", "E").replace("d", "e").splitlines()
    return list(zip(*map(str.split, lines), strict=True))


def finite_array(values: Sequence[tuple[str, ...]]) -> np.ndarray:
    """Convert the numeric columns of a derivative block together."""
    data = np.asarray(values, dtype=float)
    if not np.isfinite(data).all():
        raise ValueError("Non-finite derivative value")
    return data


def _run_atoms_phase(rows: Iterator[str], n: int) -> dict[str, Any]:
    table = numeric_columns(islice(rows, n))
    if len(table) != 4 or len(table[0]) != n or next(rows, None) is not None:
        raise ValueError("Incomplete engrad file or unexpected trailing records")
    numbers, *values = table
    if not all(map(str.isdecimal, numbers)):
        raise ValueError("Invalid atomic number in engrad")
    atoms = list(map(int, numbers))
    if not _ATOMIC_NUMBERS.issuperset(atoms):
        raise ValueError("Invalid atomic number in engrad")
    coords = finite_array(values).T
    return {"atoms": atoms, "coords": (coords * atom_ureg.bohr).to("angstrom")}


def _run_gradient_phase(
    rows: Iterator[str], n: int, evidence: bool, program: str
) -> dict[str, Any]:
    table = numeric_columns(islice(rows, 3 * n))
    if len(table) != 1 or len(table[0]) != 3 * n:
        raise ValueError("Incomplete engrad gradient")
    values = finite_array(table)
    fields: dict[str, Any] = {
        "forces": -values.reshape(n, 3) * atom_ureg.Unit("hartree / bohr"),
        "forces_orientation": "source",
    }
    if evidence:
        label = f"{program} engrad" if program else "engrad"
        fields.update(
            force_source_field=label,
            force_transformation=f"Elementwise negation of the {label} gradient",
        )
    return fields


def read_engrad(
    text: str, *, structure_only: bool, evidence: bool, program: str = ""
) -> tuple[dict[str, Any], float | None]:
    """Consume the shared ORCA and xTB record in source order."""
    comments = _ENGRAD_COMMENT.content_pattern_compiled
    assert comments is not None
    data = comments.sub("", text.lstrip("\ufeff"))
    rows = filter(None, map(str.strip, data.splitlines()))
    fields: dict[str, Any] = {}
    phase = EngradParsePhase.COUNT
    energy = None
    n = 0
    while phase is not EngradParsePhase.DONE:
        if phase is EngradParsePhase.COUNT:
            count = next(rows, "")
            if not count.isdecimal() or not 1 <= (n := int(count)) <= len(text):
                raise ValueError("Incomplete engrad file")
            phase = EngradParsePhase.SKIP_DERIVATIVES if structure_only else EngradParsePhase.ENERGY
        elif phase is EngradParsePhase.SKIP_DERIVATIVES:
            # Advance past one energy and 3N gradient rows without numeric conversion.
            if next(islice(rows, 3 * n, None), None) is None:
                raise ValueError("Incomplete engrad file")
            phase = EngradParsePhase.ATOMS
        elif phase is EngradParsePhase.ENERGY:
            energy = finite_number(next(rows, ""))
            phase = EngradParsePhase.GRADIENT
        elif phase is EngradParsePhase.GRADIENT:
            fields.update(_run_gradient_phase(rows, n, evidence, program))
            phase = EngradParsePhase.ATOMS
        elif phase is EngradParsePhase.ATOMS:
            fields.update(_run_atoms_phase(rows, n))
            phase = EngradParsePhase.DONE
        else:
            raise AssertionError(f"Unexpected engrad phase: {phase!r}")
    return fields, energy


def extract_engrad(
    text: str, *, structure_only: bool, evidence: bool, program: str = ""
) -> dict[str, Any]:
    fields, energy = read_engrad(
        text, structure_only=structure_only, evidence=evidence, program=program
    )
    if energy is not None:
        fields["energies"] = Energies(electronic_energy=energy * atom_ureg.hartree)
    return fields
