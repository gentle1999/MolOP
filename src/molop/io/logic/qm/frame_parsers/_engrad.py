"""Shared standalone and companion decoder for the engrad format."""

from __future__ import annotations

from collections.abc import Iterator
from enum import Enum, auto
from itertools import islice
from typing import Any

from molop.io.base_models.DataClasses import Energies
from molop.io.logic.qm.derivatives import finite_array, finite_number, numeric_columns
from molop.structure.utils import ATOMIC_NUMBERS
from molop.unit import atom_ureg


def is_engrad(text: str) -> bool:
    prefix = " ".join(text[:1024].lstrip("\ufeff").lower().split())
    return (
        prefix.startswith("#")
        and "# number of atoms" in prefix
        and "# the current gradient in " in prefix
    )


class EngradParsePhase(Enum):
    COUNT = auto()
    SKIP_DERIVATIVES = auto()
    ENERGY = auto()
    GRADIENT = auto()
    ATOMS = auto()
    DONE = auto()


_ATOMIC_NUMBERS = frozenset(ATOMIC_NUMBERS.values()) - {0}
_ENGRAD_UNITS = {
    "number of atoms": (),
    "energy": ("eh", "hartree"),
    "gradient": ("eh/bohr", "hartree/bohr"),
    "atomic numbers and coordinates": ("bohr", "bohrs"),
}


def _engrad_rows(text: str) -> tuple[list[str], dict[str, int]]:
    # Some log companions omit the headings. If present, they constrain
    # both units and row offsets, even when the total row count is right.
    rows: list[str] = []
    offsets: dict[str, int] = {}
    for raw in text.lstrip("\ufeff").splitlines():
        line = raw.strip()
        if not line or line == "#":
            continue
        if not line.startswith("#"):
            rows.append(line)
            continue
        heading = " ".join(line[1:].lower().split()).replace(", ", " in ")
        label, separator, unit = heading.partition(" in ")
        label = label.removeprefix("the ").replace("current ", "").removeprefix("total ")
        if label not in _ENGRAD_UNITS:
            continue
        if label in offsets or (separator and unit.replace(" ", "") not in _ENGRAD_UNITS[label]):
            raise ValueError(f"Invalid or repeated engrad heading {line!r}")
        offsets[label] = len(rows)
    return rows, offsets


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
    data, offsets = _engrad_rows(text)
    rows = iter(data)
    fields: dict[str, Any] = {}
    phase = EngradParsePhase.COUNT
    energy = None
    n = 0
    while phase is not EngradParsePhase.DONE:
        if phase is EngradParsePhase.COUNT:
            count = next(rows, "")
            if (
                not count.isascii()
                or not count.isdecimal()
                or not 1 <= (n := int(count)) <= len(text)
            ):
                raise ValueError("Incomplete engrad file")
            expected = {
                "number of atoms": 0,
                "energy": 1,
                "gradient": 2,
                "atomic numbers and coordinates": 2 + 3 * n,
            }
            if any(offset != expected[label] for label, offset in offsets.items()):
                raise ValueError("Incomplete engrad file or misplaced section heading")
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
