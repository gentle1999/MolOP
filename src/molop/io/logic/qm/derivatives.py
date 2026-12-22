"""Cartesian derivatives written by more than one electronic structure program."""

from __future__ import annotations

from math import isfinite
from typing import Any

import numpy as np

from molop.io.base_models.DataClasses import Energies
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


def read_engrad(
    text: str, *, structure_only: bool, evidence: bool, program: str = ""
) -> tuple[dict[str, Any], float | None]:
    """Read ORCA's engrad layout. xTB can write the same format."""
    lines = [
        line.strip()
        for line in text.splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    if not lines or not lines[0].isdecimal() or (n := int(lines[0])) < 1 or len(lines) != 4 * n + 2:
        raise ValueError("Incomplete engrad file")
    atoms: list[int] = []
    coords: list[list[float]] = []
    for line in lines[-n:]:
        z, x, y, z_coord = line.split()
        if not z.isdecimal() or int(z) not in ATOMIC_NUMBERS.values() or not int(z):
            raise ValueError(f"Invalid atomic number in engrad: {z}")
        atoms.append(int(z))
        coords.append([finite_number(v) for v in (x, y, z_coord)])
    fields: dict[str, Any] = {
        "atoms": atoms,
        "coords": (np.asarray(coords) * atom_ureg.bohr).to("angstrom"),
    }
    if structure_only:
        return fields, None
    gradient = np.asarray([finite_number(value) for value in lines[2:-n]]).reshape(n, 3)
    fields.update(
        forces=-gradient * atom_ureg.Unit("hartree / bohr"),
        forces_orientation="source",
    )
    if evidence:
        label = f"{program} engrad" if program else "engrad"
        fields.update(
            force_source_field=label,
            force_transformation=f"Elementwise negation of the {label} gradient",
        )
    return fields, finite_number(lines[1])


def extract_engrad(
    text: str, *, structure_only: bool, evidence: bool, program: str = ""
) -> dict[str, Any]:
    fields, energy = read_engrad(
        text, structure_only=structure_only, evidence=evidence, program=program
    )
    if energy is not None:
        fields["energies"] = Energies(electronic_energy=energy * atom_ureg.hartree)
    return fields
