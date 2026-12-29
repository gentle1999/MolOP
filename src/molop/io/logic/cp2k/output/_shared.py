"""Printed CP2K quantities shared by segment and frame parsing."""

from __future__ import annotations

from typing import Any

import numpy as np
from pint.facets.plain import PlainQuantity

from molop.io.base_models.DataClasses import PeriodicCell, Status
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import ParseError
from molop.io.logic.cp2k.output.locators import TOTAL_ENERGY, TOTAL_HEADER
from molop.io.logic.qm.derivatives import finite_number
from molop.unit import atom_ureg


_ENERGY = MolOPPattern(
    content_pattern=rf"(?i)^[ \t]*{TOTAL_ENERGY}[ \t]+\([ \t]*(?P<method>[^)\r\n]+)\)[ \t]+energy"
    r"[ \t]+(?P<unit>\[[^\]\n]+\]|\([^)\n]+\)) *:?[ \t]*(?P<value>\S+)[ \t]*\r?$"
)
_ENERGY_UNITS = {
    "au": "hartree",
    "hartree": "hartree",
    "ha": "hartree",
    "ev": "eV",
    "rydberg": "rydberg",
    "ry": "rydberg",
    "kcalmol": "kcal/mol*particle",
    "kcal/mol": "kcal/mol*particle",
    "kjmol": "kJ/mol*particle",
    "kj/mol": "kJ/mol*particle",
}
_VECTOR = MolOPPattern(
    content_pattern=r"(?i)^[ \t]*CELL\|[ \t]+Vector[ \t]+(?P<axis>[abc])[ \t]+\[(?P<unit>[^\]\n]+)\]:"
    r"(?P<row>[^|\r\n]+)",
    content_repeat=0,
)
_SCF = MolOPPattern(
    content_pattern=r"(?i)\bSCF run +(?P<failure>NOT +)?converged\b", content_repeat=0
)


def length_unit(token: str) -> Any:
    unit = token.lower().strip("[]()").replace(".", "")
    if unit in {"bohr", "au"}:
        return atom_ureg.bohr
    if unit in {"angstrom", "angstroms", "ang"}:
        return atom_ureg.angstrom
    raise ParseError(f"Unsupported CP2K length unit {token!r}")


def cell_vectors(text: str) -> PeriodicCell | None:
    rows = _VECTOR.find_matches(text)
    if not rows:
        return None
    if len(rows) % 3 or any(row["axis"].lower() != "abc"[i % 3] for i, row in enumerate(rows)):
        raise ParseError("Incomplete CP2K cell vectors")
    vectors = []
    for row in rows[-3:]:
        xyz = row["row"].split()
        if len(xyz) != 3:
            raise ParseError("Invalid CP2K cell vector")
        values = np.asarray([finite_number(x) for x in xyz])
        vectors.append((values * length_unit(row["unit"])).m_as("angstrom"))
    try:
        return PeriodicCell(vectors=vectors, pbc=None)
    except ValueError as exc:
        raise ParseError("Expected three independent CP2K cell vectors") from exc


def energy_value(text: str) -> PlainQuantity | None:
    result = _ENERGY.search(text)
    if result is None:
        if TOTAL_HEADER.search(text):
            raise ParseError("Incomplete CP2K FORCE_EVAL energy")
        return None
    unit = result["unit"][1:-1].lower().replace(".", "").strip()
    if unit not in _ENERGY_UNITS:
        raise ParseError(f"Unsupported CP2K energy unit {unit!r}")
    return atom_ureg.Quantity(finite_number(result["value"]), _ENERGY_UNITS[unit]).to("hartree")


def status(text: str) -> Status:
    scf = _SCF.find_matches(text)
    terminated = None
    if "PROGRAM ENDED AT" in text:
        terminated = True
    elif "[ABORT]" in text or "ABORTING" in text or "SIGSEGV" in text:
        terminated = False
    return Status(
        scf_converged=not bool(scf[-1]["failure"]) if scf else None,
        normal_terminated=terminated,
    )
