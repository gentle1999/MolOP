"""Coordinate tables contain both Angstrom and Bohr columns in all input units."""

from collections.abc import Mapping
from typing import Any

import numpy as np

from molop.io.codec_exceptions import ParseError
from molop.io.logic.pyscf.output.locators import updated_coordinates
from molop.io.logic.qm.numeric import number
from molop.structure.utils import ATOMIC_NUMBERS
from molop.unit import atom_ureg


def atom_number(label: str) -> int | None:
    symbol = "".join(c for c in label if c.isalpha()).capitalize()
    if symbol.startswith("Ghost") or (symbol.startswith("X") and symbol != "Xe"):
        return 0
    return ATOMIC_NUMBERS.get(symbol)


def geometry(text: str, records: Mapping[str, Any], *, evidence: bool) -> dict[str, Any]:
    table = updated_coordinates(text) if records.get("optimization") else records.get("geometry")
    if not table:
        if records.get("atoms"):
            raise ParseError("Missing or incomplete PySCF geometry")
        return {}
    rows = [line.removeprefix("[INPUT]").split() for line in table.splitlines() if line.strip()]
    if records.get("atoms", len(rows)) != len(rows):
        raise ParseError("Incomplete PySCF geometry")
    atoms = []
    points = []
    for index, row in enumerate(rows, 1):
        if len(row) < 10 or row[0] != str(index) or row[5] != "AA" or row[9] != "Bohr":
            raise ParseError("Invalid PySCF coordinate row")
        atom = atom_number(row[1])
        if atom is None:
            raise ParseError(f"Unknown PySCF atom {row[1]!r}")
        if not atom:
            continue
        atoms.append(atom)
        try:
            points.append([number(value) for value in row[2:5] + row[6:9]])
        except ValueError as exc:
            raise ParseError("Invalid PySCF coordinates") from exc
    if not atoms or not np.isfinite(points).all():
        raise ParseError("Missing or non-finite PySCF coordinates")
    aa, bohr = np.split(np.asarray(points), 2, axis=1)
    if not np.allclose(aa, (bohr * atom_ureg.bohr).m_as("angstrom"), rtol=1e-7, atol=1e-7):
        raise ParseError("Inconsistent Angstrom and Bohr columns in PySCF geometry")
    fields: dict[str, Any] = {"atoms": atoms, "coords": aa * atom_ureg.angstrom}
    if evidence:
        fields["coordinate_source"] = "inherited" if records.get("inherited") else "observed"
        fields["coordinate_provenance"] = (
            "PySCF [INPUT] AA" if "[INPUT]" in table else "PySCF New geometry AA"
        )
        fields["coordinate_decimal_places"] = min(
            len(v.partition(".")[2]) for row in rows for v in row[2:5]
        )
    return fields
