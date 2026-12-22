"""Spin, atom-aligned populations and dipole components."""

from typing import Any

import numpy as np

from molop.io.base_models.DataClasses import ChargeSpinPopulations, Polarizability, TotalSpin
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.qchem.output._shared import NUMBER, number
from molop.structure.utils import ATOMIC_NUMBERS
from molop.unit import atom_ureg


_TABLES = {
    "Ground-State Mulliken Net Atomic Charges": "mulliken",
    "Ground-State ChElPG Net Atomic Charges": "chelpg",
    "Hirshfeld Atomic Charges": "hirshfeld",
    "Charge Model 5": "cm5",
    "Merz-Kollman ESP Net Atomic Charges": "esp",
    "Merz-Kollman RESP Net Atomic Charges": "resp",
}
_SPIN = MolOPPattern(content_pattern=rf"^[ \t]*<S(?:\^|\*\*)2>\s*=\s*(?P<s>{NUMBER})")
_DIPOLE = MolOPPattern(
    content_pattern=(
        rf"^[ \t]*Dipole Moment \(Debye\)\s+X\s+(?P<x>{NUMBER})\s+Y\s+(?P<y>{NUMBER})\s+Z\s+(?P<z>{NUMBER})"
    )
)


def _population_table(lines: list[str], start: int, atoms: list[int]) -> dict[str, Any]:
    label = lines[start]
    scheme = _TABLES[label]
    row = start + 1
    while row < len(lines) and not lines[row]:
        row += 1
    if row >= len(lines) or not lines[row].startswith("Atom") or "Charge" not in lines[row]:
        return {}
    spin = "Spin" in lines[row]
    data: list[list[float]] = []
    for i, line in enumerate(lines[row + 2 : row + 2 + len(atoms)]):
        tokens = line.split()
        if (
            len(tokens) != 3 + int(spin)
            or tokens[0] != str(i + 1)
            or ATOMIC_NUMBERS.get(tokens[1].capitalize()) != atoms[i]
        ):
            return {}
        try:
            data.append([number(token) for token in tokens[2:]])
        except ValueError:
            return {}
    if len(data) != len(atoms) or not np.isfinite(data).all():
        return {}
    result = {
        scheme + "_charges": {
            "scheme": scheme,
            "quantity": "charge",
            "source_label": label,
            "values": [values[0] for values in data],
        }
    }
    if spin:
        result[scheme + "_spins"] = {
            "scheme": scheme,
            "quantity": "spin_density",
            "spin_channel": "total",
            "source_label": label,
            "values": [values[1] for values in data],
        }
    return result


def properties(text: str, lines: list[str], atoms: list[int]) -> dict[str, Any]:
    fields: dict[str, Any] = {}
    if spin := _SPIN.search(text):
        fields["total_spin"] = TotalSpin(spin_square=number(spin.group("s")))
    if dipole := _DIPOLE.search(text):
        xyz = np.asarray([number(dipole.group(axis)) for axis in "xyz"])
        fields["polarizability"] = Polarizability(dipole=xyz * atom_ureg.debye)
    populations = {}
    for index, line in enumerate(lines):
        if line in _TABLES:
            populations.update(_population_table(lines, index, atoms))
    if populations:
        fields["charge_spin_populations"] = ChargeSpinPopulations(populations=populations)
    return fields
