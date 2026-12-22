"""Source-aligned atomic populations, bond orders, spin and electric moments."""

from __future__ import annotations

from math import isfinite
from typing import Any

import numpy as np

from molop.io.base_models.DataClasses import (
    AtomicPopulationSeries,
    BondOrderMatrix,
    BondOrders,
    ChargeSpinPopulations,
    Polarizability,
    TotalSpin,
)
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.psi4.output.frame_parsers._geometry import square_matrix
from molop.io.logic.qm.numeric import NUMBER, number
from molop.io.logic.qm.sections import QMSections
from molop.structure.utils import ATOMIC_NUMBERS
from molop.unit import atom_ureg


_SPIN = MolOPPattern(
    content_pattern=rf"@S(?P<square>\^2)? +Observed: +(?P<value>{NUMBER})", content_repeat=0
)
_MOMENT = MolOPPattern(
    content_pattern=rf"^[ \t]*(?:Dipole|Quadrupole|Octupole|Hexadecapole) +(?P<axis>[XYZ]+)"
    rf" *: +{NUMBER} +{NUMBER} +(?P<total>{NUMBER})[ \t]*$",
    content_repeat=0,
)
_LEGACY = MolOPPattern(
    content_pattern=rf"\b(?P<axis>[XYZ]{{1,2}}): +(?P<value>{NUMBER})", content_repeat=0
)
# In the shared model, diagonal elements precede the off-diagonal ones.
_AXES = {
    "dipole": ("X", "Y", "Z"),
    "quadrupole": ("XX", "YY", "ZZ", "XY", "XZ", "YZ"),
    "octapole": ("XXX", "YYY", "ZZZ", "XYY", "XXY", "XXZ", "XZZ", "YZZ", "YYZ", "XYZ"),
    "hexadecapole": (
        "XXXX",
        "YYYY",
        "ZZZZ",
        "XXXY",
        "XXXZ",
        "XYYY",
        "YYYZ",
        "XZZZ",
        "YZZZ",
        "XXYY",
        "XXZZ",
        "YYZZ",
        "XXYZ",
        "XYYZ",
        "XYZZ",
    ),
}


def _populations(lines: list[str], atoms: list[int]) -> dict[str, AtomicPopulationSeries]:
    if len(lines) < len(atoms) + 2:
        return {}
    header = lines[1].split()
    if header[:2] != ["Center", "Symbol"] or header[-1] != "Total":
        return {}
    rows = []
    for i, atom in enumerate(atoms):
        row = lines[i + 2].split()
        if (
            len(row) != len(header)
            or row[0] != str(i + 1)
            or ATOMIC_NUMBERS.get(row[1].capitalize()) != atom
        ):
            return {}
        try:
            rows.append([number(value) for value in row[2:]])
        except ValueError:
            return {}
    if not np.isfinite(rows).all():
        return {}
    scheme = lines[0].split()[0].lower().replace("ö", "o")
    result = {}
    for column, suffix, quantity in (
        ("Total", "charges", "charge"),
        ("Spin", "spins", "spin_density"),
    ):
        if column in header:
            index = header.index(column) - 2
            result[f"{scheme}_{suffix}"] = AtomicPopulationSeries(
                scheme=scheme,
                quantity=quantity,
                values=[row[index] for row in rows],
                source_label=lines[0],
                spin_channel="total" if column == "Spin" else None,
            )
    return result


def _bonds(sections: QMSections, n: int) -> dict[str, BondOrderMatrix]:
    orders = {}
    for block in sections.blocks("bonds"):
        lines = [
            line.strip()
            for line in block.partition("Alpha Contribution:")[0].splitlines()
            if line.strip()
        ]
        if len(lines) < 3:
            continue
        start = 2 if lines[1] == "Total Bond Index:" else 1
        if (values := square_matrix(lines[start:], n)) is not None:
            scheme = lines[0].split()[0].lower()
            orders[scheme + "_bond_order"] = BondOrderMatrix(
                scheme=scheme, values=values, spin_channel="total", source_label=lines[0]
            )
    return orders


def _moments(sections: QMSections) -> dict[str, Any]:
    moments = {}
    for block in sections.blocks("moments"):
        heading = block.partition("\n")[0].strip()
        if heading.startswith("Multipole"):
            totals = {
                entry["axis"]: number(entry["total"]) for entry in _MOMENT.find_iter(block) or ()
            }
            for field, axes in _AXES.items():
                if all(axis in totals and isfinite(totals[axis]) for axis in axes):
                    unit = atom_ureg.elementary_charge * atom_ureg.bohr ** len(axes[0])
                    moments[field] = np.asarray([totals[axis] for axis in axes]) * unit
        else:
            field = heading.partition(" Moment:")[0].lower().replace(" ", "_")
            axes = _AXES["dipole" if field == "dipole" else "quadrupole"]
            values = {m["axis"]: number(m["value"]) for m in _LEGACY.find_iter(block) or ()}
            if all(axis in values and isfinite(values[axis]) for axis in axes):
                unit = (
                    atom_ureg.debye if field == "dipole" else atom_ureg.debye * atom_ureg.angstrom
                )
                moments[field] = np.asarray([values[axis] for axis in axes]) * unit
    return moments


def properties(sections: QMSections, atoms: list[int]) -> dict[str, Any]:
    fields: dict[str, Any] = {}
    spin = {}
    for match in _SPIN.find_iter(sections.last_block("spin")) or ():
        if isfinite(value := number(match["value"])):
            spin["spin_square" if match["square"] else "spin_quantum_number"] = value
    if spin:
        fields["total_spin"] = TotalSpin(**spin)
    populations = {}
    for lines in sections.tables("charges"):
        populations.update(_populations(lines, atoms))
    if populations:
        fields["charge_spin_populations"] = ChargeSpinPopulations(populations=populations)
    if orders := _bonds(sections, len(atoms)):
        fields["bond_orders"] = BondOrders(bond_orders=orders)
    if moments := _moments(sections):
        fields["polarizability"] = Polarizability(**moments)
    return fields
