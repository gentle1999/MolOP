"""Psi4 labels orbital energies by irrep and reports occupied subspaces separately."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from molop.io.base_models.DataClasses import MolecularOrbitals
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.psi4.output._shared import LINE
from molop.io.logic.qm.numeric import NUMBER, number
from molop.io.logic.qm.sections import QMSections
from molop.unit import atom_ureg


_OCCUPATION = MolOPPattern(
    content_pattern=LINE
    + r"(?P<kind>(?:Doubly|Singly) Occupied|(?:Alpha |Beta )?(?:Occupied|Virtual)):",
    content_repeat=0,
)
_COUNTS = MolOPPattern(
    content_pattern=LINE + r"Total +\d+ +(?P<nmo>\d+)(?: +\d+ +\d+ +\d+ +\d+)? *$"
)
_FRACTION = MolOPPattern(
    content_pattern=LINE
    + rf"(?P<spin>Alpha|Beta) orbital +(?P<index>\d+) will contain +(?P<value>{NUMBER}) electron",
    content_repeat=0,
)
_ELECTRONS = MolOPPattern(content_pattern=r"Nalpha += +(?P<a>\d+)\s+Nbeta += +(?P<b>\d+)")


@dataclass
class _Channel:
    energies: list[float] = field(default_factory=list)
    symmetries: list[str | None] = field(default_factory=list)
    occupancies: list[float | None] = field(default_factory=list)

    def extend(self, body: str, occupation: float) -> bool:
        tokens = body.split()
        if len(tokens) % 2:
            return False
        for label in tokens[::2]:
            irrep = label.lstrip("0123456789")
            if not irrep or label == irrep:
                return False
            self.symmetries.append(irrep)
        try:
            self.energies.extend(number(v) for v in tokens[1::2])
        except ValueError:
            return False
        self.occupancies.extend([occupation] * (len(tokens) // 2))
        return True


def orbital_levels(sections: QMSections) -> MolecularOrbitals | None:
    table, footer, _ = sections.last_block("levels").partition("Final Occupation by Irrep:")
    headings = _OCCUPATION.find_matches(table)
    labels = [header["kind"] for header in headings]
    separate = labels == ["Alpha Occupied", "Alpha Virtual", "Beta Occupied", "Beta Virtual"]
    if not separate and labels not in (
        ["Doubly Occupied", "Virtual"],
        ["Doubly Occupied", "Singly Occupied", "Virtual"],
    ):
        return None
    alpha, beta = _Channel(), _Channel()
    for index, header in enumerate(headings):
        kind = labels[index]
        end = headings[index + 1].start() if index + 1 < len(headings) else len(table)
        channel = beta if kind.startswith("Beta") else alpha
        occupation = 0.0 if kind.endswith("Virtual") else 2.0 if kind.startswith("Doubly") else 1.0
        if not channel.extend(table[header.end() : end], occupation):
            return None
    counts = _COUNTS.search(sections.text)
    nmo = len(alpha.energies)
    if not nmo or (int(counts["nmo"]) != nmo if counts else not footer):
        return None
    if separate and len(beta.energies) != nmo:
        return None
    if not np.isfinite(alpha.energies).all() or not np.isfinite(beta.energies).all():
        return None
    if electrons := _ELECTRONS.search(sections.text):
        a = alpha.occupancies.count(1.0) + alpha.occupancies.count(2.0)
        b = beta.occupancies.count(1.0) if separate else alpha.occupancies.count(2.0)
        if (a, b) != (int(electrons["a"]), int(electrons["b"])):
            return None
    levels = np.asarray(alpha.energies) * atom_ureg.hartree
    if not separate:
        singly = "Singly Occupied" in labels
        return MolecularOrbitals.from_spatial_orbitals(
            levels,
            alpha.occupancies,
            closed_shell=not singly,
            high_spin=singly,
            symmetries=alpha.symmetries,
        )
    if "Fractionally-Occupied SCF Iterations" in sections.text:
        fractional = _FRACTION.find_matches(sections.text)
        if not fractional:
            return None
        for entry in fractional:
            target = alpha if entry["spin"] == "Alpha" else beta
            i, value = int(entry["index"]) - 1, number(entry["value"])
            if not 0 <= i < nmo or not 0 <= value <= 1:
                return None
            target.occupancies[i] = value
    return MolecularOrbitals(
        orbital_basis="spin_resolved",
        alpha_energies=levels,
        beta_energies=np.asarray(beta.energies) * atom_ureg.hartree,
        alpha_occupancies=alpha.occupancies,
        beta_occupancies=beta.occupancies,
        alpha_symmetries=alpha.symmetries,
        beta_symmetries=beta.symmetries,
    )
