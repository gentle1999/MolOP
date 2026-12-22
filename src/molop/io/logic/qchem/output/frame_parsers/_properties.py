"""Spin, atom-aligned populations and dipole components."""

from math import isfinite
from typing import Any

import numpy as np

from molop.io.base_models.DataClasses import (
    ChargeSpinPopulations,
    ElectronicState,
    ElectronicStates,
    Polarizability,
    TotalSpin,
)
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.qchem.output._shared import NUMBER, number
from molop.io.logic.qchem.output.frame_parsers._sections import POPULATION_TABLES, QChemSections
from molop.structure.utils import ATOMIC_NUMBERS
from molop.unit import atom_ureg


_SPIN = MolOPPattern(content_pattern=rf"^[ \t]*<S(?:\^|\*\*)2>\s*=\s*(?P<s>{NUMBER})")
_DIPOLE = MolOPPattern(
    content_pattern=(
        rf"^[ \t]*Dipole Moment \(Debye\)\s+X\s+(?P<x>{NUMBER})\s+Y\s+(?P<y>{NUMBER})\s+Z\s+(?P<z>{NUMBER})"
    )
)


_STATE = MolOPPattern(
    content_pattern=r"(?i)^(?P<label>Excited State|Singlet|Triplet)\s+(?P<index>\d+)\s*:$"
)
_COMPONENTS = MolOPPattern(
    content_pattern=(
        rf"^Cartesian components \[D\]:\s*\[\s*(?P<x>{NUMBER})\s*,"
        rf"\s*(?P<y>{NUMBER})\s*,\s*(?P<z>{NUMBER})\s*\]$"
    )
)


def _atom_table(
    lines: list[str], start: int, atoms: list[int], width: int, *, numeric_atoms: bool = False
) -> list[list[float]]:
    """Require every row to match both the printed index and the local atom order."""
    data = []
    for i, line in enumerate(lines[start : start + len(atoms)]):
        tokens = line.split()
        if len(tokens) != 2 + width or tokens[0] != str(i + 1):
            return []
        if numeric_atoms:
            if tokens[1] != str(atoms[i]):
                return []
        elif ATOMIC_NUMBERS.get(tokens[1].capitalize()) != atoms[i]:
            return []
        try:
            data.append([number(token) for token in tokens[2:]])
        except ValueError:
            return []
    return data if len(data) == len(atoms) and np.isfinite(data).all() else []


def _population_table(lines: list[str], start: int, atoms: list[int]) -> dict[str, Any]:
    label = lines[start]
    row = start + 1
    while row < len(lines) and not lines[row]:
        row += 1
    if row >= len(lines):
        return {}
    header = " ".join(lines[row].split())
    if not header.startswith("Atom "):
        return {}
    scheme = POPULATION_TABLES.get(label, label.split()[0].lower())
    if header.startswith("Atom Trans. (e)"):
        columns = [("transition_charges", "transition_charge")]
    elif header.startswith("Atom Charge"):
        columns = [("charges", "charge")]
        if "Spin" in header:
            columns.append(("spins", "spin_density"))
    else:
        return {}
    if header.endswith("h+ e- Del q"):
        columns.extend(
            [("holes", "hole"), ("electrons", "electron"), ("delta_charges", "charge_difference")]
        )
    elif header.endswith("h+ (alpha) h+ (beta) e- (alpha) e- (beta)"):
        columns.extend(
            [
                ("alpha_holes", "hole"),
                ("beta_holes", "hole"),
                ("alpha_electrons", "electron"),
                ("beta_electrons", "electron"),
            ]
        )
    data = _atom_table(lines, row + 2, atoms, len(columns))
    if not data:
        return {}
    result = {}
    for index, (suffix, quantity) in enumerate(columns):
        key = scheme + "_" + suffix
        if columns[0][1] == "transition_charge" and index:
            key = scheme + "_transition_" + suffix
        channel = suffix.split("_")[0] if suffix.startswith(("alpha_", "beta_")) else None
        result[key] = {
            "scheme": scheme,
            "quantity": quantity,
            "spin_channel": "total" if quantity == "spin_density" else channel,
            "source_label": label,
            "values": [values[index] for values in data],
        }
    return result


def _sm12_populations(sections: QChemSections, atoms: list[int]) -> dict[str, Any]:
    # The solvent loop prints a table for each iteration. Only use the last
    # table of a converged SCF and prefer explicit analysis tables when present.
    if not (spans := sections.spans.get("solvent")):
        return {}
    if sections.text.find("Convergence criterion met", spans[-1][0]) < 0:
        return {}
    lines = sections.last_table("solvent")
    schemes = (
        ("cm5", "hirshfeld")
        if "CM5PAC" in lines[0]
        else ("chelpg",)
        if "ChelpG" in lines[0]
        else ()
    )
    if not schemes or len(lines) < 5 or lines[2].lower().split() != ["center", "atomic", *schemes]:
        return {}
    data = _atom_table(lines, 5, atoms, len(schemes), numeric_atoms=True)
    if not data:
        return {}
    return {
        scheme + "_charges": {
            "scheme": scheme,
            "quantity": "charge",
            "source_label": lines[0],
            "values": [row[j] for row in data],
        }
        for j, scheme in enumerate(schemes)
    }


def _state_analysis(
    lines: list[str], atoms: list[int], states: ElectronicStates
) -> tuple[dict[str, Any], np.ndarray | None]:
    """Separate libwfa reference, state and transition densities (manual §10.2.12)."""
    reference: dict[str, Any] = {}
    dipole = None
    section = ""
    current: ElectronicState | None = None
    for i in range(1, len(lines)):
        line = lines[i]
        if line == "Ground State (Reference) :":
            section, current = "reference", None
        elif line in (
            "Analysis of Unrelaxed Density Matrices",
            "Transition Density Matrix Analysis",
        ):
            section = "transition" if line.startswith("Transition") else "state"
            current = None
        elif line.startswith("Analysis of ") or line == "Cartesian Multipole Moments":
            section, current = "", None
        elif line.endswith(":") and (match := _STATE.match(line)):
            current = None
            if section not in {"state", "transition"}:
                continue
            index = int(match.group("index"))
            spin = {"singlet": 1, "triplet": 3}.get(match.group("label").lower())
            candidates = [
                s for s in states if s.root == index and (spin is None or s.multiplicity == spin)
            ]
            if len(candidates) == 1:
                current = candidates[0]
        elif current is None and section != "reference":
            continue
        elif line.startswith(("Mulliken Population Analysis", "Lowdin Population Analysis")):
            data = _population_table(lines, i, atoms)
            if not data or (section == "transition") != any(
                "transition_charges" in key for key in data
            ):
                continue
            if current is None:
                reference.update(data)
            else:
                previous = current.charge_spin_populations
                current.charge_spin_populations = ChargeSpinPopulations(
                    populations=(previous.populations if previous else {}) | data
                )
        elif (
            line.startswith("Dipole moment [D]:")
            and section != "transition"
            and i + 1 < len(lines)
            and (vector := _COMPONENTS.match(lines[i + 1]))
        ):
            values = np.asarray([number(vector.group(key)) for key in "xyz"])
            if not np.isfinite(values).all():
                continue
            if current is None:
                dipole = values
            else:
                current.dipole = values * atom_ureg.debye
    return reference, dipole


def properties(
    sections: QChemSections, atoms: list[int], states: ElectronicStates | None
) -> dict[str, Any]:
    fields: dict[str, Any] = {}
    if (spin := next(sections.matches("spin", _SPIN), None)) and isfinite(
        square := number(spin.group("s"))
    ):
        fields["total_spin"] = TotalSpin(spin_square=square)
    populations = _sm12_populations(sections, atoms)
    xyz = None
    # A preliminary TDA analysis cannot describe a subsequent full response.
    spans = sections.spans
    if states and "analysis" in spans and spans["analysis"][-1][0] > spans["excited"][-1][0]:
        reference, xyz = _state_analysis(sections.last_table("analysis"), atoms, states)
        populations.update(reference)
    if dipole := next(sections.matches("dipole", _DIPOLE), None):
        xyz = np.asarray([number(dipole.group(axis)) for axis in "xyz"])
    if xyz is not None and np.isfinite(xyz).all():
        fields["polarizability"] = Polarizability(dipole=xyz * atom_ureg.debye)
    for lines in sections.tables("population"):
        if lines[0] in POPULATION_TABLES:
            populations.update(_population_table(lines, 0, atoms))
    if populations:
        fields["charge_spin_populations"] = ChargeSpinPopulations(populations=populations)
    return fields
