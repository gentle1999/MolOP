"""Read the ground-to-excited transitions in Q-Chem's SETman output."""

from __future__ import annotations

from math import isfinite
from typing import Any

import numpy as np

from molop.io.base_models.DataClasses import (
    ElectronicConfiguration,
    ElectronicState,
    ElectronicStates,
)
from molop.io.base_models.SearchPattern import MolOPMatch, MolOPPattern
from molop.io.logic.qchem.output._shared import ELECTRONS, NUMBER, number
from molop.io.logic.qchem.output.frame_parsers._sections import EXCITATION_METHOD, QChemSections
from molop.unit import atom_ureg


_TABLE = MolOPPattern(
    content_pattern=rf"(?i)^(?P<method>{EXCITATION_METHOD})\s+Excitation Energies$"
)
_ROOT = MolOPPattern(
    content_pattern=rf"(?i)^Excited state\s+(?P<root>\d+):\s*excitation energy\s*\(eV\)\s*=\s*(?P<ev>{NUMBER})\s*$"
)
_TOTAL = MolOPPattern(
    content_pattern=rf"(?i)^Total energy for state\s+(?P<root>\d+):\s*(?P<total>{NUMBER})(?:\s+a\.?u\.?)?$"
)
_DIPOLE = MolOPPattern(
    content_pattern=(
        rf"(?i)^Trans\.\s*Mom\.\s*:\s*(?P<x>{NUMBER})\s*X\s*"
        rf"(?P<y>{NUMBER})\s*Y\s*(?P<z>{NUMBER})\s*Z$"
    )
)
_STRENGTH = MolOPPattern(content_pattern=rf"(?i)^Strength\s*:\s*(?P<f>{NUMBER})$")
_SPIN_SQUARE = MolOPPattern(content_pattern=rf"^<S(?:\*\*|\^)2>\s*:\s*(?P<s>{NUMBER})$")
_AMPLITUDE = MolOPPattern(
    content_pattern=(
        r"(?i)^(?:(?P<component>[XY]):\s*)?(?P<from>[DSV])\(\s*(?P<i>\d+)\s*\)"
        r"\s*--?>\s*(?P<to>[DSV])\(\s*(?P<j>\d+)\s*\)"
        rf"\s+amplitude\s*=\s*(?P<c>{NUMBER})(?:\s+(?P<spin>alpha|beta))?$"
    )
)
_MULTIPLICITIES = {
    "singlet": 1,
    "doublet": 2,
    "triplet": 3,
    "quartet": 4,
    "quintet": 5,
    "sextet": 6,
    "septet": 7,
}


def _configuration(
    match: MolOPMatch, electrons: tuple[int, int] | None
) -> ElectronicConfiguration | None:
    """D, S and V are separate one-based lists of double, single and virtual orbitals."""
    left, right = match.group("from").upper(), match.group("to").upper()
    i, j = int(match.group("i")), int(match.group("j"))
    coefficient = number(match.group("c"))
    if i < 1 or j < 1 or not isfinite(coefficient):
        return None
    indices = []
    if electrons is not None:
        offsets = {"D": 0, "S": min(electrons), "V": max(electrons)}
        indices = [offsets[left] + i - 1, offsets[right] + j - 1]
    component = (match.group("component") or "").upper()
    channel = (match.group("spin") or "").lower()
    return ElectronicConfiguration(
        raw=match.group(),
        label=f"{left}({i}) --> {right}({j})",
        amplitude_type="X" if component == "X" else "Y" if component == "Y" else None,
        spin_channel="alpha" if channel == "alpha" else "beta" if channel == "beta" else None,
        coefficient=coefficient,
        orbital_indices=indices,
    )


def _state_fields(line: str, data: dict[str, Any], electrons: tuple[int, int] | None) -> None:
    prefix = line[0].upper()
    if prefix == "T" and (match := _TOTAL.match(line)):
        total = number(match.group("total"))
        if int(match.group("root")) == data["root"] and isfinite(total):
            data["energy"] = total * atom_ureg.hartree
    elif prefix == "T" and (match := _DIPOLE.match(line)):
        vector = np.asarray([number(match.group(key)) for key in "xyz"])
        if np.isfinite(vector).all():
            data["transition_dipole"] = vector * atom_ureg.elementary_charge * atom_ureg.bohr
    elif prefix == "S" and (match := _STRENGTH.match(line)):
        if isfinite(strength := number(match.group("f"))):
            data["oscillator_strength"] = strength
    elif prefix == "<" and (match := _SPIN_SQUARE.match(line)):
        if isfinite(spin := number(match.group("s"))):
            data["properties"]["spin_square"] = spin
    elif prefix in "DSVXY" and (match := _AMPLITUDE.match(line)):
        if configuration := _configuration(match, electrons):
            data["configurations"].append(configuration)
    else:
        label, _, value = line.partition(":")
        label, value = label.strip().lower(), value.strip()
        if label == "multiplicity" and value:
            mult = int(value) if value.isdecimal() else _MULTIPLICITIES.get(value.lower())
            if mult and mult > 0:
                data.update(multiplicity=mult, spin=(mult - 1) / 2)
        elif label in {"symmetry", "state symmetry", "irrep"} and value:
            data["irrep"] = value


def _table_states(
    lines: list[str], method: str, electrons: tuple[int, int] | None
) -> list[ElectronicState]:
    states: list[ElectronicState] = []
    current: dict[str, Any] = {}
    for index in range(1, len(lines)):
        line = lines[index]
        if not line:
            continue
        if line.startswith("---"):
            if current or states:
                break
            continue
        if line.lower().startswith("excited state"):
            if current:
                states.append(ElectronicState(**current))
                current = {}
            # A truncated or overflowing row must still delimit the previous state.
            if (match := _ROOT.match(line)) and isfinite(ev := number(match.group("ev"))):
                root = int(match.group("root"))
                current = {
                    "state_index": len(states),
                    "root": root,
                    "label": f"Excited state {root}",
                    "is_ground_state": False,
                    "method": method,
                    "source": lines[0],
                    "excitation_energy": ev * atom_ureg.eV,
                    "properties": {},
                    "configurations": [],
                }
        elif line.startswith(("SETman timing", "State-to-state", "Transition Moments Between")):
            break
        elif current:
            _state_fields(line, current, electrons)
    if current:
        states.append(ElectronicState(**current))
    return states


def electronic_states(sections: QChemSections, *, full_response: bool) -> ElectronicStates | None:
    """Keep the preliminary solve separate from the spectrum of the final method."""
    counts = ELECTRONS.search(sections.text)
    electrons = (int(counts.group("a")), int(counts.group("b"))) if counts else None
    preliminary: list[ElectronicState] = []
    states: list[ElectronicState] = []
    for lines in sections.tables("excited"):
        if not (header := _TABLE.match(lines[0])):
            continue
        method = header.group("method").upper().replace(" ", "-")
        rows = _table_states(lines, method, electrons)
        if method.endswith(("TDA", "CIS")):
            preliminary = rows
            states = []
        else:
            states = rows
            full_response = True
    if not (states or preliminary):
        return None
    if not full_response:
        return ElectronicStates(states=preliminary)
    return ElectronicStates(states=states, preliminary_states=preliminary)
