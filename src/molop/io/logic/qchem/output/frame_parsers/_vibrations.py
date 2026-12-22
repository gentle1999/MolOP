"""Harmonic frequency blocks and the Q-Chem thermal corrections table."""

from __future__ import annotations

from typing import Any

import numpy as np

from molop.io.base_models.DataClasses import ThermalInformations, Vibrations
from molop.io.base_models.SearchPattern import MolOPMatch, MolOPPattern
from molop.io.logic.qchem.output._shared import NUMBER, number
from molop.io.logic.qchem.output.frame_parsers._sections import QChemSections
from molop.structure.utils import ATOMIC_NUMBERS
from molop.unit import atom_ureg


_MODE_FIELDS = {
    "frequency": "frequencies",
    "force cnst": "force_constants",
    "red. mass": "reduced_masses",
    "ir intens": "IR_intensities",
    "raman intens": "raman_activities",
    "depolar": "raman_depolarization_ratios",
}
_THERMO_HEADER = MolOPPattern(
    content_pattern=(
        rf"(?i)STANDARD THERMODYNAMIC QUANTITIES AT\s+(?P<t>{NUMBER})\s*K"
        rf"\s+AND\s+(?P<p>{NUMBER})\s+ATM\b"
    )
)
_QRRHO = MolOPPattern(
    content_pattern=(
        rf"(?i)Quasi-RRHO corrections using alpha\s*=\s*(?P<alpha>{NUMBER}),?\s*"
        rf"and omega\s*=\s*(?P<omega>{NUMBER})\s*cm\^-1"
    )
)
_THERMAL_FIELDS = {
    "Zero point vibrational energy": ("ZPVE", "kcal/mol"),
    "Total Enthalpy": ("TCH", "kcal/mol"),
    "Total Entropy": ("S", "cal/mol.K"),
    "Molecular Mass": ("molecular_mass", "amu"),
    "Translational Enthalpy": ("translational_enthalpy", "kcal/mol"),
    "Rotational Enthalpy": ("rotational_enthalpy", "kcal/mol"),
    "Vibrational Enthalpy": ("vibrational_enthalpy", "kcal/mol"),
    "Translational Entropy": ("translational_entropy", "cal/mol.K"),
    "Rotational Entropy": ("rotational_entropy", "cal/mol.K"),
    "Vibrational Entropy": ("vibrational_entropy", "cal/mol.K"),
}


def _values(tokens: list[str], width: int) -> list[float]:
    if len(tokens) != width:
        return []
    try:
        values = [number(token) for token in tokens]
    except ValueError:
        return []
    return values if np.isfinite(values).all() else []


def _displacements(lines: list[str], atoms: list[int], width: int) -> list[Any]:
    if len(lines) != len(atoms):
        return []
    vectors = []
    for atom, line in zip(atoms, lines, strict=True):
        tokens = line.split()
        if not tokens or ATOMIC_NUMBERS.get(tokens[0].capitalize()) != atom:
            return []
        if not (row := _values(tokens[1:], 3 * width)):
            return []
        vectors.append(row)
    modes = np.asarray(vectors).reshape(len(atoms), width, 3).swapaxes(0, 1)
    return [mode * atom_ureg.angstrom for mode in modes]


def vibrations(sections: QChemSections, atoms: list[int]) -> Vibrations | None:
    indices: list[int | None] = []
    modes: list[Any] = []
    columns: dict[str, list[float]] = {field: [] for field in _MODE_FIELDS.values()}
    for lines in sections.tables("mode"):
        tokens = lines[0].split()[1:]
        if not tokens or not all(token.isdecimal() for token in tokens):
            continue
        width = len(tokens)
        block: dict[str, list[float]] = {}
        vectors = []
        for row in range(1, len(lines)):
            label, sep, values = lines[row].partition(":")
            if not sep:
                if lines[row].split() == ["X", "Y", "Z"] * width:
                    vectors = _displacements(lines[row + 1 : row + 1 + len(atoms)], atoms, width)
                break
            if key := _MODE_FIELDS.get(label.lower()):
                block[key] = _values(values.split(), width)
        if not block.get("frequencies"):
            continue
        indices.extend(map(int, tokens))
        modes.extend(vectors)
        for key, values_list in block.items():
            columns[key].extend(values_list)
    if not indices or len(indices) > 3 * len(atoms) or len(set(indices)) != len(indices):
        return None
    # A missing optional row in one block must never shift later mode assignments.
    data = {
        key: np.asarray(values) * Vibrations.default_units[key]
        for key, values in columns.items()
        if len(values) == len(indices)
    }
    if len(modes) == len(indices):
        data.update(vibration_modes=modes, normalization="source_program")
    return Vibrations(
        source_program="Q-Chem", orientation="source", source_mode_indices=indices, **data
    )


def _thermal_table(
    header: MolOPMatch, lines: list[str], atoms: list[int]
) -> tuple[list[ThermalInformations], list[float]]:
    conditions = _values([header.group("t"), header.group("p")], 2)
    if not conditions:
        return [], []
    common: dict[str, Any] = {
        "source_program": "Q-Chem",
        "temperature": conditions[0] * atom_ureg.kelvin,
        "pressure": conditions[1] * atom_ureg.atm,
    }
    values: dict[str, Any] = {}
    corrected: dict[str, Any] = {}
    masses: list[float] = []
    for line in lines:
        if line.startswith("Total job time:"):
            break
        if line[:5].lower() == "quasi" and (interpolation := _QRRHO.match(line)):
            params = _values([interpolation.group("alpha"), interpolation.group("omega")], 2)
            if params:
                corrected.update(
                    rotor_damping_exponent=params[0],
                    rotor_reference_frequency=params[1] * atom_ureg.cm_1,
                )
            continue
        label, _, value = line.partition(":")
        tokens = line.split()
        target = values
        if label.startswith("QRRHO-"):
            label = label.removeprefix("QRRHO-").replace("Vib.", "Vibrational")
            target = corrected
        if label in _THERMAL_FIELDS:
            key, unit = _THERMAL_FIELDS[label]
            parts = value.split()
            if len(parts) == 2 and parts[1] == unit and (scalar := _values(parts[:1], 1)):
                target[key] = atom_ureg.Quantity(scalar[0], ThermalInformations.default_units[key])
        elif line.startswith("Rotational Symmetry Number is ") and tokens[-1].isdigit():
            values["rotational_symmetry_number"] = int(tokens[-1])
        elif line.startswith("Eigenvalues --") and (moments := _values(tokens[2:], 3)):
            values["moments_of_inertia"] = np.asarray(moments) * atom_ureg.amu * atom_ureg.bohr**2
        elif (
            len(tokens) == 7
            and tokens[0] == "Atom"
            and tokens[2] == "Element"
            and tokens[4:6] == ["Has", "Mass"]
            and tokens[1] == str(len(masses) + 1)
            and len(masses) < len(atoms)
            and ATOMIC_NUMBERS.get(tokens[3].capitalize()) == atoms[len(masses)]
            and (mass := _values(tokens[-1:], 1))
            and mass[0] > 0
        ):
            masses.append(mass[0])
    # Q-Chem reports corrections to electronic energy, not absolute H or G.
    # Keep the printed RRHO values even when a second model is present.
    records = [ThermalInformations(entropy_model="RRHO", **common, **values)]
    if {"TCH", "S", "vibrational_entropy", "vibrational_enthalpy"} & corrected.keys():
        records.append(ThermalInformations(entropy_model="QRRHO", **common, **corrected))
    return records, masses


def thermochemistry(sections: QChemSections, atoms: list[int]) -> dict[str, Any]:
    records: list[ThermalInformations] = []
    fields: dict[str, Any] = {}
    for lines in sections.tables("thermo"):
        if not (header := _THERMO_HEADER.match(lines[0])):
            continue
        table, masses = _thermal_table(header, lines[1:], atoms)
        if table and not records and len(masses) == len(atoms):
            fields.update(
                atomic_masses=np.asarray(masses) * atom_ureg.amu,
                atomic_masses_source="qchem_thermochemistry",
            )
        records.extend(table)
    if records:
        primary = records[0]
        fields.update(
            temperature=primary.temperature,
            pressure=primary.pressure,
            thermal_informations=primary,
            thermal_variants=records[1:],
        )
    return fields
