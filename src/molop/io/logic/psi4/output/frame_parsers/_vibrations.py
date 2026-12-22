"""Harmonic spectra and the RRHO tables in Psi4 output."""

from __future__ import annotations

from math import isfinite
from typing import Any

import numpy as np

from molop.io.base_models.data_classes.vibrations import compatible_mode_count
from molop.io.base_models.DataClasses import ThermalInformations, Vibrations
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.psi4.output._shared import LINE
from molop.io.logic.qm.numeric import NUMBER, number
from molop.io.logic.qm.sections import QMSections
from molop.structure.utils import ATOMIC_NUMBERS
from molop.unit import atom_ureg


_COLUMNS = {
    "Freq [cm^-1]": "frequencies",
    "Reduced mass [u]": "reduced_masses",
    "Force const [mDyne/A]": "force_constants",
    "IR activ [km/mol]": "IR_intensities",
    "Char temp [K]": "temperatures",
}


def _numbers(tokens: list[str], size: int) -> list[float]:
    if len(tokens) != size:
        return []
    try:
        values = [-abs(number(t[:-1])) if t.endswith("i") else number(t) for t in tokens]
    except ValueError:
        return []
    return values if all(map(isfinite, values)) else []


def _vectors(lines: list[str], atoms: list[int], count: int) -> list[Any]:
    if len(lines) != len(atoms):
        return []
    rows = []
    for i, atom in enumerate(atoms):
        row = lines[i].split()
        if len(row) < 2 or row[0] != str(i + 1) or ATOMIC_NUMBERS.get(row[1].capitalize()) != atom:
            return []
        if not (values := _numbers(row[2:], 3 * count)):
            return []
        rows.append(values)
    # Psi4's default print_vibs(normco='x') uses normalized Cartesian modes in a0.
    modes = np.asarray(rows).reshape(len(atoms), count, 3).swapaxes(0, 1)
    return [mode * atom_ureg.bohr for mode in modes]


def _legacy_modes(lines: list[str], atoms: list[int]) -> Vibrations | None:
    """The older summary prints higher precision than the individual mode headers."""
    frequencies = []
    for line in lines[3:]:
        if line.startswith("---"):
            break
        row = line.split()
        if len(row) != 2 or not (values := _numbers(row[1:], 1)):
            return None
        frequencies.extend(values)
    if not frequencies or not compatible_mode_count(len(atoms), len(frequencies)):
        return None
    vectors, constants = [], []
    for i, line in enumerate(lines):
        if not line.startswith("Force constant:") or i + 2 + len(atoms) > len(lines):
            continue
        constants.extend(_numbers(line.split()[2:], 1))
        rows = [row.split() for row in lines[i + 2 : i + 2 + len(atoms)]]
        if any(
            len(row) != 5 or ATOMIC_NUMBERS.get(row[0].capitalize()) != atom
            for row, atom in zip(rows, atoms, strict=True)
        ):
            continue
        displacements = [_numbers(row[1:4], 3) for row in rows]
        if all(displacements):
            vectors.append(np.asarray(displacements) * atom_ureg.bohr)
    fields: dict[str, Any] = {}
    if len(vectors) == len(frequencies):
        fields.update(
            vibration_modes=vectors,
            normalization="source_program",
            mass_weighting="not_mass_weighted",
        )
    if (
        len(constants) == len(frequencies)
        and "Frequencies in cm^-1; force constants in au." in lines
    ):
        fields["force_constants"] = np.asarray(constants) * atom_ureg.hartree / atom_ureg.bohr**2
    return Vibrations(
        source_program="Psi4",
        orientation="source",
        frequencies=np.asarray(frequencies) * atom_ureg.cm_1,
        reported_imaginary=[v < 0 for v in frequencies],
        **fields,
    )


def _thermal_modes(sections: QMSections, n_atoms: int) -> tuple[Vibrations | None, list[float]]:
    """Older analytic Hessians can report frequencies only in the RRHO input table."""
    lines: list[str] = next(sections.tables("thermal_modes"), [])
    values, temperatures = [], []
    for index, line in enumerate(lines[1:], 1):
        row = line.split()
        if not row:
            break
        if row[0] != str(index) or not (pair := _numbers(row[1:], 2)):
            return None, []
        values.append(pair[0])
        temperatures.append(pair[1])
    if not values or not compatible_mode_count(n_atoms, len(values)):
        return None, []
    return Vibrations(
        source_program="Psi4",
        orientation="source",
        source_mode_indices=[i + 1 for i in range(len(values))],
        frequencies=np.asarray(values) * atom_ureg.cm_1,
        reported_imaginary=[v < 0 for v in values],
    ), temperatures


def vibrations(sections: QMSections, atoms: list[int]) -> tuple[Vibrations | None, list[float]]:
    if "mode" not in sections.spans:
        return _thermal_modes(sections, len(atoms))
    indices: list[int | None] = []
    modes = []
    columns: dict[str, list[float]] = {key: [] for key in _COLUMNS.values()}
    for lines in sections.tables("mode"):
        if lines[0].startswith("Irrep"):
            legacy = _legacy_modes(lines, atoms)
            summary, temperatures = _thermal_modes(sections, len(atoms))
            if legacy is None:
                return summary, temperatures
            if (
                summary is not None
                and len(legacy.frequencies) == len(summary.frequencies)
                and np.allclose(legacy.frequencies.m, summary.frequencies.m, rtol=0, atol=0.001)
            ):
                return legacy, temperatures
            return legacy, []
        labels = lines[0].split()[1:]
        if not all(t.isdecimal() for t in labels):
            return None, []
        width = len(labels)
        indices.extend(map(int, labels))
        for i, line in enumerate(lines[1:], start=1):
            if line.startswith("---"):
                modes.extend(_vectors(lines[i + 1 : i + 1 + len(atoms)], atoms, width))
                break
            label, separator, values = line.partition("]")
            if separator and (key := _COLUMNS.get(label + "]")):
                columns[key].extend(_numbers(values.split(), width))
    n = len(indices)
    if (
        not n
        or not compatible_mode_count(len(atoms), n)
        or len(set(indices)) != n
        or len(columns["frequencies"]) != n
    ):
        return None, []
    temperatures = columns.pop("temperatures")
    data: dict[str, Any] = {
        key: np.asarray(values) * Vibrations.default_units[key]
        for key, values in columns.items()
        if len(values) == n
    }
    if len(modes) == n:
        data.update(
            vibration_modes=modes,
            normalization="source_program",
            mass_weighting="not_mass_weighted",
        )
    return Vibrations(
        source_program="Psi4",
        orientation="source",
        source_mode_indices=indices,
        reported_imaginary=[v < 0 for v in columns["frequencies"]],
        **data,
    ), temperatures if len(temperatures) == n else []


_ENERGY_FIELDS = {
    "Correction ZPE": "ZPVE",
    "Correction ZPVE": "ZPVE",
    "Correction E": "TCE",
    "Correction H": "TCH",
    "Correction G": "TCG",
    "Total ZPE": "U_0",
    "Total E_0": "U_0",
    "Total E": "U_T",
    "Total H": "H_T",
    "Total G": "G_T",
    "Translational H": "translational_enthalpy",
    "Rotational H": "rotational_enthalpy",
    "Vibrational H": "vibrational_enthalpy",
    "Translational contrib to H": "translational_enthalpy",
    "Rotational contrib to H": "rotational_enthalpy",
    "Vibrational contrib to H": "vibrational_enthalpy",
}
_ENTROPY_FIELDS = {
    "Total S": "S",
    "Total Cv": "C_V",
    "Translational S": "translational_entropy",
    "Rotational S": "rotational_entropy",
    "Vibrational S": "vibrational_entropy",
}
_ENERGY = MolOPPattern(
    content_pattern=LINE
    + r"(?P<label>"
    + "|".join(_ENERGY_FIELDS)
    + rf")\b[^\n]*?[ \t]+(?P<value>{NUMBER}) +\[Eh\]",
    content_repeat=0,
)
_ENTROPY = MolOPPattern(
    content_pattern=LINE
    + r"(?P<label>"
    + "|".join(_ENTROPY_FIELDS)
    + rf") +(?P<value>{NUMBER}) +\[cal/\(mol K\)\]",
    content_repeat=0,
)
_TEMPERATURE = MolOPPattern(
    content_pattern=rf"(?:Temperature:|Total [EHG], [^\n]+? at) +(?P<value>{NUMBER}) +\[K\]"
)
_PRESSURE = MolOPPattern(content_pattern=rf"(?:Pressure:|P =) +(?P<value>{NUMBER}) +\[Pa\]")
_WEIGHT = MolOPPattern(content_pattern=rf"mol\. weight = +(?P<value>{NUMBER}) +\[u\]")
_SYMMETRY = MolOPPattern(content_pattern=r"symmetry no\.(?: =|:) +(?P<value>\d+)")


def thermochemistry(sections: QMSections, temperatures: list[float]) -> dict[str, Any]:
    records: list[dict[str, Any]] = []
    data: dict[str, Any] = {}
    for text in sections.blocks("thermo"):
        if data and (
            "Inputs to Thermochemistry" in text
            or ("Components <==" in text and ("S" in data or "G_T" in data))
        ):
            records.append(data)
            data = {}
        if temperature := _TEMPERATURE.search(text):
            data["temperature"] = number(temperature["value"]) * atom_ureg.kelvin
        if pressure := _PRESSURE.search(text):
            data["pressure"] = number(pressure["value"]) * atom_ureg.pascal
        if mass := _WEIGHT.search(text):
            data["molecular_mass"] = number(mass["value"]) * atom_ureg.amu
        if symmetry := _SYMMETRY.search(text):
            data["rotational_symmetry_number"] = int(symmetry["value"])
        for entry in _ENERGY.find_iter(text) or ():
            if isfinite(value := number(entry["value"])):
                data[_ENERGY_FIELDS[entry["label"]]] = value * atom_ureg.Unit("hartree/particle")
        for entry in _ENTROPY.find_iter(text) or ():
            if isfinite(value := number(entry["value"])):
                data[_ENTROPY_FIELDS[entry["label"]]] = value * atom_ureg.Unit("calorie/mol/K")
    if data:
        records.append(data)
    if not records:
        return {}
    if temperatures:
        for entry_data in records:
            entry_data["vibrational_temperatures"] = np.asarray(temperatures) * atom_ureg.kelvin
            entry_data["vibrational_temperature_mode_indices"] = list(range(len(temperatures)))
    primary, *variants = [
        ThermalInformations(source_program="Psi4", entropy_model="RRHO", **record)
        for record in records
    ]
    return {
        "thermal_informations": primary,
        "thermal_variants": variants,
        **{key: records[0][key] for key in ("temperature", "pressure") if key in records[0]},
    }
