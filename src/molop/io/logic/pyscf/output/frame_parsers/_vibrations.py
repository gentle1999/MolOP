"""Read hessian.thermo.dump_normal_mode() and dump_thermo() results."""

from math import isfinite
from typing import Any

import numpy as np

from molop.io.base_models.data_classes.vibrations import compatible_mode_count
from molop.io.base_models.DataClasses import ThermalInformations, Vibrations
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.pyscf.output.frame_parsers._geometry import atom_number
from molop.io.logic.qm.derivatives import finite_array, numeric_columns
from molop.io.logic.qm.numeric import NUMBER, number
from molop.io.logic.qm.sections import QMSections
from molop.unit import atom_ureg


_COLUMNS = {
    "Freq [cm^-1]": "frequencies",
    "Reduced mass [au]": "reduced_masses",
    # PySCF scales N/m by 1e-2, i.e. mdyne/angstrom despite the printed label.
    "Force const [Dyne/A]": "force_constants",
    "Char temp [K]": "temperatures",
}
_MODE_VALUES = MolOPPattern(
    content_pattern=r"^(?P<label>Freq \[cm\^-1\]|Reduced mass \[au\]|Force const \[Dyne/A\]|Char temp \[K\])"
    rf"(?P<values>(?: +{NUMBER})+) *$",
    content_repeat=0,
)


def _vectors(block: str, atoms: list[int], count: int) -> list[Any]:
    _, found, rows = block.partition("\nNormal mode ")
    if not found:
        return []
    try:
        ids, symbols, *columns = numeric_columns(rows.splitlines()[1 : len(atoms) + 1])
        if (
            len(columns) != count * 3
            or list(ids) != list(map(str, range(len(atoms))))
            or list(map(atom_number, symbols)) != atoms
        ):
            return []
        modes = finite_array(columns).reshape(count, 3, len(atoms)).swapaxes(1, 2)
    except ValueError:
        return []
    # Keep the numeric components of PySCF's mass-normalized Cartesian vectors.
    return [mode * atom_ureg.angstrom for mode in modes]


def _modes(sections: QMSections, atoms: list[int]) -> tuple[Vibrations | None, list[float]]:
    indices: list[int] = []
    vectors: list[Any] = []
    columns: dict[str, list[float]] = {key: [] for key in _COLUMNS.values()}
    for block in sections.blocks("modes"):
        ids = block.partition("\n")[0].split()[1:]
        if not ids or not all(token.isdecimal() for token in ids):
            return None, []
        if ids[0] == "0" and indices:  # Another harmonic analysis
            indices.clear()
            vectors.clear()
            for values in columns.values():
                values.clear()
        if list(map(int, ids)) != list(range(len(indices), len(indices) + len(ids))):
            return None, []
        indices.extend(map(int, ids))
        for entry in _MODE_VALUES.find_iter(block) or ():
            data = [number(token) for token in entry["values"].split()]
            if len(data) == len(ids) and all(map(isfinite, data)):
                columns[_COLUMNS[entry["label"]]].extend(data)
        vectors.extend(_vectors(block, atoms, len(ids)))
    n = len(indices)
    if not n or len(columns["frequencies"]) != n or not compatible_mode_count(len(atoms), n):
        return None, []
    temperatures = columns.pop("temperatures")
    fields: dict[str, Any] = {
        name: np.asarray(column) * Vibrations.default_units[name]
        for name, column in columns.items()
        if len(column) == n
    }
    if len(vectors) == n:
        fields.update(
            vibration_modes=vectors,
            normalization="source_program",
            mass_weighting="not_mass_weighted",
        )
    return Vibrations(
        source_program="PySCF",
        source_mode_indices=[*indices],
        orientation="source",
        reported_imaginary=[freq < 0 for freq in columns["frequencies"]],
        **fields,
    ), temperatures if len(temperatures) == n else []


_CONDITIONS = MolOPPattern(
    content_pattern=rf"^temperature +(?P<t>{NUMBER}) +\[K\] *\npressure +(?P<p>{NUMBER}) +\[Pa\]"
)
_ROT = MolOPPattern(
    content_pattern=rf"^Rotational constants \[GHz\](?P<values>(?: +(?:{NUMBER}|inf)){{3}}) *$"
)
_SYMMETRY = MolOPPattern(content_pattern=r"^Symmetry number +(?P<n>\d+) *$")
_ZPE = MolOPPattern(content_pattern=rf"^Zero-point energy \(ZPE\) +(?P<z>{NUMBER}) +\[Eh\]")
_QRRHO = MolOPPattern(
    content_pattern=rf"^Quasi-RRHO vibrational entropy [^\n]*freq0 = +(?P<freq>{NUMBER}) +\[cm\^-1\]"
)
_TOTALS = MolOPPattern(
    content_pattern=rf"^(?P<label>Internal energy|Enthalpy|Gibbs free energy) +\[Eh\] +(?P<value>{NUMBER})(?=\s|$)",
    content_repeat=0,
)
_THERMAL = MolOPPattern(
    content_pattern=rf"^(?P<label>Entropy|Cv|Cp) +\[J/mol/K\](?P<row>(?: +{NUMBER}){{5}}) *$"
    rf"|^Enthalpy +\[J/mol\](?P<parts>(?: +{NUMBER}){{3}}) *$",
    content_repeat=0,
)
_KEYS = {
    "Internal energy": "U_T",
    "Enthalpy": "H_T",
    "Gibbs free energy": "G_T",
    "Entropy": "S",
    "Cv": "C_V",
    "Cp": "C_P",
}


def _thermo(block: str, temperatures: list[float]) -> ThermalInformations | None:
    conditions = _CONDITIONS.match(block)
    if not conditions:
        return None
    t, p = number(conditions["t"]), number(conditions["p"])
    if not (0 < t < float("inf") and 0 < p < float("inf")):
        return None
    data: dict[str, Any] = {}
    energy = atom_ureg.Unit("hartree/particle")
    if (zpe := _ZPE.search(block)) and isfinite(value := number(zpe["z"])):
        data["ZPVE"] = value * energy
    for total in _TOTALS.find_iter(block) or ():
        if isfinite(value := number(total["value"])):
            data[_KEYS[total["label"]]] = value * energy
    if not data:
        return None
    for entry in _THERMAL.find_iter(block) or ():
        parts = [number(v) for v in (entry["row"] or entry["parts"]).split()]
        if not all(map(isfinite, parts)):
            continue
        if entry["row"]:
            unit = atom_ureg.Unit("J/mol/K")
            data[_KEYS[entry["label"]]] = parts[0] * unit
            if entry["label"] != "Entropy":
                continue
            quantity = "entropy"
        else:
            unit = atom_ureg.Unit("J/mol")
            quantity = "enthalpy"
        for term, v in zip(("translational", "rotational", "vibrational"), parts[-3:], strict=True):
            data[f"{term}_{quantity}"] = v * unit
    if rotation := _ROT.search(block):
        # PySCF explicitly prints inf for the singular axis of a linear molecule.
        tokens = rotation["values"].split()
        constants = [number(token) for token in tokens]
        if all(isfinite(v) or s == "inf" for v, s in zip(constants, tokens, strict=True)):
            data["rotational_constants"] = np.asarray(constants) * atom_ureg.gigahertz
    if symmetry := _SYMMETRY.search(block):
        data["rotational_symmetry_number"] = int(symmetry["n"])
    if (qrrho := _QRRHO.search(block)) and isfinite(frequency := number(qrrho["freq"])):
        data["rotor_reference_frequency"] = frequency * atom_ureg.cm_1
    if temperatures:
        data["vibrational_temperatures"] = np.asarray(temperatures) * atom_ureg.kelvin
        data["vibrational_temperature_mode_indices"] = list(range(len(temperatures)))
    return ThermalInformations(
        source_program="PySCF",
        entropy_model="QRRHO" if qrrho else "RRHO",
        temperature=t * atom_ureg.kelvin,
        pressure=p * atom_ureg.pascal,
        **data,
    )


def vibrations(sections: QMSections, atoms: list[int]) -> dict[str, Any]:
    fields: dict[str, Any] = {}
    modes, temperatures = _modes(sections, atoms)
    if modes is not None:
        fields["vibrations"] = modes
    records = [
        record for block in sections.blocks("thermo") if (record := _thermo(block, temperatures))
    ]
    if records:
        primary = records[0]
        fields.update(
            thermal_informations=primary,
            thermal_variants=records[1:],
            temperature=primary.temperature,
            pressure=primary.pressure,
        )
        if primary.rotational_constants is not None:
            fields["rotation_constants"] = primary.rotational_constants
    return fields
