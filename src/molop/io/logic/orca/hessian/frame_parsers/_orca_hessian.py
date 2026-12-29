"""ORCA formatted Cartesian Hessians and their mode-indexed vibrational data."""

from __future__ import annotations

from enum import Enum, auto
from typing import Any

import numpy as np

from molop.io.base_models.DataClasses import Energies, ThermalInformations, Vibrations
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import FormatMismatchError
from molop.io.logic.orca.log.frame_parsers._orca_extractors import orca_mode_offset
from molop.io.logic.qm.derivatives import finite_array, finite_number, numeric_columns
from molop.structure.utils import ATOMIC_NUMBERS
from molop.unit import atom_ureg


class ORCAHessianParsePhase(Enum):
    INDEX = auto()
    ATOMS = auto()
    MATRIX = auto()
    VIBRATIONS = auto()
    DONE = auto()


_HEADER = MolOPPattern(content_pattern=r"(?i)\A\s*\$orca_hessian_file[ \t]*\r?$")
_SECTION = MolOPPattern(content_pattern=r"(?<=^[ \t]*)\$[^\r\n]*", content_repeat=0)


def check_orca_hessian(text: str) -> None:
    if not _HEADER.match(text):
        raise FormatMismatchError("Expected an ORCA $orca_hessian_file header")


def _sections(text: str, *, structure_only: bool) -> dict[str, list[str]]:
    """Locate dollar sections first. Only split the rows of selected tables."""
    check_orca_hessian(text)
    selected = {"$atoms", "$multiplicity", "$charge"}
    if not structure_only:
        selected.update(
            {
                "$hessian",
                "$vibrational_frequencies",
                "$normal_modes",
                "$ir_spectrum",
                "$raman_spectrum",
                "$act_energy",
                "$frequency_scale_factor",
            }
        )
    records: dict[str, list[str]] = {}
    repeated_ir = False
    markers = iter(_SECTION.find_iter(text) or ())
    next(markers, None)  # The required file header.
    marker = next(markers, None)
    while marker is not None:
        label = marker.group().strip().lower()
        if label == "$orca_hessian_file":
            raise ValueError("Multiple ORCA Hessian files in one source")
        if label == "$end":
            if any(
                line and not line.startswith("#")
                for line in map(str.strip, text[marker.end() :].splitlines())
            ):
                raise ValueError("Unexpected ORCA Hessian data after $end")
            break
        start = marker.end()
        marker = next(markers, None)
        if label not in selected:
            continue
        end = marker.start() if marker is not None else len(text)
        lines = [
            line
            for raw in text[start:end].splitlines()
            if (line := raw.strip()) and not line.startswith("#")
        ]
        if label == "$ir_spectrum" and label in records and not repeated_ir:
            # ORCA 5.0.4 can repeat the zero spectrum of an isolated atom.
            if records[label] != lines:
                raise ValueError("Conflicting ORCA $ir_spectrum sections")
            repeated_ir = True
        elif label in records:
            raise ValueError(f"Duplicate ORCA {label} section")
        else:
            records[label] = lines
    return records


def _integer(token: str) -> int:
    if not token.isascii() or "_" in token:
        raise ValueError(f"Invalid ORCA Hessian integer {token!r}")
    return int(token)


def _matrix(rows: list[str], label: str, size: int) -> np.ndarray:
    """Reassemble blocks by their zero-based indices without symmetrizing the data."""
    shape = [size, size] if label == "$normal_modes" else [size]
    if not rows or [_integer(v) for v in rows[0].split()] != shape:
        raise ValueError(f"Missing or inconsistent ORCA {label} dimensions")
    if (len(rows) - 1) % (size + 1) or sum(map(len, rows)) < size * size:
        raise ValueError(f"Incomplete ORCA {label} matrix")
    matrix = np.empty((size, size))
    seen: set[int] = set()
    expected_rows = tuple(range(size))
    for start in range(1, len(rows), size + 1):
        columns = [_integer(i) for i in rows[start].split()]
        if (
            len(set(columns)) != len(columns)
            or seen.intersection(columns)
            or min(columns) < 0
            or max(columns) >= size
        ):
            raise ValueError(f"Invalid ORCA {label} column indices")
        seen.update(columns)
        indices, *values = numeric_columns(rows[start + 1 : start + 1 + size])
        if len(values) != len(columns) or tuple(map(int, indices)) != expected_rows:
            raise ValueError(f"Invalid ORCA {label} row indices or width")
        matrix[:, columns] = finite_array(values).T
    if len(seen) != size:
        raise ValueError(f"Missing columns in ORCA {label}")
    return matrix


def _spectrum(rows: list[str], frequencies: np.ndarray, name: str) -> np.ndarray:
    if len(rows) != len(frequencies) + 1 or _integer(rows[0]) != len(frequencies):
        raise ValueError(f"Incomplete ORCA {name} spectrum")
    width = len(rows[1].split())
    if width not in ((5, 6) if name == "IR" else (3,)):
        raise ValueError(f"Unrecognized ORCA {name} spectrum columns")
    spectrum = np.empty((len(frequencies), width))
    for i, line in enumerate(rows[1:]):
        values = [finite_number(v) for v in line.split()]
        if len(values) != width or abs(values[0] - frequencies[i]) > 0.0051:
            raise ValueError(f"Inconsistent ORCA {name} spectrum row {i}")
        spectrum[i] = values
    return spectrum


def _vibrations(records: dict[str, list[str]], count: int) -> Vibrations | None:
    size = 3 * count
    if "$vibrational_frequencies" not in records and not records.keys() & {
        "$normal_modes",
        "$ir_spectrum",
        "$raman_spectrum",
    }:
        return None
    rows = records.get("$vibrational_frequencies", [])
    if len(rows) != size + 1 or _integer(rows[0]) != size:
        raise ValueError("Incomplete ORCA $vibrational_frequencies")
    frequencies = np.empty(size)
    for i, line in enumerate(rows[1:]):
        index, value = line.split()
        if _integer(index) != i:
            raise ValueError("Invalid ORCA frequency index")
        frequencies[i] = finite_number(value)
    zeros = next((i for i, f in enumerate(frequencies) if f != 0), size)
    start = orca_mode_offset(zeros, size, count)
    data: dict[str, Any] = {
        "frequencies": frequencies[start:] * atom_ureg.cm_1,
        "source_mode_indices": list(range(start, size)),
        "source_program": "ORCA",
        "orientation": "source",
    }
    if "$normal_modes" in records:
        modes = _matrix(records["$normal_modes"], "$normal_modes", size)
        data.update(
            vibration_modes=[
                column.reshape(count, 3) * atom_ureg.angstrom for column in modes.T[start:]
            ],
            normalization="source_program",
            mass_weighting="not_mass_weighted",
        )
    if "$ir_spectrum" in records:
        # Older files place intensity just after wavenumber. ORCA 5 adds
        # epsilon before Int. Both layouts end with the three dipole axes.
        ir = _spectrum(records["$ir_spectrum"], frequencies, "IR")
        data["IR_intensities"] = ir[start:, -4] * atom_ureg.Unit("km/mol")
    if "$raman_spectrum" in records:
        raman = _spectrum(records["$raman_spectrum"], frequencies, "Raman")
        data["raman_activities"] = raman[start:, 1] * atom_ureg.Unit("angstrom**4/amu")
        data["raman_depolarization_ratios"] = raman[start:, 2] * atom_ureg.dimensionless
    return Vibrations.model_validate(data) if start < size else None


def _run_atoms_phase(records: dict[str, list[str]]) -> dict[str, Any]:
    rows = records.get("$atoms", [])
    if len(rows) < 2 or _integer(rows[0]) != len(rows) - 1:
        raise ValueError("Missing or incomplete ORCA $atoms")
    atoms, masses, coords = [], [], []
    for line in rows[1:]:
        symbol, mass, x, y, z = line.split()
        number = ATOMIC_NUMBERS.get(symbol.capitalize())
        if not number or (weight := finite_number(mass)) <= 0:
            raise ValueError(f"Invalid ORCA Hessian atom or mass in {line!r}")
        atoms.append(number)
        masses.append(weight)
        coords.append([finite_number(v) for v in (x, y, z)])
    fields: dict[str, Any] = {
        "atoms": atoms,
        "coords": (np.asarray(coords) * atom_ureg.bohr).to("angstrom"),
        "atomic_masses": np.asarray(masses) * atom_ureg.amu,
        "atomic_masses_source": "orca_hess_atoms",
    }
    for name in ("charge", "multiplicity"):
        if "$" + name in records:
            (value,) = records["$" + name]
            fields[name] = _integer(value)
    return fields


def _run_matrix_phase(records: dict[str, list[str]], fields: dict[str, Any]) -> None:
    if "$frequency_scale_factor" in records:
        (token,) = records["$frequency_scale_factor"]
        # Stored frequencies already include this scale factor.
        fields["thermal_informations"] = ThermalInformations(
            source_program="ORCA", frequency_scale_factor=finite_number(token)
        )
    if "$act_energy" in records:
        (token,) = records["$act_energy"]
        # Older writers leave a literal zero placeholder in this field.
        if energy := finite_number(token):
            fields["energies"] = Energies(electronic_energy=energy * atom_ureg.hartree)
    matrix = _matrix(records.get("$hessian", []), "$hessian", 3 * len(fields["atoms"]))
    fields["hessian"] = matrix * atom_ureg.Unit("hartree / bohr**2")
    fields["hessian_orientation"] = "source"


def extract_orca_hessian(text: str, *, structure_only: bool = False) -> dict[str, Any]:
    """Use the same transitions for standalone files and log companions."""
    records: dict[str, list[str]] = {}
    fields: dict[str, Any] = {}
    phase = ORCAHessianParsePhase.INDEX
    while phase is not ORCAHessianParsePhase.DONE:
        if phase is ORCAHessianParsePhase.INDEX:
            records = _sections(text, structure_only=structure_only)
            phase = ORCAHessianParsePhase.ATOMS
        elif phase is ORCAHessianParsePhase.ATOMS:
            fields = _run_atoms_phase(records)
            phase = ORCAHessianParsePhase.DONE if structure_only else ORCAHessianParsePhase.MATRIX
        elif phase is ORCAHessianParsePhase.MATRIX:
            _run_matrix_phase(records, fields)
            phase = ORCAHessianParsePhase.VIBRATIONS
        elif phase is ORCAHessianParsePhase.VIBRATIONS:
            if modes := _vibrations(records, len(fields["atoms"])):
                fields["vibrations"] = modes
            phase = ORCAHessianParsePhase.DONE
        else:
            raise AssertionError(f"Unexpected ORCA Hessian phase: {phase!r}")
    return fields
