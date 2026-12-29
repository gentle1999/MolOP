"""xTB atomic and electronic data from charges, wbo and xtbout.json files."""

from __future__ import annotations

import json
from typing import Any

import numpy as np

from molop.io.base_models.DataClasses import (
    BondOrderMatrix,
    BondOrders,
    ChargeSpinPopulations,
    MolecularOrbitals,
    Polarizability,
    QMModelChemistry,
)
from molop.io.logic.xtb.output.parsers._xtb_derivatives import number
from molop.io.logic.xtb.output.parsers._xtb_output_extractors import (
    _command_tokens,
    _option_value,
    extract_xtb_charge,
    extract_xtb_multiplicity,
    extract_xtb_tasks,
    resolve_xtb_method,
    xtb_energy,
)
from molop.io.logic.xtb.output.parsers._xtb_vibrations import physical_modes
from molop.unit import atom_ureg


def extract_charges(
    charges: list[float], source: str, *, scheme: str = "mulliken"
) -> dict[str, Any]:
    if not charges:
        raise ValueError("Empty xTB charge table")
    populations = ChargeSpinPopulations.model_validate(
        {
            "populations": {
                f"{scheme}_charges": {
                    "values": charges,
                    "quantity": "charge",
                    "scheme": scheme,
                    "source_label": source,
                }
            }
        }
    )
    return {"charge_spin_populations": populations, "source_atom_count": len(charges)}


def extract_wbo(text: str | list[Any], atom_count: int | None) -> dict[str, Any]:
    pairs: dict[tuple[int, int], float] = {}
    indices: set[int] = set()
    from_json = isinstance(text, list)
    rows = text.splitlines() if isinstance(text, str) else text
    for line in rows:
        if from_json:
            if not isinstance(line, list):
                raise ValueError("Expected a row in xTB JSON bond orders")
            tokens = line
        else:
            tokens = line.split()
            if not tokens:
                continue
        if len(tokens) != 3 or not all(
            type(token) is int if from_json else token.isascii() and token.isdecimal()
            for token in tokens[:2]
        ):
            raise ValueError(f"Malformed xTB wbo row: {line!r}")
        i, j = sorted([int(token) - 1 for token in tokens[:2]])
        if i < 0 or i == j or (i, j) in pairs or (atom_count and j >= atom_count):
            raise ValueError(f"Invalid or repeated xTB wbo atom pair: {line!r}")
        indices.update((i, j))
        pairs[i, j] = _json_number(tokens[2]) if from_json else number(tokens[2])
    if not pairs:
        raise ValueError("Empty xTB wbo table")
    # A sparse pair list has no atom count. With no other source, require
    # consecutive axes before allocating a dense matrix from the indices.
    if not atom_count and max(indices) + 1 != len(indices):
        raise ValueError("Non-contiguous wbo indices require a companion atom count")
    n = atom_count or len(indices)
    matrix = np.full((n, n), np.nan)
    for (i, j), value in pairs.items():
        matrix[i, j] = matrix[j, i] = value
    record = BondOrderMatrix(
        scheme="wiberg",
        values=matrix,
        source_label="xtbout.json bond orders" if from_json else "xTB wbo",
        missing_reason="pair absent from the sparse wbo list",
        metadata={
            "source_program": "xTB",
            "basis": "AO",
            "atom_count_source": "companion" if atom_count else "largest printed index",
        },
    )
    return {
        "bond_orders": BondOrders(bond_orders={"wiberg_bond_order": record}),
        "source_atom_count": n,
    }


def _json_fields(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    data: dict[str, Any] = {}
    for key, value in pairs:
        # Native xTB 6.4.1 writes two different arrays with this same
        # ambiguous unit label. Neither has a usable unit contract.
        key = key.lower().replace(" / ", "/")
        if key == "ir intensities/amu":
            continue
        if key in data:
            raise ValueError(f"Duplicate xTB JSON key {key!r}")
        data[key] = value
    return data


def read_xtb_json(text: str) -> dict[str, Any]:
    # Native PTB may start its bond list with a comma on a separate line.
    if '"PTB"' in text:
        text = text.replace('"bond orders": [\n,\n', '"bond orders": [\n', 1)
    # xTB 6.7.1 can write an overflowing I8 field in the unused torsion
    # table of GFN-FF systems with no torsions. Keep result arrays strict.
    if '"GFN-FF"' in text and "********" in text:
        start = text.find('"tlist"')
        end = text.find('"', start + len('"tlist"'))
        if 0 <= start < end:
            text = text[:start] + text[start:end].replace("********", "null") + text[end:]
    data = json.loads(text, object_pairs_hook=_json_fields)
    if (
        not isinstance(data, dict)
        or not isinstance(data.get("xtb version"), str)
        or not data["xtb version"].strip()
    ):
        raise ValueError("Missing xtb version in xtbout.json")
    call = data.get("program call", "")
    method = data.get("method")
    if not isinstance(call, str) or not isinstance(method, (str, type(None))):
        raise ValueError("Malformed xTB JSON metadata")
    for label in (
        "number of electrons",
        "number of molecular orbitals",
        "number of unpaired electrons",
    ):
        if label in data and (type(data[label]) is not int or data[label] < 0):
            raise ValueError(f"Expected a non-negative integer for xTB JSON {label}")
    # Normalize once for metadata, companion checks and energy evidence.
    data["method"] = resolve_xtb_method(method, _command_tokens(call))
    return data


def xtb_json_metadata(data: dict[str, Any]) -> dict[str, Any]:
    call = data.get("program call", "")
    method = data.get("method")
    tokens = _command_tokens(call)
    multiplicity = extract_xtb_multiplicity("", tokens)
    if "number of unpaired electrons" in data:
        reported = 1 + data["number of unpaired electrons"]
        if _option_value(tokens, "--uhf", "-u") is not None and multiplicity != reported:
            raise ValueError("Inconsistent multiplicity in xTB JSON and program call")
        multiplicity = reported
    if multiplicity < 1:
        raise ValueError("xTB unpaired electron count cannot be negative")
    return {
        "qm_software_version": data["xtb version"].split()[0],
        "method": method or "",
        "model_chemistry": QMModelChemistry(
            method_family="MM" if method == "GFN-FF" else "SEMIEMPIRICAL",
            method=method,
            raw_keywords=call,
        ),
        "keywords": call,
        "multiplicity": multiplicity,
        "charge": extract_xtb_charge("", tokens),
        "task_requests": extract_xtb_tasks(tokens),
    }


def _json_number(value: Any) -> float:
    if type(value) in (float, int):
        try:
            if np.isfinite(result := float(value)):
                return result
        except OverflowError:
            pass
    raise ValueError(f"Expected finite number in xTB JSON, got {value!r}")


def extract_json_properties(data: dict[str, Any], *, evidence: bool) -> dict[str, Any]:
    def vector(key: str) -> list[float] | None:
        if key not in data:
            return None
        if not isinstance(data[key], list) or not data[key]:
            raise ValueError(f"Expected nonempty array for xTB JSON {key}")
        return [_json_number(value) for value in data[key]]

    def atomic_array(key: str, width: int) -> np.ndarray:
        rows = data[key]
        if (
            not isinstance(rows, list)
            or not rows
            or any(not isinstance(row, list) or len(row) != width for row in rows)
        ):
            raise ValueError(f"Expected N by {width} array for xTB JSON {key}")
        if fields.setdefault("source_atom_count", len(rows)) != len(rows):
            raise ValueError(f"Inconsistent xTB JSON atom count for {key}")
        return np.asarray([[_json_number(value) for value in row] for row in rows])

    fields: dict[str, Any] = {}
    method = data.get("method")
    source = "gfnff_lists.json" if method == "GFN-FF" else "xtbout.json"
    # Standalone PTB is a property calculation. Its JSON writer emits
    # zero placeholders for both the electronic and total energy.
    if "total energy" in data:
        total = _json_number(data["total energy"])
        if method != "PTB" or total != 0:
            fields["energies"] = xtb_energy(total, f"{source} total energy", method, evidence)
    if "gradient norm" in data:
        fields["final_gradient_norm"] = (
            _json_number(data["gradient norm"]) * atom_ureg.hartree / atom_ureg.bohr
        )
    if dipole := vector("dipole/a.u.") or vector("dipole"):
        fields["polarizability"] = Polarizability(
            dipole=np.asarray(dipole) * atom_ureg.elementary_charge * atom_ureg.bohr
        )
    charges = vector("partial charges")
    if charges:
        fields.update(extract_charges(charges, "xtbout.json partial charges"))
    if "shell charges" in data:
        shells = data["shell charges"]
        if (
            not isinstance(shells, list)
            or not shells
            or any(not isinstance(row, list) or not row for row in shells)
            or fields.setdefault("source_atom_count", len(shells)) != len(shells)
        ):
            raise ValueError("Inconsistent xTB JSON shell charges")
        fields["shell_charges"] = [np.asarray([_json_number(v) for v in row]) for row in shells]
    if "bond orders" in data:
        if not isinstance(data["bond orders"], list):
            raise ValueError("Expected xTB JSON bond order rows")
        if data["bond orders"]:
            fields.update(extract_wbo(data["bond orders"], fields.get("source_atom_count")))
    if "eeq" in data and method == "GFN-FF":
        fields.update(
            extract_charges(
                atomic_array("eeq", 1)[:, 0].tolist(), "gfnff_lists.json eeq", scheme="eeq"
            )
        )
    for key, width, power in (("atomic dipole moments", 3, 1), ("atomic quadrupole moments", 6, 2)):
        if key in data:
            fields[key.replace(" ", "_")] = (
                atomic_array(key, width) * atom_ureg.elementary_charge * atom_ureg.bohr**power
            )
    energies = vector("orbital energies/ev")
    occupations = vector("fractional occupation")
    if energies or occupations:
        if not energies or not occupations or len(energies) != len(occupations):
            raise ValueError("Inconsistent xTB JSON orbital count")
        declared = data.get("number of molecular orbitals", len(energies))
        # write_json_ptb_wavefunction stops at HOMO + 8 but reports all AOs.
        if type(declared) is not int or (
            declared != len(energies)
            and not (
                method == "PTB" and declared > len(energies) >= 8 and occupations[-8:] == [0.0] * 8
            )
        ):
            raise ValueError("Inconsistent xTB JSON orbital count")
        fields["source_orbital_count"] = declared
        if "number of electrons" in data:
            electrons = data["number of electrons"]
            # Fractional occupations in native JSON are rounded to eight places.
            if abs(sum(occupations) - electrons) > max(1e-6, len(occupations) * 5.1e-9):
                raise ValueError("xTB JSON orbital occupancies disagree with the electron count")
        mult = xtb_json_metadata(data)["multiplicity"]
        fields["molecular_orbitals"] = MolecularOrbitals.from_spatial_orbitals(
            (np.asarray(energies) * atom_ureg.electron_volt).to("hartree"),
            occupations,
            closed_shell=mult == 1,
            high_spin=mult > 1
            and occupations.count(1) == mult - 1
            and all(v in (0, 1, 2) for v in occupations),
        )
    if frequencies := vector("vibrational frequencies/rcm"):
        if "source_atom_count" in fields and len(frequencies) != 3 * fields["source_atom_count"]:
            raise ValueError("xTB JSON vibrational and atom counts differ")
        fields.update(
            physical_modes(
                frequencies,
                ir=vector("ir intensities/km/mol"),
                masses=vector("reduced masses"),
                raman=vector("raman activities/a^4/amu"),
                method=method,
                tolerance=0.0005,
            )
        )
    if not fields:
        raise ValueError("No supported result in xtbout.json")
    return fields
