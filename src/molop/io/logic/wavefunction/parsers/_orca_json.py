"""ORCA orca_2json molecular data in native AO order."""

from __future__ import annotations

import json
from enum import Enum, auto
from typing import Any

import numpy as np

from molop.io.base_models.data_classes.wavefunction import OrbitalSpin
from molop.io.base_models.DataClasses import ChargeSpinPopulations, GaussianBasis, Wavefunction
from molop.io.codec_exceptions import FormatMismatchError
from molop.io.logic.orca._ao import orca_ao
from molop.io.logic.orca._basis_conventions import ORCA_SPHERICAL_PHASE
from molop.io.logic.wavefunction.parsers._basis import BasisBuilder
from molop.io.logic.wavefunction.parsers._common import orbital_fields
from molop.structure.utils import ATOMIC_NUMBERS
from molop.unit import atom_ureg


ORCA_MOLECULAR_KEYS = frozenset({'"Molecule"', '"Atoms"', '"HFTyp"'})


def check_orca_json(text: str) -> None:
    if not text.lstrip().startswith("{") or not all(k in text for k in ORCA_MOLECULAR_KEYS):
        raise FormatMismatchError("Expected an orca_2json molecular export")


def _unique_fields(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    fields = dict(pairs)
    if len(fields) != len(pairs):
        raise ValueError("Duplicate ORCA JSON key")
    return fields


def read_orca_json(text: str) -> tuple[dict[str, Any], dict[str, Any]]:
    check_orca_json(text)
    document = json.loads(text, object_pairs_hook=_unique_fields)
    mol = document.get("Molecule")
    if not isinstance(mol, dict) or not isinstance(mol.get("Atoms"), list) or not mol["Atoms"]:
        raise ValueError("Missing ORCA JSON atom records")
    metadata = {"qm_software": "ORCA"}
    header = document.get("ORCA Header", {})
    if isinstance(header, dict) and (version := header.get("Version")):
        metadata["qm_software_version"] = version
    return mol, metadata


def _numbers(values: list[Any], field: str) -> list[Any]:
    # JSON booleans and strings such as "1_0" would silently become 1 and
    # 10 under NumPy's float conversion. Check before mixing numeric types.
    if not isinstance(values, list) or any(type(v) not in (int, float) for v in values):
        raise ValueError(f"Expected JSON numbers in ORCA {field}")
    return values


def _array(value: Any, field: str) -> list[Any]:
    if value is None:
        return []
    if not isinstance(value, list):
        raise ValueError(f"Expected ORCA JSON array for {field}")
    return value


def _matrix(rows: list[list[Any]], field: str) -> np.ndarray:
    if not isinstance(rows, list) or not rows:
        raise ValueError(f"Expected a non-empty ORCA JSON matrix for {field}")
    return np.asarray([_numbers(row, field) for row in rows], dtype=float)


def _basis(atoms: list[dict[str, Any]]) -> GaussianBasis | None:
    builder = BasisBuilder(p_order="zxy", spherical_phase=ORCA_SPHERICAL_PHASE)
    for i, atom in enumerate(atoms):
        # Version 5 labels the orbital basis BasisFunctions. Auxiliary
        # sets such as BasisAuxJ have their own axes and are never appended.
        for shell in _array(atom.get("Basis", atom.get("BasisFunctions")), "Basis"):
            exponents = _numbers(shell["Exponents"], "Exponents")
            coefficients = _numbers(shell["Coefficients"], "Coefficients")
            rows = list(zip(exponents, coefficients, strict=True))
            builder.add(i, shell["Shell"].lower(), rows, pure=True)
    return builder.build() if builder.functions else None


def _values(rows: list[dict[str, Any]], key: str) -> np.ndarray | None:
    if not rows or all(row.get(key) is None for row in rows):
        return None
    if any(row.get(key) is None for row in rows):
        raise ValueError(f"Incomplete ORCA JSON {key} column")
    result = np.asarray(_numbers([row[key] for row in rows], key), dtype=float)
    if result.shape != (len(rows),) or not np.isfinite(result).all():
        raise ValueError(f"Invalid ORCA JSON {key} column")
    return result


def _orbitals(mol: dict[str, Any], atoms: list[dict[str, Any]]) -> Wavefunction | None:
    basis = _basis(atoms)
    orbital_data = mol.get("MolecularOrbitals")
    if orbital_data is None:
        orbital_data = {}
    density_data = mol.get("Densities")
    if density_data is None:
        density_data = {}
    if not isinstance(orbital_data, dict) or not isinstance(density_data, dict):
        raise ValueError("Expected ORCA JSON objects for MolecularOrbitals and Densities")
    mos = _array(orbital_data.get("MOs"), "MOs")
    overlap = mol.get("S-Matrix")
    if overlap is not None:
        overlap = _matrix(overlap, "S-Matrix")
    densities = {
        name: _matrix(matrix, name)
        for name, matrix in density_data.items()
        if matrix is not None and not name.upper().startswith("RDM2")
    }
    if mos:
        coefficients = _matrix([mo["MOCoefficients"] for mo in mos], "MOCoefficients")
        if coefficients.ndim != 2 or not coefficients.shape[1]:
            raise ValueError("Expected one ORCA JSON coefficient vector per MO")
        width = coefficients.shape[1]
        if basis is not None and width != basis.n_functions:
            raise ValueError("ORCA JSON coefficient shape does not match the orbital basis")
    else:
        width = (
            basis.n_functions
            if basis
            else len(overlap if overlap is not None else next(iter(densities.values()), []))
        )
        if not width:
            return None
        coefficients = np.empty((0, width))
    reference = mol["HFTyp"].strip().upper()
    unrestricted = reference in {"UHF", "UKS"}
    if mos and reference not in {"RHF", "RKS", "ROHF", "ROKS", "UHF", "UKS"}:
        raise ValueError(f"Unsupported ORCA JSON orbital reference {reference!r}")
    labels = _array(orbital_data.get("OrbitalLabels"), "OrbitalLabels")
    spins: list[OrbitalSpin]
    if unrestricted:
        if len(mos) % 2:
            raise ValueError("ORCA JSON requires equally sized alpha and beta blocks")
        size = len(mos) // 2
        spins = ["alpha" if i < size else "beta" for i in range(len(mos))]
        indices = list(range(size)) * 2
        # ORCA repeats the same AO axis for each spin block.
        if len(labels) == 2 * width:
            if labels[:width] != labels[width:]:
                raise ValueError("Inconsistent ORCA JSON alpha and beta AO labels")
            labels = labels[:width]
    else:
        spins = ["alpha_beta"] * len(mos)
        indices = list(range(len(mos)))
    centers = [f.center_index for f in basis.functions] if basis else []
    if labels:
        if len(labels) != width:
            raise ValueError("ORCA JSON AO labels do not match the coefficient shape")
        elements = [atom["ElementNumber"] for atom in atoms]
        identified = [ao for label in labels if (ao := orca_ao(label, elements)) is not None]
        if identified:
            indices_by_ao = [center for center, _ in identified]
            if len(identified) != len(labels) or (centers and centers != indices_by_ao):
                raise ValueError("ORCA JSON AO labels do not match the orbital basis")
            centers = indices_by_ao
            labels = [label for _, label in identified]
    energies = _values(mos, "OrbitalEnergy")
    energy_unit = str(orbital_data.get("EnergyUnit", "Eh")).strip().lower()
    if energies is not None and energy_unit not in ("eh", "hartree", "ev"):
        raise ValueError("Unknown ORCA JSON orbital EnergyUnit")
    occupations = _values(mos, "Occupancy")
    if occupations is not None and (
        (occupations < 0).any() or (occupations > (1 if unrestricted else 2)).any()
    ):
        raise ValueError("Invalid ORCA JSON orbital occupation")
    return Wavefunction(
        source_format="orcajson",
        nuclear_charges=np.asarray(
            _numbers([a.get("NuclearCharge", a["ElementNumber"]) for a in atoms], "NuclearCharge")
        ),
        basis=basis,
        ao_center_indices=centers,
        ao_labels=labels,
        coefficients=coefficients,
        energies=energies * (atom_ureg.eV if energy_unit == "ev" else atom_ureg.hartree)
        if energies is not None
        else None,
        occupations=occupations,
        occupancy_origin="observed" if occupations is not None else "unknown",
        orbital_kind="molecular" if mos else "unknown",
        symmetries=[mo.get("OrbitalSymLabel") for mo in mos],
        spins=spins,
        source_indices=indices,
        spin_resolved=unrestricted and bool(mos),
        spin_assignment="reported" if mos else "unknown",
        overlap_matrix=overlap,
        density_matrices=densities,
    )


def _populations(atoms: list[dict[str, Any]]) -> ChargeSpinPopulations | None:
    populations = {}
    for label, scheme in (("Mulliken", "mulliken"), ("Loewdin", "lowdin")):
        for key, quantity in (("Charge", "charge"), ("Spin", "spin_density")):
            if (values := _values(atoms, label + key)) is not None:
                populations[f"{scheme}_{key.lower()}s"] = {
                    "scheme": scheme,
                    "quantity": quantity,
                    "values": values,
                    "source_label": label + key,
                    "spin_channel": "total" if key == "Spin" else None,
                }
    return (
        ChargeSpinPopulations.model_validate({"populations": populations}) if populations else None
    )


class ORCAJSONParsePhase(Enum):
    STRUCTURE = auto()
    ORBITALS = auto()
    POPULATIONS = auto()
    DONE = auto()


def _run_structure_phase(mol: dict[str, Any], atoms: list[dict[str, Any]]) -> dict[str, Any]:
    numbers = [atom["ElementNumber"] for atom in atoms]
    for i, (atom, z) in enumerate(zip(atoms, numbers, strict=True)):
        index = atom.get("Idx", i)
        if (
            type(index) is not int
            or index != i
            or type(z) is not int
            or z not in ATOMIC_NUMBERS.values()
            or not z
        ):
            raise ValueError("Invalid ORCA JSON atom index or element")
    xyz = _matrix([atom["Coords"] for atom in atoms], "Coords")
    if xyz.shape != (len(atoms), 3) or not np.isfinite(xyz).all():
        raise ValueError("Invalid ORCA JSON coordinates")
    unit = mol["CoordinateUnits"].strip().lower()
    if unit not in ("angs", "angstrom", "angstroms", "bohr", "bohrs", "au"):
        raise ValueError("Unknown ORCA JSON CoordinateUnits")
    return {
        "atoms": numbers,
        "coords": (xyz * (atom_ureg.angstrom if unit.startswith("ang") else atom_ureg.bohr)).to(
            "angstrom"
        ),
        "charge": mol["Charge"],
        "multiplicity": mol["Multiplicity"],
        "method": mol["HFTyp"],
    }


def extract_orca_json(mol: dict[str, Any], *, structure_only: bool) -> dict[str, Any]:
    try:
        atoms = mol["Atoms"]
        fields: dict[str, Any] = {}
        phase = ORCAJSONParsePhase.STRUCTURE
        while phase is not ORCAJSONParsePhase.DONE:
            if phase is ORCAJSONParsePhase.STRUCTURE:
                fields = _run_structure_phase(mol, atoms)
                phase = ORCAJSONParsePhase.DONE if structure_only else ORCAJSONParsePhase.ORBITALS
            elif phase is ORCAJSONParsePhase.ORBITALS:
                if (wf := _orbitals(mol, atoms)) is not None:
                    values = orbital_fields(wf, effective_charges=False)
                    # The molecular metadata is authoritative for broken-symmetry cases.
                    values.pop("multiplicity", None)
                    fields.update(values)
                phase = ORCAJSONParsePhase.POPULATIONS
            elif phase is ORCAJSONParsePhase.POPULATIONS:
                if (populations := _populations(atoms)) is not None:
                    fields["charge_spin_populations"] = populations
                phase = ORCAJSONParsePhase.DONE
            else:
                raise AssertionError(f"Unexpected ORCA JSON phase {phase!r}")
        return fields
    except (AttributeError, TypeError, KeyError, OverflowError) as exc:
        raise ValueError(f"Malformed ORCA JSON molecular record ({exc})") from exc
