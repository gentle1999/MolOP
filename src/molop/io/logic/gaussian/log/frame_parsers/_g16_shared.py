from __future__ import annotations

from typing import Any

import numpy as np
from pint.facets.numpy.quantity import NumpyQuantity
from pint.facets.plain import PlainQuantity

from molop.io.base_models.DataClasses import MolecularOrbitals
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.gaussian.log.parsers._g16_log_patterns import g16_log_patterns
from molop.io.logic.gaussian.log.parsers._g16_timing import extract_g16_timings
from molop.io.logic.qm.numeric import parse_rotational_constant
from molop.unit import atom_ureg


INPUT_COORDS = g16_log_patterns.INPUT_COORDS
STANDARD_COORDS = g16_log_patterns.STANDARD_COORDS
SCF_ENERGIES = g16_log_patterns.SCF_ENERGIES
ISOTROPIC_POLARIZABILITY = g16_log_patterns.ISOTROPIC_POLARIZABILITY
POPULATION_ANALYSIS = g16_log_patterns.POPULATION_ANALYSIS
FREQUENCY_ANALYSIS = g16_log_patterns.FREQUENCY_ANALYSIS
THERMOCHEMISTRY_PART = g16_log_patterns.THERMOCHEMISTRY_PART
FORCES_IN_CARTESIAN = g16_log_patterns.FORCES_IN_CARTESIAN
HESSIAN_IN_CARTESIAN = g16_log_patterns.HESSIAN_IN_CARTESIAN
BERNY_STATE_MAJOR_PART = g16_log_patterns.BERNY_STATE_MAJOR_PART
BERNY_STATE_BACKUP_PART = g16_log_patterns.BERNY_STATE_BACKUP_PART
ELECTRIC_DIPOLE_PART = g16_log_patterns.ELECTRIC_DIPOLE_PART
ENERGIES_IN_ARCHIVE_TAIL = g16_log_patterns.ENERGIES_IN_ARCHIVE_TAIL
THERMOCHEMISTRY_IN_ARCHIVE_TAIL = g16_log_patterns.THERMOCHEMISTRY_IN_ARCHIVE_TAIL
HESSIAN_IN_ARCHIVE_TAIL = g16_log_patterns.HESSIAN_IN_ARCHIVE_TAIL
ARCHIVE_TAIL = g16_log_patterns.ARCHIVE_TAIL


def _finite_value(raw: str) -> float | None:
    if raw.startswith("*"):
        return None
    value = float(raw.replace("D", "E").replace("d", "e"))
    return value if np.isfinite(value) else None


def extract_coords(
    table: str,
    pattern: MolOPPattern,
) -> tuple[list[int], NumpyQuantity] | tuple[None, None]:
    if not table or pattern.end_pattern_compiled is None:
        return None, None
    # A complete orientation table has two header rules and a final rule.
    # Never silently shorten the molecule by skipping a malformed atom row.
    parts = pattern.end_pattern_compiled.split(table, maxsplit=3)
    if len(parts) != 4:
        raise ValueError("Incomplete Gaussian orientation table")
    unit = atom_ureg.angstrom
    if label := g16_log_patterns.ORIENTATION_UNITS.search(parts[1]):
        name = label["unit"].strip().lower()
        if name in {"bohr", "bohrs", "a.u.", "au"}:
            unit = atom_ureg.bohr
        elif name not in {"angstrom", "angstroms", "ang", "å"}:
            raise ValueError(f"Unknown Gaussian orientation unit {name!r}")
    rows = parts[2]
    coords_match = pattern.find_matches(rows)
    if len(coords_match) != sum(bool(line.strip()) for line in rows.splitlines()):
        raise ValueError("Malformed Gaussian orientation row")
    if not coords_match:
        raise ValueError("Empty Gaussian orientation table")
    atoms: list[int] = []
    coords: list[list[float]] = []
    for index, matched in enumerate(coords_match, 1):
        number = int(matched.group("atomic_number"))
        if int(matched.group("index")) != index or number > 118:
            raise ValueError("Invalid Gaussian orientation center index or atomic number")
        atoms.append(number)
        coords.append(
            [
                float(matched.group(axis).replace("D", "E").replace("d", "e"))
                for axis in ("x", "y", "z")
            ]
        )
    array = np.asarray(coords)
    if not np.isfinite(array).all():
        raise ValueError("Gaussian orientation coordinates must be finite")
    return atoms, (array * unit).to(atom_ureg.angstrom)


def extract_rotation_constants(block: str) -> NumpyQuantity | None:
    if matched := g16_log_patterns.ROTATIONAL_CONST.search(block):
        return (
            np.array(
                [
                    parse_rotational_constant(matched.group("a")),
                    parse_rotational_constant(matched.group("b")),
                    parse_rotational_constant(matched.group("c")),
                ],
            )
            * atom_ureg.gigahertz
        )
    return None


def _extract_float_tokens(text: str, *, decimal_places: int | None = None) -> list[float]:
    pattern = g16_log_patterns.float_token(decimal_places)
    return [
        float(matched.group("value").replace("D", "E").replace("d", "E"))
        for matched in pattern.find_matches(text)
    ]


def _fixed_f10_5_fields(row: str) -> list[str]:
    """Recover Gaussian's adjacent fixed-width columns, including overflow."""
    row = row.strip()
    padded = row.rjust(((len(row) + 9) // 10) * 10)
    fields = [padded[i : i + 10].strip() for i in range(0, len(padded), 10)]
    if not all(g16_log_patterns.F10_5_FIELD.match(field) for field in fields):
        return []
    return fields


def _parse_orbital_line_values(energies: str) -> list[float]:
    row = energies.strip()
    if fields := _fixed_f10_5_fields(row):
        return [np.nan if field.startswith("*") else float(field) for field in fields]
    if not g16_log_patterns.ORBITAL_VALUES.match(row):
        return []
    values = [
        float(token.replace("D", "E").replace("d", "E"))
        for token in g16_log_patterns.NUMBER_TOKEN.find_named_group_values(row, "value")
    ]
    return values if np.isfinite(values).all() else []


def _extract_labeled_float_tokens(
    text: str,
    label: str,
    *,
    expected_count: int | None = None,
    decimal_places: int | None = None,
) -> list[float]:
    for line in text.splitlines():
        stripped = line.strip()
        if not stripped.startswith(label):
            continue
        body = stripped.removeprefix(label)
        values = _extract_float_tokens(body)
        if expected_count is None or len(values) >= expected_count:
            return values if expected_count is None else values[:expected_count]
        if decimal_places is not None:
            precise_values = _extract_float_tokens(body, decimal_places=decimal_places)
            if expected_count is None or len(precise_values) >= expected_count:
                return precise_values if expected_count is None else precise_values[:expected_count]
    return []


def _extract_molecular_orbital_payload_from_text(
    focus_content: str, *, reference_method: str | None = None
) -> dict[str, Any]:
    mo: dict[str, Any] = {}
    temp_alpha_orbitals: list[float] = []
    temp_alpha_occupancies: list[bool] = []
    temp_beta_orbitals: list[float] = []
    temp_beta_occupancies: list[bool] = []

    for line in focus_content.splitlines():
        stripped = line.strip()
        if stripped.startswith("The electronic state is "):
            mo["electronic_state"] = stripped.removeprefix("The electronic state is ").removesuffix(
                "."
            )
            continue
        if "eigenvalues --" not in stripped:
            continue

        if stripped.startswith("Alpha"):
            orbital_type = "Alpha"
            remainder = stripped.removeprefix("Alpha").lstrip()
        elif stripped.startswith("Beta"):
            orbital_type = "Beta"
            remainder = stripped.removeprefix("Beta").lstrip()
        else:
            continue

        if remainder.startswith("occ. eigenvalues --"):
            occ_stat = "occ."
            energies = remainder.removeprefix("occ. eigenvalues --")
        elif remainder.startswith("virt. eigenvalues --"):
            occ_stat = "virt."
            energies = remainder.removeprefix("virt. eigenvalues --")
        else:
            continue

        values = _parse_orbital_line_values(energies)
        if not values:
            # A shortened row would renumber all subsequent orbitals.
            return {}
        if orbital_type == "Alpha":
            temp_alpha_orbitals.extend(values)
            temp_alpha_occupancies.extend([occ_stat == "occ."] * len(values))
        else:
            temp_beta_orbitals.extend(values)
            temp_beta_occupancies.extend([occ_stat == "occ."] * len(values))

    if temp_alpha_orbitals:
        mo["alpha_energies"] = np.array(temp_alpha_orbitals) * atom_ureg.hartree
        mo["alpha_occupancies"] = temp_alpha_occupancies
    if temp_beta_orbitals:
        mo["beta_energies"] = np.array(temp_beta_orbitals) * atom_ureg.hartree
        mo["beta_occupancies"] = temp_beta_occupancies

    reference = (reference_method or "").upper()
    if (
        temp_alpha_orbitals
        and not temp_beta_orbitals
        and reference.startswith("R")
        and not reference.startswith("RO")
    ):
        shared = MolecularOrbitals.from_spatial_orbitals(
            mo["alpha_energies"],
            [2.0 * value for value in temp_alpha_occupancies],
            closed_shell=True,
        )
        mo.update(
            shared.model_dump(
                round_trip=True,
                exclude_computed_fields=True,
                exclude={"electronic_state", "alpha_symmetries", "beta_symmetries"},
            )
        )
    elif mo:
        mo["orbital_basis"] = "spin_resolved"
        mo["occupancy_origin"] = "observed"

    return mo


def _trim_molecular_orbital_symmetries(mo: dict[str, Any]) -> dict[str, Any]:
    alpha_energies = mo.get("alpha_energies")
    beta_energies = mo.get("beta_energies")
    alpha_symmetries = mo.get("alpha_symmetries")
    beta_symmetries = mo.get("beta_symmetries")

    if alpha_energies is not None and alpha_symmetries is not None:
        count = len(alpha_energies)
        if len(alpha_symmetries) > count:
            mo["alpha_symmetries"] = alpha_symmetries[-count:]
    if beta_energies is not None and beta_symmetries is not None:
        count = len(beta_energies)
        if len(beta_symmetries) > count:
            mo["beta_symmetries"] = beta_symmetries[-count:]
    return mo


def _parse_running_time(block: str) -> PlainQuantity | None:
    return extract_g16_timings(block, prefer_job_totals=False)["wall_time"]


def _temperature_and_pressure_from_block(block: str) -> dict[str, Any]:
    if matches := g16_log_patterns.TEMPEREATURE_PRESSURE.find_content_matches(block):
        matched = matches[0]
        result = {}
        for field, unit in (("temperature", atom_ureg.K), ("pressure", atom_ureg.atm)):
            if raw := matched.group(field):
                value = float(raw.replace("D", "E").replace("d", "e"))
                if np.isfinite(value):
                    result[field] = value * unit
        return result
    return {}


def _summarize_parse_context(text: str, *, limit: int = 240) -> str:
    normalized = " ".join(text.split())
    return normalized[:limit] + ("..." if len(normalized) > limit else "")
