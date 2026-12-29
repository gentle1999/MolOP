"""Energy conventions shared by the OUTCAR and vasprun.xml readers."""

from __future__ import annotations

from collections.abc import Iterable
from math import isfinite
from typing import Any
from unicodedata import normalize

from pint.facets.plain import PlainQuantity
from pydantic import Field

from molop.io.base_models.DataClasses import (
    Energies,
    EnergyObservation,
    QMModelChemistry,
    QMTaskRequest,
)
from molop.io.logic.qm.derivatives import finite_number
from molop.unit import atom_ureg


class VASPEnergyFields:
    fermi_energy: PlainQuantity | None = Field(default=None, description="Fermi energy in eV")
    free_energy: PlainQuantity | None = Field(default=None, description="Free energy TOTEN in eV")
    energy_without_entropy: PlainQuantity | None = Field(
        default=None, description="Energy without entropy in eV"
    )
    energy_sigma_zero: PlainQuantity | None = Field(
        default=None, description="Energy extrapolated to zero smearing in eV"
    )


_INTEGER_KEYS = {"IBRION", "NSW", "ISPIN", "ISIF", "NELM", "ISMEAR"}
_FLOAT_KEYS = {"ENCUT", "NELECT", "EDIFF", "EDIFFG", "SIGMA", "PSTRESS"}
VASP_PARAMETERS = (
    _INTEGER_KEYS | _FLOAT_KEYS | {"GGA", "METAGGA", "LHFCALC", "LNONCOLLINEAR", "LSORBIT"}
)
_ANGSTROM = {
    "a",
    "å",
    "ang",
    "angst",
    "angstrom",
    "angstroms",
    "angstroem",
    "ångström",
    "ångströms",
}
_NATIVE_UNITS = {
    "basis": _ANGSTROM,
    "positions": {
        "1",
        "fractional",
        "direct",
        "directlattice",
        "dimensionless",
        "unitless",
        "reduced",
    },
    "forces": {"ev/" + length for length in _ANGSTROM},
    "energy": {"ev", "electronvolt", "electronvolts"},
    "stress": {"kb", "kbar", "kilobar", "kilobars"},
}


def validate_vasp_unit(field: str, declaration: str) -> None:
    """A supplied unit must agree with the native unit assumed by the reader."""
    unit = "".join(normalize("NFC", declaration).lower().split()).strip(":")
    if not unit:
        return
    if (unit[0], unit[-1]) in {("(", ")"), ("[", "]")}:
        unit = unit[1:-1]
    if unit not in _NATIVE_UNITS[field]:
        raise ValueError(f"Unsupported VASP {field} unit {declaration!r}")


def vasp_options(
    entries: Iterable[tuple[str, str] | tuple[str, str, str | None]],
) -> dict[str, Any]:
    options: dict[str, Any] = {}
    for entry in entries:
        key, value = entry[:2]
        unit = entry[2] if len(entry) == 3 else None
        if key in _INTEGER_KEYS:
            digits = value[1:] if value.startswith(("+", "-")) else value
            if digits.isdecimal():
                options[key] = int(value)
            elif set(value) != {"*"}:
                raise ValueError(f"Invalid VASP {key} parameter {value!r}")
        elif key in _FLOAT_KEYS:
            if set(value) != {"*"}:
                options[key] = finite_number(value)
                if unit and key != "NELECT":
                    if key == "PSTRESS":
                        validate_vasp_unit("stress", unit)
                    elif key == "EDIFFG" and options[key] < 0:
                        validate_vasp_unit("forces", unit)
                    else:
                        validate_vasp_unit("energy", unit)
        elif key in VASP_PARAMETERS:
            options[key] = value
    return options


def vasp_setup(options: dict[str, Any], valence_electrons: float | None) -> dict[str, Any]:
    fields: dict[str, Any] = {"qm_software": "VASP"}
    if valence_electrons is not None and "NELECT" in options:
        charge = valence_electrons - options["NELECT"]
        if not isfinite(charge):
            raise ValueError("Non-finite VASP cell charge")
        if abs(charge - round(charge)) < 1e-6:
            fields["charge"] = round(charge)
        else:
            options["cell_charge"] = charge
    fields.update(
        model_chemistry=QMModelChemistry(basis_set="plane waves", options=options),
        task_requests=task_requests(options),
    )
    return fields


def task_requests(options: dict[str, Any]) -> list[QMTaskRequest]:
    ibrion = options.get("IBRION")
    if ibrion in (5, 6, 7, 8):
        task = "freq"
    elif ibrion == -1 or options.get("NSW") == 0:
        task = "sp"
    elif ibrion in (1, 2, 3, 44):
        task = "opt"
    elif ibrion == 0:
        task = "md"
    elif ibrion == 40:
        task = "irc"
    else:
        return []
    return [
        QMTaskRequest(
            task_type=task,
            derivative_order=2 if task == "freq" else 0 if task == "sp" else 1,
            transition_state=ibrion == 44,
            source_keywords=[key for key in ("IBRION", "NSW") if key in options],
        )
    ]


def vasp_energies(
    *,
    free: float | None,
    without_entropy: float | None,
    sigma_zero: float | None,
    evidence: bool,
    printed: dict[str, float | None] | None = None,
) -> dict[str, Any]:
    """Keep all printed totals and prefer E0 for the shared electronic energy."""
    fields: dict[str, Any] = {}
    observations = []
    preferred = None
    for field, label, value in (
        ("energy_sigma_zero", "energy(sigma->0)", sigma_zero),
        ("energy_without_entropy", "energy without entropy", without_entropy),
        ("free_energy", "free energy TOTEN", free),
    ):
        if value is None:
            continue
        if not isfinite(value):
            raise ValueError(f"Non-finite VASP {label}")
        fields[field] = value * atom_ureg.eV
        if preferred is None:
            preferred = fields[field]
        observed = printed[field] if printed is not None else value
        if evidence and observed is not None:
            observations.append(
                EnergyObservation(
                    method="VASP",
                    source_label=label,
                    value=observed * atom_ureg.eV,
                    quantity_semantics="total_energy",
                )
            )
    if fields:
        fields["energies"] = Energies(electronic_energy=preferred, observations=observations)
    return fields
