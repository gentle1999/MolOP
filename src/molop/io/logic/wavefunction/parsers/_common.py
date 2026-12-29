"""Shared input conventions for Gaussian wavefunction readers."""

from __future__ import annotations

from collections.abc import Set
from math import isfinite
from typing import Any

import numpy as np

from molop.io.base_models.DataClasses import Wavefunction
from molop.structure.utils import ATOMIC_NUMBERS


EXPORT_TITLE = "MolOP wavefunction"


def export_flags(title: str, prefix: str = EXPORT_TITLE) -> set[str]:
    """Recognize only MolOP's own markers for unavailable numeric fields."""
    prefix = prefix.lower() + " "
    title = title.strip().lower()
    return set(title[len(prefix) :].split()) if title.startswith(prefix) else set()


def export_state(flags: Set[str]) -> dict[str, int]:
    """Read the state from a MolOP title even when the orbital table is skipped."""
    state: dict[str, int] = {}
    for flag in flags:
        key, separator, value = flag.partition("=")
        if separator and key in {"q", "mult"}:
            field = "charge" if key == "q" else "multiplicity"
            if field in state:
                raise ValueError(f"Conflicting wavefunction title values for {field}")
            state[field] = integer(value)
    return state


def integer(text: str) -> int:
    if "_" in text or not text.isascii():
        raise ValueError(f"Invalid wavefunction integer {text!r}")
    return int(text)


def number(text: str) -> float:
    if "_" in text or not text.isascii():
        raise ValueError(f"Invalid wavefunction value {text!r}")
    value = float(text.replace("D", "E").replace("d", "e"))
    if not isfinite(value):
        raise ValueError(f"Non-finite wavefunction value {text!r}")
    return value


def atomic_number(label: str) -> int:
    # Some writers append the center index directly to the element symbol.
    symbol = label.rstrip("0123456789").capitalize()
    if symbol not in ATOMIC_NUMBERS:
        raise ValueError(f"Unknown wavefunction center {label!r}")
    return ATOMIC_NUMBERS[symbol]


def powers(component: str) -> tuple[int, int, int]:
    return component.count("x"), component.count("y"), component.count("z")


def check_occupations(wavefunction: Wavefunction) -> None:
    """Validate occupations independently of the optional energy column."""
    values = wavefunction.occupations
    if values is None or not len(values):
        return
    # An explicit shared orbital is the only spin-resolved row allowed
    # more than one electron. Compare labels in logical order even on
    # negatively strided views, without building a full label or limit array.
    largest = values.max()
    if (
        values.min() < 0
        or largest > 2
        or (
            wavefunction.spin_resolved
            and largest > 1
            and any(
                value > 1 and spin != "alpha_beta"
                for value, spin in zip(values, wavefunction.spins, strict=True)
            )
        )
    ):
        raise ValueError("Invalid wavefunction orbital occupation")


def orbital_fields(
    wavefunction: Wavefunction, *, effective_charges: bool, flags: Set[str] = frozenset()
) -> dict[str, Any]:
    if "no-spin" in flags:
        wavefunction.spins = ["unknown"] * wavefunction.n_orbitals
        wavefunction.spin_resolved = False
        wavefunction.spin_assignment = "unknown"
    check_occupations(wavefunction)
    fields: dict[str, Any] = {"wavefunction": wavefunction}
    # A spin-resolved table without channel assignments cannot be mapped to
    # shared spatial levels. Keep its energies solely on the original MO rows.
    if not {"no-spin", "unassigned"}.issubset(flags):
        orbitals = wavefunction.to_molecular_orbitals()
        if orbitals is not None:
            fields["molecular_orbitals"] = orbitals
    if wavefunction.occupations is not None:
        if effective_charges:
            charge = float(wavefunction.nuclear_charges.sum() - wavefunction.occupations.sum())
            if abs(charge - round(charge)) < 1e-5:
                fields["charge"] = round(charge)
        if wavefunction.spin_resolved:
            spins = np.asarray(wavefunction.spins)
            alpha = wavefunction.occupations[spins == "alpha"].sum()
            beta = wavefunction.occupations[spins == "beta"].sum()
            unpaired = abs(float(alpha - beta))
            if abs(unpaired - round(unpaired)) < 1e-5:
                fields["multiplicity"] = round(unpaired) + 1
    fields.update(export_state(flags))
    return fields
