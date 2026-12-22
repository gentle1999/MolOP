"""Shared input conventions for Gaussian wavefunction readers."""

from __future__ import annotations

from math import isfinite
from typing import Any

import numpy as np

from molop.io.base_models.DataClasses import Wavefunction
from molop.structure.utils import ATOMIC_NUMBERS


def number(text: str) -> float:
    if "_" in text:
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


def orbital_fields(wavefunction: Wavefunction, *, effective_charges: bool) -> dict[str, Any]:
    fields: dict[str, Any] = {"wavefunction": wavefunction}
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
    return fields
