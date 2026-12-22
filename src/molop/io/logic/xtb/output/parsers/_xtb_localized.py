"""xTB localized orbitals and the distinct xTB-IFF center export."""

from __future__ import annotations

from typing import Any

import numpy as np

from molop.io.logic.xtb.output.frame_models.XTBOutputFileFrame import (
    XTBLMOInfo,
    XTBLocalizedOrbital,
)
from molop.io.logic.xtb.output.parsers._xtb_derivatives import number
from molop.io.logic.xtb.output.parsers._xtb_electronic import extract_charges
from molop.io.logic.xtb.output.parsers._xtb_output_extractors import extract_xtb_coords
from molop.structure.utils import ATOMIC_NUMBERS
from molop.unit import atom_ureg


def extract_localized_orbitals(text: str) -> list[XTBLocalizedOrbital]:
    """Read Fii, ncent and the printed contributions, including shifted LP centers."""
    _, header, tail = text.rpartition("LMO Fii/eV")
    if not header:
        return []
    orbitals: list[XTBLocalizedOrbital] = []
    for line in tail.splitlines()[1:]:
        tokens = line.replace(":", " ").split()
        if not tokens or not tokens[0].isdecimal():
            break
        if (
            int(tokens[0]) != len(orbitals) + 1
            or len(tokens) < 10
            or (len(tokens) - 7) % 3
            or tokens[1] not in {"sigma", "LP", "pi", "delpi"}
        ):
            return []
        contributions = {}
        try:
            for start in range(7, len(tokens), 3):
                index, element, value = tokens[start : start + 3]
                atom = int(index) - 1
                if atom < 0 or atom in contributions or element.capitalize() not in ATOMIC_NUMBERS:
                    return []
                contributions[atom] = number(value)
            orbitals.append(
                XTBLocalizedOrbital.model_validate(
                    {
                        "index": len(orbitals),
                        "kind": tokens[1],
                        "fock_diagonal": number(tokens[2]) * atom_ureg.electron_volt,
                        "ncent": number(tokens[3]),
                        "center": np.asarray([number(v) for v in tokens[4:7]]) * atom_ureg.bohr,
                        "contributions": contributions,
                    }
                )
            )
        except ValueError:
            # Asterisks can replace overflowing F7.2 columns in stdout.
            return []
    return orbitals


def extract_lmo_info(text: str, *, structure_only: bool) -> dict[str, Any]:
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    if not lines or not lines[0].isdecimal() or not 0 < (n := int(lines[0])) < len(lines):
        raise ValueError("Invalid xtblmoinfo atom count")
    atoms, coords, charges = [], [], []
    for line in lines[1 : n + 1]:
        z, x, y, z_coord, q = line.split()
        if not z.isdecimal() or int(z) not in ATOMIC_NUMBERS.values() or not int(z):
            raise ValueError(f"Invalid xtblmoinfo atom: {z}")
        atoms.append(int(z))
        coords.append([number(v) for v in (x, y, z_coord)])
        charges.append(number(q))
    fields: dict[str, Any] = {
        "atoms": atoms,
        "coords": (np.asarray(coords) * atom_ureg.bohr).to("angstrom"),
    }
    if structure_only:
        return fields
    fields.update(extract_charges(charges, "xtblmoinfo"))
    if len(lines) <= n + 1:
        raise ValueError("Missing xtblmoinfo center count")
    count, dipole, virtual, occupied, electronic = lines[n + 1].split()
    if not count.isdecimal() or (k := int(count)) + n + 2 > len(lines):
        raise ValueError("Invalid xtblmoinfo center count")
    types, centers = [], []
    for line in lines[n + 2 : n + 2 + k]:
        code, x, y, z_coord = line.split()
        if not code.isdecimal() or int(code) < 1:
            raise ValueError("Invalid xtblmoinfo center type")
        types.append(int(code))
        centers.append([number(v) for v in (x, y, z_coord)])
    populations = [number(v) for line in lines[n + 2 + k :] for v in line.split()]
    if len(populations) != 2 * n:
        raise ValueError("Incomplete xtblmoinfo frontier populations")
    # The frontier quantities can be averages over several near-degenerate
    # levels. The final scalar is the electronic contribution, not E(total).
    occ, virt = number(occupied), number(virtual)
    fields["lmo_info"] = XTBLMOInfo(
        centers=np.asarray(centers).reshape(-1, 3) * atom_ureg.bohr,
        type_codes=types,
        dipole_norm=number(dipole) * atom_ureg.elementary_charge * atom_ureg.bohr,
        electronic_energy=number(electronic) * atom_ureg.hartree,
        occupied_energy=occ * atom_ureg.hartree if occ != -999.99999999 else None,
        virtual_energy=virt * atom_ureg.hartree if virt != 1000 else None,
        occupied_populations=np.asarray(populations[:n]) if occ != -999.99999999 else None,
        virtual_populations=np.asarray(populations[n:]) if virt != 1000 else None,
    )
    return fields


def extract_lmo_centers(
    text: str, *, atom_count: int | None, structure_only: bool
) -> dict[str, Any]:
    atoms, coords, _, _ = extract_xtb_coords("final structure:\n" + text)
    if not atoms or coords is None:
        raise ValueError("Missing lmocent.coord geometry")
    n = atom_count or len(atoms)
    # xTB writes the real geometry followed by center markers with Z=2.
    # A known atom count disambiguates any trailing real helium atoms.
    if atom_count is None:
        while n and atoms[n - 1] == 2:
            n -= 1
    if not 0 < n < len(atoms) or any(z != 2 for z in atoms[n:]):
        raise ValueError("Cannot separate atoms from lmocent.coord centers")
    fields: dict[str, Any] = {"atoms": atoms[:n], "coords": coords[:n]}
    if not structure_only:
        fields["lmo_info"] = XTBLMOInfo(centers=coords[n:].to("bohr"))
    return fields
