"""Ground-state Q-Chem orbital tables and optional high-print SCF matrices."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np

from molop.io.base_models.data_classes.wavefunction import OrbitalSpin
from molop.io.base_models.DataClasses import MolecularOrbitals, Wavefunction
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.qchem.output._shared import number
from molop.io.logic.qchem.output.frame_parsers._geometry import blocked_matrix
from molop.unit import atom_ureg


_BASIS = MolOPPattern(content_pattern=r"There are\s+\d+ shells and\s+(?P<n>\d+) basis functions")
_ELECTRONS = MolOPPattern(
    content_pattern=r"There are\s+(?P<a>\d+) alpha and\s+(?P<b>\d+) beta electrons"
)


@dataclass
class _Channel:
    levels: list[float] = field(default_factory=list)
    occupied: list[float] = field(default_factory=list)
    symmetries: list[str | None] = field(default_factory=list)


def _channel(lines: list[str], start: int) -> _Channel:
    channel = _Channel()
    occupation = None
    for index in range(start, len(lines)):
        line = lines[index]
        if line == "-- Occupied --":
            occupation = 1.0
        elif line == "-- Virtual --":
            occupation = 0.0
        elif not line or line.startswith("---") or occupation is None:
            break
        else:
            tokens = line.split()
            if (
                len(tokens) % 2 == 0
                and all(token.isdecimal() for token in tokens[::2])
                and all(token[0].isalpha() for token in tokens[1::2])
            ):
                channel.symmetries.extend(tokens[1::2])
                continue
            try:
                values = [number(token) if "*" not in token else np.nan for token in tokens]
            except ValueError:
                break
            channel.levels.extend(values)
            channel.occupied.extend([occupation] * len(values))
    if len(channel.symmetries) != len(channel.levels):
        channel.symmetries.clear()
    return channel


def _levels(lines: list[str], spin: str | None, text: str) -> MolecularOrbitals | None:
    alpha, beta = _Channel(), _Channel()
    for index, line in enumerate(lines):
        if line.startswith("Alpha MOs"):
            alpha, beta = _channel(lines, index + 1), _Channel()
            if "Unrestricted" in line:
                spin = "U"
            elif "Restricted" in line:
                spin = spin or "R"
        elif line.startswith("Beta MOs"):
            beta = _channel(lines, index + 1)
    if not alpha.levels:
        return None
    shared = spin in {"R", "RO"}
    if shared and not beta.levels:
        # With symmetry disabled, restricted output only prints the alpha table.
        if counts := _ELECTRONS.search(text):
            n_beta = int(counts.group("b"))
            beta = _Channel(
                alpha.levels,
                [float(i < n_beta) for i in range(len(alpha.levels))],
                alpha.symmetries,
            )
        elif spin == "R":
            beta = alpha
    if shared and alpha.levels != beta.levels:
        shared = False
    return MolecularOrbitals(
        orbital_basis="shared_spatial"
        if shared
        else "spin_resolved"
        if beta.levels or spin == "U"
        else "unknown",
        alpha_energies=np.asarray(alpha.levels) * atom_ureg.hartree,
        beta_energies=np.asarray(beta.levels) * atom_ureg.hartree,
        alpha_occupancies=list(alpha.occupied),
        beta_occupancies=list(beta.occupied),
        total_occupancies=[a + b for a, b in zip(alpha.occupied, beta.occupied, strict=True)]
        if shared
        else [],
        alpha_symmetries=alpha.symmetries,
        beta_symmetries=beta.symmetries,
    )


def _matrices(
    lines: list[str],
    atoms: list[int],
    orbitals: MolecularOrbitals,
    width: int,
) -> Wavefunction | None:
    if width != len(orbitals) or orbitals.orbital_basis == "unknown":
        return None
    resolved = orbitals.orbital_basis == "spin_resolved"
    channels = ("Alpha", "Beta") if resolved else ("Alpha",)
    locations = {line: i + 1 for i, line in enumerate(lines) if line.startswith("Final ")}
    spins: list[OrbitalSpin] = []
    blocks, energies, occupations = [], [], []
    densities = {}
    for channel in channels:
        start = locations.get(f"Final {channel} MO Coefficients")
        if start is None or (block := blocked_matrix(lines, start, width, width)) is None:
            return None
        # Q-Chem prints AO rows with MOs across columns. MolOP stores one MO per row.
        blocks.append(block.T)
        spin: OrbitalSpin = "alpha" if channel == "Alpha" else "beta"
        if not resolved:
            spin = "alpha_beta"
        spins.extend(spin for _ in range(width))
        occ = (
            getattr(orbitals, channel.lower() + "_occupancies")
            if resolved
            else orbitals.total_occupancies
        )
        if not occ or any(item is None for item in occ):
            return None
        occupations.extend(occ)
        levels = getattr(orbitals, channel.lower() + "_energies").m_as("hartree")
        if start := locations.get(f"Final {channel} MO Eigenvalues"):
            detailed = blocked_matrix(lines, start, 1, width)
            if detailed is not None and np.allclose(detailed[0], levels, atol=5.1e-4, rtol=0):
                levels = detailed[0]
        energies.extend(levels)
        label = f"Final {channel} Density Matrix"
        if (start := locations.get(label)) and (
            density := blocked_matrix(lines, start, width, width)
        ) is not None:
            densities[label] = density
    return Wavefunction(
        source_format="qchemout",
        nuclear_charges=np.asarray(atoms, float),
        orbital_kind="molecular",
        spin_assignment="reported",
        spin_resolved=resolved,
        coefficients=np.vstack(blocks),
        spins=spins,
        density_matrices=densities,
        energies=np.asarray(energies) * atom_ureg.hartree if np.isfinite(energies).all() else None,
        occupations=np.asarray(occupations),
        occupancy_origin="observed",
    )


def orbital_fields(
    text: str, lines: list[str], atoms: list[int], spin: str | None
) -> dict[str, Any]:
    orbitals = _levels(lines, spin, text)
    if orbitals is None:
        return {}
    fields: dict[str, Any] = {"molecular_orbitals": orbitals}
    if (
        "Final Alpha MO Coefficients" in text
        and (basis := _BASIS.search(text))
        and (wavefunction := _matrices(lines, atoms, orbitals, int(basis.group("n"))))
    ):
        fields["wavefunction"] = wavefunction
        if not wavefunction.spin_resolved:
            orbitals.coefficients = list(wavefunction.coefficients)
    return fields
