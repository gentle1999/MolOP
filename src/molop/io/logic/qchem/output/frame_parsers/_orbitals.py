"""Ground-state Q-Chem orbital tables and optional high-print SCF matrices."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np

from molop.io.base_models.data_classes.wavefunction import OrbitalSpin
from molop.io.base_models.DataClasses import MolecularOrbitals, Wavefunction
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.qchem.output._shared import ELECTRONS, number
from molop.io.logic.qchem.output.frame_parsers._geometry import blocked_matrix
from molop.io.logic.qchem.output.frame_parsers._printed_orbitals import printed_orbitals
from molop.io.logic.qchem.output.frame_parsers._sections import QChemSections
from molop.io.logic.wavefunction.parsers._tables import attach_wavefunction
from molop.unit import atom_ureg


_BASIS = MolOPPattern(content_pattern=r"There are\s+\d+ shells and\s+(?P<n>\d+) basis functions")


@dataclass
class _Channel:
    levels: list[float] = field(default_factory=list)
    occupied: list[float] = field(default_factory=list)
    symmetries: list[str | None] = field(default_factory=list)


def _channel(lines: list[str]) -> _Channel:
    channel = _Channel()
    occupation = None
    for index in range(1, len(lines)):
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


def _levels(sections: QChemSections, spin: str | None) -> MolecularOrbitals | None:
    alpha, beta = _Channel(), _Channel()
    for lines in sections.tables("levels"):
        line = lines[0]
        if line.startswith("Alpha MOs"):
            alpha, beta = _channel(lines), _Channel()
            if "Unrestricted" in line:
                spin = "U"
            elif "Restricted" in line:
                spin = spin or "R"
        elif line.startswith("Beta MOs"):
            beta = _channel(lines)
    if not alpha.levels:
        return None
    shared = spin in {"R", "RO"}
    if shared and not beta.levels:
        # With symmetry disabled, restricted output only prints the alpha table.
        if counts := ELECTRONS.search(sections.text):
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
    sections: QChemSections,
    atoms: list[int],
    orbitals: MolecularOrbitals,
    width: int,
) -> Wavefunction | None:
    if width != len(orbitals) or orbitals.orbital_basis == "unknown":
        return None
    resolved = orbitals.orbital_basis == "spin_resolved"
    channels = ("Alpha", "Beta") if resolved else ("Alpha",)
    tables = {lines[0]: lines for lines in sections.tables("matrix")}
    spins: list[OrbitalSpin] = []
    blocks, energies, occupations = [], [], []
    densities = {}
    for channel in channels:
        lines = tables.get(f"Final {channel} MO Coefficients")
        if lines is None or (block := blocked_matrix(lines, 1, width, width)) is None:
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
        if eigenvalues := tables.get(f"Final {channel} MO Eigenvalues"):
            detailed = blocked_matrix(eigenvalues, 1, 1, width)
            if detailed is not None and np.allclose(detailed[0], levels, atol=5.1e-4, rtol=0):
                levels = detailed[0]
        energies.extend(levels)
        label = f"Final {channel} Density Matrix"
        if (matrix := tables.get(label)) and (
            density := blocked_matrix(matrix, 1, width, width)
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
        source_indices=list(range(1, width + 1)) * len(channels),
        density_matrices=densities,
        energies=np.asarray(energies) * atom_ureg.hartree if np.isfinite(energies).all() else None,
        occupations=np.asarray(occupations),
        occupancy_origin="observed",
    )


def _same_ao_order(full: Wavefunction, printed: Wavefunction) -> bool:
    """Verify the AO columns without assuming a common MO phase or tie order."""
    if (
        full.spin_resolved != printed.spin_resolved
        or full.energies is None
        or printed.energies is None
    ):
        return False
    indices = np.array(
        [
            i - 1 + (full.n_functions if spin == "beta" else 0)
            for i, spin in zip(printed.source_indices, printed.spins, strict=True)
        ]
    )
    if np.max(indices) >= full.n_orbitals:
        return False
    detailed = full.coefficients[indices]
    rounded = printed.coefficients
    # Most rows agree in place. Symmetry analysis can interchange nearly
    # degenerate MOs or reverse a whole column of the original printout.
    same = np.max(abs(detailed - rounded), axis=1) <= 5.1e-6
    if same.all():
        return True
    energies = full.energies.m_as("hartree")[indices]
    levels = printed.energies.m_as("hartree")
    unused = set(np.flatnonzero(~same).tolist())
    for i in tuple(unused):
        for j in unused:
            if printed.spins[i] != printed.spins[j] or abs(levels[i] - energies[j]) > 5.1e-4:
                continue
            if (
                np.max(abs(detailed[j] - rounded[i])) <= 5.1e-6
                or np.max(abs(detailed[j] + rounded[i])) <= 5.1e-6
            ):
                unused.remove(j)
                break
        else:
            return False
    return True


def orbital_fields(sections: QChemSections, atoms: list[int], spin: str | None) -> dict[str, Any]:
    orbitals = _levels(sections, spin)
    if orbitals is None:
        return {}
    fields: dict[str, Any] = {"molecular_orbitals": orbitals}
    if "matrix" not in sections.spans and "printed" not in sections.spans:
        return fields
    if not (basis := _BASIS.search(sections.text)):
        return fields
    width = int(basis.group("n"))
    full = _matrices(sections, atoms, orbitals, width)
    printed = printed_orbitals(sections, atoms, orbitals, width)
    if full is not None and printed is not None and _same_ao_order(full, printed):
        full.ao_center_indices = printed.ao_center_indices
        full.ao_labels = printed.ao_labels
        full.basis = printed.basis
    attach_wavefunction(fields, full if full is not None else printed)
    return fields
