"""The atom-labelled PRINT_ORBITALS tables (Q-Chem manual §4.3.2)."""

from __future__ import annotations

import numpy as np

from molop.io.base_models.data_classes.wavefunction import OrbitalSpin
from molop.io.base_models.DataClasses import GaussianBasis, MolecularOrbitals, Wavefunction
from molop.io.logic.qchem.output.frame_parsers._sections import QChemSections
from molop.io.logic.wavefunction.parsers._basis import BasisBuilder
from molop.io.logic.wavefunction.parsers._common import atomic_number, number
from molop.io.logic.wavefunction.parsers._tables import OrbitalBlocks, index_row, numeric_tail


def _basis(lines: list[str], atoms: list[int], blocks: OrbitalBlocks) -> GaussianBasis | None:
    """Require a complete per-center general basis and a verified angular order."""
    if not lines:
        return None
    iterator = iter(lines[1:])
    builder = BasisBuilder(high_l_order="lexicographic")
    try:
        if (
            next(line for line in iterator if line and not line.startswith("---")).lower()
            != "$basis"
        ):
            return None
        for center, atom in enumerate(atoms):
            symbol, index = next(iterator).split()
            if atomic_number(symbol) != atom or int(index) not in (0, center + 1):
                return None
            for line in iterator:
                if line == "****":
                    break
                shell, count, scale = line.lower().split()
                # Labels like "d 1" don't establish a spherical phase or order.
                if shell not in ("s", "p", "sp"):
                    return None
                rows = [[number(x) for x in next(iterator).split()] for _ in range(int(count))]
                builder.add(center, shell, rows, scale=number(scale))
        if next(iterator).lower() != "$end" or len(builder.functions) != len(blocks.labels):
            return None
        labels = {(0, 0, 0): "s", (1, 0, 0): "px", (0, 1, 0): "py", (0, 0, 1): "pz"}
        for function, label in zip(builder.functions, blocks.labels, strict=True):
            if (
                function.cartesian_powers is None
                or labels[function.cartesian_powers] != label.lower()
            ):
                return None
        return builder.build()
    except (ValueError, StopIteration):
        return None


def _read_channel(
    lines: list[str],
    centers: dict[int, list[int]],
    width: int,
    spin: OrbitalSpin,
    orbitals: MolecularOrbitals,
    blocks: OrbitalBlocks,
) -> None:
    channel = "beta" if spin == "beta" else "alpha"
    levels = getattr(orbitals, channel + "_energies").m_as("hartree")
    symmetries = getattr(orbitals, channel + "_symmetries")
    occupations = (
        orbitals.total_occupancies
        if spin == "alpha_beta"
        else getattr(orbitals, channel + "_occupancies")
    )
    offset = 0
    start = 1
    while start < len(lines) and (indices := index_row(lines[start])):
        end = offset + len(indices)
        if indices[0] != offset + 1 or end > len(levels) or start + 2 + width > len(lines):
            raise ValueError("Incomplete Q-Chem orbital block")
        label, printed = numeric_tail(lines[start + 1], len(indices), 10)
        energies = levels[offset:end]
        if label.lower() != "eigenvalues:" or not np.allclose(
            energies, printed, atol=5.1e-4, rtol=0
        ):
            raise ValueError("Q-Chem orbital indices and energies disagree")
        rows, atom_indices, labels = [], [], []
        for i, row in enumerate(lines[start + 2 : start + 2 + width], 1):
            prefix, values = numeric_tail(row, len(indices), 10)
            tokens = prefix.split()
            if len(tokens) < 3 or tokens[0] != str(i):
                raise ValueError("Invalid Q-Chem AO row")
            # Q-Chem numbers each element separately, e.g. H 2 means
            # the second hydrogen, even in a non-contiguous group of atoms.
            symbol = tokens[1].rstrip("0123456789")
            choices = centers.get(atomic_number(symbol), [])
            ordinal = tokens[1][len(symbol) :]
            if not ordinal and tokens[2].isdecimal():
                ordinal = tokens.pop(2)
            if len(choices) != 1 and not ordinal:
                raise ValueError("Ambiguous Q-Chem atom label")
            position = int(ordinal or "1") - 1
            if not 0 <= position < len(choices) or len(tokens) < 3:
                raise ValueError("Unknown Q-Chem center")
            rows.append(values)
            atom_indices.append(choices[position])
            labels.append(" ".join(tokens[2:]))
        blocks.add(
            indices,
            spin,
            energies.tolist(),
            [float(value) for value in occupations[offset:end] if value is not None],
            atom_indices,
            labels,
            rows,
            symmetries[offset:end],
        )
        offset = end
        start += width + 2
    if not offset or any(occupations[offset:]):
        raise ValueError("Missing occupied Q-Chem orbitals")


def printed_orbitals(
    sections: QChemSections, atoms: list[int], orbitals: MolecularOrbitals, width: int
) -> Wavefunction | None:
    """PRINT_ORBITALS can print fewer virtual MOs than the energy table."""
    suffix = "MOLECULAR ORBITAL COEFFICIENTS"
    tables = {lines[0].removesuffix(suffix).strip(): lines for lines in sections.tables("printed")}
    if not tables or width <= 0:
        return None
    by_element: dict[int, list[int]] = {}
    for index, atom in enumerate(atoms):
        by_element.setdefault(atom, []).append(index)
    blocks = OrbitalBlocks()
    channels: dict[str, OrbitalSpin]
    if orbitals.orbital_basis == "spin_resolved":
        channels = {"ALPHA": "alpha", "BETA": "beta"}
    elif orbitals.orbital_basis == "shared_spatial":
        channels = {"RESTRICTED (RHF)": "alpha_beta"}
    else:
        return None
    try:
        for name, spin in channels.items():
            if name not in tables:
                return None
            _read_channel(tables[name], by_element, width, spin, orbitals, blocks)
        return blocks.wavefunction(
            "qchemout", atoms, _basis(sections.last_table("basis"), atoms, blocks), {}, None
        )
    except ValueError:
        # Keep valid energy levels even if one labelled coefficient block is truncated.
        return None
