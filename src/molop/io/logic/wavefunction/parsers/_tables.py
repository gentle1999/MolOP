"""Shared handling of AO-indexed tables printed in blocks of MO columns."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Literal

import numpy as np

from molop.io.base_models.data_classes.wavefunction import OrbitalSpin
from molop.io.base_models.DataClasses import GaussianBasis, MolecularOrbitals, Wavefunction
from molop.io.logic.wavefunction.parsers._common import number
from molop.unit import atom_ureg


def numeric_tail(line: str, count: int, field_width: int) -> tuple[str, list[float]]:
    """Separate a row label from decimal fields, including touching negatives."""
    line = line.rstrip()
    tokens = line.rsplit(None, count)
    if len(tokens) >= count:
        try:
            return " ".join(tokens[:-count]), [number(token) for token in tokens[-count:]]
        except ValueError:
            pass
    start = len(line) - count * field_width
    if start < 0:
        raise ValueError("Incomplete numeric row")
    return line[:start].strip(), [
        number(line[i : i + field_width]) for i in range(start, len(line), field_width)
    ]


def index_row(line: str) -> list[int]:
    tokens = line.split()
    if tokens and all(token.isdecimal() for token in tokens):
        values = [int(token) for token in tokens]
        if values[-1] - values[0] == len(values) - 1 and all(
            n == values[0] + i for i, n in enumerate(values)
        ):
            return values
    return []


@dataclass
class OrbitalBlocks:
    """Accumulate complete column blocks without padding unprinted orbitals."""

    indices: list[int] = field(default_factory=list)
    energies: list[float] = field(default_factory=list)
    occupations: list[float] = field(default_factory=list)
    spins: list[OrbitalSpin] = field(default_factory=list)
    symmetries: list[str | None] = field(default_factory=list)
    labels: list[str] = field(default_factory=list)
    centers: list[int] = field(default_factory=list)
    blocks: list[np.ndarray] = field(default_factory=list)
    natural: bool = False

    def add(
        self,
        indices: list[int],
        spin: OrbitalSpin,
        energies: list[float],
        occupations: list[float],
        centers: list[int],
        labels: list[str],
        rows: list[list[float]],
        symmetries: list[str | None] | None = None,
    ) -> None:
        if not rows or len(rows) != len(labels) or len(centers) != len(rows):
            raise ValueError("Missing AO rows")
        if len(occupations) != len(indices) or len(energies) != (
            0 if self.natural else len(indices)
        ):
            raise ValueError("Orbital metadata differ from the printed column count")
        if self.blocks and (labels != self.labels or centers != self.centers):
            raise ValueError("AO order differs between MO blocks")
        if self.indices and spin == self.spins[-1] and indices[0] <= self.indices[-1]:
            raise ValueError("MO blocks overlap")
        matrix = np.asarray(rows, dtype=float).T
        if matrix.shape[0] != len(indices):
            raise ValueError("MO block size differs from the printed orbital count")
        self.centers, self.labels = centers, labels
        self.blocks.append(matrix)
        self.indices.extend(indices)
        self.energies.extend(energies)
        self.occupations.extend(occupations)
        self.spins.extend(spin for _ in indices)
        self.symmetries.extend(symmetries or [None] * len(indices))

    def wavefunction(
        self,
        source: str,
        atoms: list[int],
        basis: GaussianBasis | None,
        densities: dict[str, np.ndarray],
        overlap: np.ndarray | None,
        orientation: Literal["source", "standard", "input", "unknown"] = "source",
    ) -> Wavefunction | None:
        width = len(self.labels)
        if not width and densities:
            width = len(next(iter(densities.values())))
        if not width and overlap is not None:
            width = len(overlap)
        if not width and basis is not None:
            width = basis.n_functions
        if not width or not atoms:
            return None
        if basis is not None and (
            basis.n_functions != width
            or any(f.center_index >= len(atoms) for f in basis.functions)
            or any(
                basis.functions[i].center_index != center for i, center in enumerate(self.centers)
            )
        ):
            # A general basis listing can be incomplete even when the full
            # coefficient table is present. Preserve the printed AO labels.
            basis = None
        if not (basis or self.blocks or densities or overlap is not None):
            return None
        return Wavefunction(
            source_format=source,
            orbital_kind="natural" if self.natural else "molecular" if self.blocks else "unknown",
            nuclear_charges=np.asarray(atoms, dtype=float),
            basis=basis,
            ao_labels=self.labels,
            ao_center_indices=self.centers,
            coefficients=np.vstack(self.blocks) if self.blocks else np.empty((0, width)),
            source_indices=self.indices,
            spins=self.spins,
            symmetries=self.symmetries,
            energies=np.asarray(self.energies) * atom_ureg.hartree if self.energies else None,
            occupations=np.asarray(self.occupations) if self.occupations else None,
            spin_resolved="alpha" in self.spins or "beta" in self.spins,
            spin_assignment="reported" if self.spins else "unknown",
            occupancy_origin="observed" if self.occupations else "unknown",
            orientation=orientation,
            density_matrices=densities,
            overlap_matrix=overlap,
        )


def attach_wavefunction(fields: dict[str, Any], wf: Wavefunction | None) -> None:
    if wf is None:
        return
    fields["wavefunction"] = wf
    if not wf.n_orbitals or wf.orbital_kind == "natural":
        return
    orbitals = fields.get("molecular_orbitals")
    if orbitals is None:
        fields["molecular_orbitals"] = wf.to_molecular_orbitals()
    elif not wf.spin_resolved:
        # Pop=Regular may start at an arbitrary occupied orbital. Keep the
        # existing compact MO indices separate from the printed subset.
        data = (
            orbitals.model_dump(round_trip=True)
            if isinstance(orbitals, MolecularOrbitals)
            else orbitals
        )
        size = len(data.get("alpha_energies", ()))
        offset = 1 if wf.source_format in {"g16log", "qchemout", "psi4out"} else 0
        positions = [index - offset for index in wf.source_indices]
        if positions and min(positions) >= 0 and max(positions) < size:
            coefficients: list[np.ndarray | None] = [None] * size
            for index, row in zip(positions, wf.coefficients, strict=True):
                coefficients[index] = row
            if isinstance(orbitals, MolecularOrbitals):
                orbitals.coefficients = coefficients
            else:
                orbitals["coefficients"] = coefficients
