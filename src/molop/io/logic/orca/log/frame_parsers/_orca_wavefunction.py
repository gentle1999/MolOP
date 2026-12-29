"""ORCA NewGTO listings and Cartesian AO tables in printed order."""

from __future__ import annotations

from collections.abc import Iterator, Mapping
from io import StringIO
from typing import Any

import numpy as np

from molop.io.base_models.data_classes.wavefunction import OrbitalSpin
from molop.io.base_models.DataClasses import GaussianBasis, MolecularOrbitals, Wavefunction
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.orca._ao import orca_ao
from molop.io.logic.orca._basis_conventions import ORCA_SPHERICAL_PHASE
from molop.io.logic.wavefunction.parsers._basis import ANGULAR, BasisBuilder
from molop.io.logic.wavefunction.parsers._common import atomic_number, number
from molop.io.logic.wavefunction.parsers._tables import (
    OrbitalBlocks,
    attach_wavefunction,
    index_row,
    numeric_tail,
)


_BASIS = "BASIS SET IN INPUT FORMAT"
_SCF_WIDTH = MolOPPattern(
    content_pattern=r"(?i)(?<=^[ \t]*)Basis Dimension\s+Dim\s+\.{3,}\s+(?P<count>\d+)"
)
_WIDTH = MolOPPattern(
    content_pattern=r"(?i)(?<=^[ \t]*)Number of basis functions\s+\.{3,}\s+(?P<count>\d+)"
)
_MO = "MOLECULAR ORBITALS"
_Templates = dict[int, list[tuple[str, list[list[float]]]]]


def _templates(lines: Iterator[str]) -> _Templates | None:
    templates: _Templates = {}
    try:
        for line in lines:
            tokens = line.split()
            if templates and (
                line.strip().startswith("---") or "Number of basis functions" in line
            ):
                break
            if not tokens or tokens[0].lower() != "newgto":
                continue
            element = atomic_number(tokens[1])
            if element in templates:
                return None
            templates[element] = []
            for shell_line in lines:
                header = shell_line.lower().split()
                if not header:
                    continue
                if header[0].rstrip(";") == "end":
                    break
                if header[0] not in (*ANGULAR, "sp"):
                    return None
                primitives = []
                for i in range(int(header[1])):
                    row = next(lines).split()
                    if int(row[0]) != i + 1:
                        return None
                    primitives.append([number(v) for v in row[1:]])
                templates[element].append((header[0], primitives))
            else:
                return None
        return templates or None
    except (ValueError, IndexError, StopIteration):
        return None


def orca_wavefunction_records(text: str) -> dict[str, Any]:
    """A NewGTO listing can precede the optimized geometry and its MO table."""
    if _BASIS not in text:
        return {}
    stream = StringIO(text)
    common = None
    for line in stream:
        if line.strip() == _BASIS:
            templates = _templates(stream)
            if not templates or (common is not None and templates != common):
                return {}
            common = templates
    return {"orca_basis": common} if common else {}


def _expand_basis(templates: _Templates, atoms: list[int]) -> GaussianBasis | None:
    # Expand element templates in geometry order, even when hydrogen is
    # printed first in a water calculation.
    try:
        builder = BasisBuilder(p_order="zxy", spherical_phase=ORCA_SPHERICAL_PHASE)
        for center, element in enumerate(atoms):
            if not templates.get(element):
                return None
            for shell, rows in templates[element]:
                builder.add(center, shell, rows, pure=True)
        return builder.build()
    except (ValueError, IndexError, StopIteration):
        return None


def _read_mos(
    lines: list[str],
    pos: int,
    width: int,
    atoms: list[int],
    blocks: OrbitalBlocks,
    unrestricted: bool,
) -> None:
    spin: OrbitalSpin = "alpha" if unrestricted else "alpha_beta"
    while pos < len(lines):
        line = lines[pos].strip()
        if not line or line.startswith("---"):
            pos += 1
            continue
        if line in {"SPIN UP ORBITALS", "SPIN DOWN ORBITALS"}:
            spin = "beta" if "DOWN" in line else "alpha"
            pos += 1
            continue
        indices = index_row(line)
        if not indices:
            return
        if blocks.indices and indices[0] <= blocks.indices[-1]:
            if blocks.spins[-1] == "beta" or indices[0] != blocks.indices[0]:
                return
            # ORCA 5 restarts the column enumeration without a beta heading.
            spin = "beta"
            blocks.spins = ["alpha"] * len(blocks.indices)
        count = len(indices)
        _, energies = numeric_tail(lines[pos + 1], count, 10)
        _, occupations = numeric_tail(lines[pos + 2], count, 10)
        if not lines[pos + 3].strip().startswith("---"):
            return
        pos += 4
        centers, labels, rows = [], [], []
        for i in range(width):
            prefix, row = numeric_tail(lines[pos + i], count, 10)
            ao = orca_ao(prefix, atoms)
            if not ao:
                return
            center, label = ao
            centers.append(center)
            labels.append(label)
            rows.append(row)
        blocks.add(indices, spin, energies, occupations, centers, labels, rows)
        pos += width


def _square(lines: list[str], pos: int, width: int) -> tuple[np.ndarray, int]:
    matrix = np.empty((width, width))
    column = 0
    while column < width:
        while not lines[pos].strip():
            pos += 1
        indices = index_row(lines[pos])
        if not indices or indices[0] != column or indices[-1] >= width:
            raise ValueError("Incomplete ORCA matrix header")
        pos += 1
        for i in range(width):
            prefix, values = numeric_tail(lines[pos], len(indices), 11)
            if int(prefix) != i:
                raise ValueError("Unexpected ORCA matrix row")
            matrix[i, column : column + len(indices)] = values
            pos += 1
        column += len(indices)
    return matrix, pos


def _complete_printed_levels(main: MolecularOrbitals, wf: Wavefunction) -> MolecularOrbitals:
    """ORCA 6 can limit the virtual levels in ORBITAL ENERGIES alone."""
    if not wf.n_orbitals or wf.energies is None:
        return main
    if wf.n_orbitals <= len(main) * (2 if wf.spin_resolved else 1) and all(
        np.isfinite(channel.magnitude).all()
        for channel in (main.alpha_energies, main.beta_energies)
    ):
        return main
    for spin in set(wf.spins):
        indices = [
            idx for idx, label in zip(wf.source_indices, wf.spins, strict=True) if label == spin
        ]
        if indices != list(range(len(indices))):
            return main
    extended = wf.to_molecular_orbitals()
    if (
        extended is None
        or len(extended) < len(main)
        or main.orbital_basis != extended.orbital_basis
    ):
        return main
    for spin in ("alpha", "beta"):
        old = getattr(main, spin + "_energies")
        # The spatial projection can share storage with the original table.
        new = getattr(extended, spin + "_energies").copy()
        known = np.flatnonzero(np.isfinite(old.magnitude))
        # The table prints six places in Hartree, the MO headers only five.
        if not np.allclose(old.magnitude[known], new.magnitude[known], rtol=0, atol=5.51e-6):
            return main
        new.magnitude[known] = old.magnitude[known]
        setattr(extended, spin + "_energies", new)
        for suffix in ("_occupancies", "_symmetries"):
            original = getattr(main, spin + suffix)
            if original:
                values = getattr(extended, spin + suffix)
                if not values:
                    values.extend([None] * len(extended))
                for i in known:
                    if original[i] is None:
                        continue
                    if (
                        suffix == "_occupancies"
                        and values[i] is not None
                        and abs(original[i] - values[i]) > 1e-4
                    ):
                        return main
                    values[i] = original[i]
    if main.total_occupancies:
        for i, occupation in enumerate(main.total_occupancies):
            if occupation is not None:
                value = extended.total_occupancies[i]
                if value is not None and abs(occupation - value) > 1e-4:
                    return main
                extended.total_occupancies[i] = occupation
    extended.occupancy_origin = main.occupancy_origin
    return extended


def extract_orca_wavefunction(
    text: str, fields: dict[str, Any], records: Mapping[str, Any]
) -> None:
    atoms = fields.get("atoms")
    if not atoms:
        return
    templates = records.get("orca_basis")
    if not templates and _BASIS in text:
        templates = orca_wavefunction_records(text).get("orca_basis")
    has_tables = any(marker in text for marker in (_MO, "DENSITY", "OVERLAP MATRIX"))
    if not has_tables and not templates:
        return
    basis = _expand_basis(templates, atoms) if templates else None
    # SHARK's earlier integral count can exceed the SCF dimension. The
    # latter indexes both the printed orbitals and the overlap matrix.
    count = _SCF_WIDTH.search(text) or _WIDTH.search(text)
    width = int(count.group("count")) if count else basis.n_functions if basis else 0
    if not width:
        return
    if basis and width != basis.n_functions:
        basis = None
    blocks = OrbitalBlocks()
    densities = {}
    overlap = None
    lines = text.splitlines() if has_tables else []
    for i, line in enumerate(lines):
        label = line.strip()
        try:
            if label == _MO or label.startswith(_MO + " ("):
                blocks = OrbitalBlocks()
                unrestricted = "SPIN DOWN ORBITALS" in text or "UHF" in label
                _read_mos(lines, i + 1, width, atoms, blocks, unrestricted)
            elif label == "OVERLAP MATRIX" and width * width <= len(text):
                overlap, _ = _square(lines, i + 2, width)
            elif label == "DENSITY" and width * width <= len(text):
                first, pos = _square(lines, i + 2, width)
                while pos < len(lines) and not lines[pos].strip():
                    pos += 1
                if pos < len(lines) and index_row(lines[pos]):
                    second, _ = _square(lines, pos, width)
                    densities = {"Alpha Density Matrix": first, "Beta Density Matrix": second}
                else:
                    densities = {"Density Matrix": first}
        except (ValueError, IndexError):
            continue
    wf = blocks.wavefunction("orcaout", atoms, basis, densities, overlap)
    if wf is not None and (levels := fields.get("molecular_orbitals")) is not None:
        fields["molecular_orbitals"] = _complete_printed_levels(levels, wf)
    attach_wavefunction(fields, wf, index_base=0)
