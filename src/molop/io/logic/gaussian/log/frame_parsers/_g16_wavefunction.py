"""Gaussian general basis listings and population-analysis AO tables."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

import numpy as np

from molop.io.base_models.data_classes.wavefunction import OrbitalSpin
from molop.io.base_models.DataClasses import GaussianBasis, MolecularOrbitals, Wavefunction
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.wavefunction.parsers._basis import ANGULAR, BasisBuilder
from molop.io.logic.wavefunction.parsers._common import atomic_number, number
from molop.io.logic.wavefunction.parsers._tables import (
    OrbitalBlocks,
    attach_wavefunction,
    index_row,
    numeric_tail,
)


_GFINPUT = "AO basis set in the form of general basis input"
_GFPRINT = "AO basis set (Overlap normalization):"
_SHELL = MolOPPattern(
    content_pattern=(
        r"(?i)^\s*Atom\s+[A-Za-z]+\s*(?P<center>\d+)\s+Shell\s+(?P<shell>\d+)"
        r"\s+(?P<kind>[a-z]+)\s+(?P<count>\d+)\s+bf\s+(?P<first>\d+)\s*-\s*(?P<last>\d+)"
    )
)
_CONVENTION = MolOPPattern(content_pattern=r"\((?P<d>[56])D,\s*(?P<f>7|10)F\)", content_repeat=0)
_WIDTH = MolOPPattern(
    content_pattern=r"(?i)^[ \t]*(?:NBasis=\s*)?(?P<count>\d+)\s+(?:basis functions,|RedAO=)"
)
_MO = "Molecular Orbital Coefficients:"
_NO = "Natural Orbital Coefficients:"
_ELECTRONS = MolOPPattern(
    content_pattern=r"(?i)^[ \t]*(?P<alpha>\d+)\s+alpha electrons\s+(?P<beta>\d+)\s+beta electrons"
)
_DENSITY = "Density Matrix:"
_OVERLAP = "*** Overlap ***"
_SPINS: dict[str, OrbitalSpin] = {"": "alpha_beta", "Alpha": "alpha", "Beta": "beta"}


def _printed_basis(text: str) -> GaussianBasis | None:
    """GFPrint includes explicit AO ranges, distinguishing 5D from 6D etc."""
    builder = BasisBuilder(high_l_order="lexicographic")
    lines = iter(text.partition(_GFPRINT)[2].lstrip().splitlines())
    try:
        for line in lines:
            if not (match := _SHELL.match(line)):
                break
            first, last = int(match.group("first")), int(match.group("last"))
            if (
                first != len(builder.functions) + 1
                or int(match.group("shell")) != builder.shell_count + 1
            ):
                return None
            shell = match.group("kind").lower()
            rows = [
                [number(v) for v in next(lines).split()] for _ in range(int(match.group("count")))
            ]
            builder.add(
                int(match.group("center")) - 1,
                shell,
                rows,
                pure=shell != "sp" and last - first == 2 * ANGULAR.index(shell),
            )
            if len(builder.functions) != last:
                return None
        return builder.build() if builder.functions else None
    except (ValueError, IndexError, StopIteration):
        return None


def gaussian_log_basis(text: str) -> GaussianBasis | None:
    if _GFINPUT not in text:
        return _printed_basis(text) if _GFPRINT in text else None
    start = text.index(_GFINPUT)
    flags = _CONVENTION.find_matches(text[:start])
    pure_d = bool(flags and flags[-1].group("d") == "5")
    pure_f = not flags or flags[-1].group("f") == "7"
    builder = BasisBuilder(high_l_order="lexicographic")
    center = None
    lines = iter(text[start:].splitlines())
    next(lines)
    try:
        for line in lines:
            tokens = line.lower().split()
            if not tokens:
                break
            if tokens[0] == "****":
                center = None
            elif len(tokens) == 2 and tokens[0].isdecimal() and tokens[1] == "0":
                center = int(tokens[0]) - 1
            elif center is not None and tokens[0] in (*ANGULAR, "sp"):
                shell = tokens[0]
                rows = [[number(v) for v in next(lines).split()] for _ in range(int(tokens[1]))]
                builder.add(
                    center,
                    shell,
                    rows,
                    scale=number(tokens[2]),
                    pure=pure_d if shell == "d" else pure_f,
                )
            else:
                break
        if center is None and builder.functions:
            return builder.build()
    except (ValueError, IndexError, StopIteration):
        # A truncated optional listing cannot establish a radial basis.
        return None
    return None


def gaussian_wavefunction_records(text: str) -> dict[str, Any]:
    """Cache only job-wide data, since AO matrices belong to individual geometries."""
    result: dict[str, Any] = {}
    if basis := gaussian_log_basis(text):
        result["gaussian_basis"] = basis
    if any(marker in text for marker in (_MO, _NO, _OVERLAP, _DENSITY)):
        if match := _WIDTH.search(text):
            result["ao_count"] = int(match.group("count"))
        if counts := _ELECTRONS.search(text):
            result["electron_counts"] = int(counts.group("alpha")), int(counts.group("beta"))
    return result


def _read_mos(
    lines: list[str],
    pos: int,
    width: int,
    atoms: list[int],
    spin: OrbitalSpin,
    blocks: OrbitalBlocks,
) -> None:
    while pos < len(lines) and (indices := index_row(lines[pos])):
        ncols = len(indices)
        occupations, symmetries = [], []
        if blocks.natural:
            if "Eigenvalues --" not in lines[pos + 1]:
                return
            # Pop=NO prints eigenvalues of the density, not orbital energies.
            _, occupations = numeric_tail(lines[pos + 1], ncols, 10)
            energies = []
            pos += 2
        else:
            headers = lines[pos + 1].split()
            if len(headers) != ncols or "Eigenvalues --" not in lines[pos + 2]:
                return
            for header in headers:
                sym, _, kind = header.rpartition("--")
                if kind not in ("O", "V", "S"):
                    return
                symmetries.append(sym.strip("()") or None)
                occupations.append(
                    0.0 if kind == "V" else 2.0 if kind == "O" and spin == "alpha_beta" else 1.0
                )
            _, energies = numeric_tail(lines[pos + 2], ncols, 10)
            pos += 3
        centers, labels, rows = [], [], []
        center = -1
        for i in range(width):
            prefix, row = numeric_tail(lines[pos + i], ncols, 10)
            parts = prefix.split()
            if not parts or int(parts[0]) != i + 1:
                return
            if len(parts) >= 4 and parts[1].isdecimal():
                center = int(parts[1]) - 1
                if not 0 <= center < len(atoms) or atomic_number(parts[2]) != atoms[center]:
                    return
                parts = parts[3:]
            else:
                parts = parts[1:]
            if center < 0 or not parts:
                return
            centers.append(center)
            labels.append(" ".join(parts))
            rows.append(row)
        blocks.add(indices, spin, energies, occupations, centers, labels, rows, symmetries)
        pos += width


def _triangular(lines: list[str], pos: int, width: int, *, overlap: bool) -> np.ndarray:
    matrix = np.empty((width, width))
    column = 0
    while column < width:
        columns = index_row(lines[pos])
        if not columns or columns[0] != column + 1 or columns[-1] > width:
            raise ValueError("Incomplete Gaussian matrix header")
        pos += 1
        for i in range(column, width):
            count = min(i + 1 - column, len(columns))
            prefix, row = numeric_tail(lines[pos], count, 14 if overlap else 10)
            if int(prefix.split()[0]) != i + 1:
                raise ValueError("Unexpected Gaussian matrix row")
            matrix[i, column : column + count] = row
            matrix[column : column + count, i] = row
            pos += 1
        column += len(columns)
    return matrix


def extract_gaussian_wavefunction(
    text: str,
    fields: dict[str, Any],
    records: Mapping[str, Any],
) -> None:
    atoms = fields.get("atoms")
    basis: GaussianBasis | None = records.get("gaussian_basis")
    has_tables = any(marker in text for marker in (_MO, _NO, _DENSITY, _OVERLAP))
    if not atoms or not (basis or has_tables):
        return
    count = _WIDTH.search(text)
    width = (
        int(count.group("count"))
        if count
        else records.get("ao_count") or (basis.n_functions if basis else 0)
    )
    if not width:
        return
    if basis:
        # The source record is shared by every frame of an optimization.
        basis = basis.model_copy(deep=True) if basis.n_functions == width else None
    blocks = OrbitalBlocks()
    densities = {}
    overlap = None
    if has_tables:
        lines = text.splitlines()
        for i, line in enumerate(lines):
            label = line.strip()
            try:
                if label.endswith((_MO, _NO)):
                    marker = _NO if label.endswith(_NO) else _MO
                    key = label.removesuffix(marker).strip()
                    if key not in _SPINS:
                        continue
                    if key != "Beta":
                        blocks = OrbitalBlocks(natural=marker == _NO)
                    _read_mos(lines, i + 1, width, atoms, _SPINS[key], blocks)
                elif label.endswith(_DENSITY) and label.removesuffix(_DENSITY).strip() in _SPINS:
                    if width * width <= len(text):
                        densities[label.rstrip(":")] = _triangular(
                            lines, i + 1, width, overlap=False
                        )
                elif label == _OVERLAP and width * width <= len(text):
                    overlap = _triangular(lines, i + 1, width, overlap=True)
            except (ValueError, IndexError):
                # Incomplete or overflowing optional blocks cannot shift the
                # following columns or invalidate an independent table.
                continue
    wf = blocks.wavefunction(
        "g16log",
        atoms,
        basis,
        densities,
        overlap,
        orientation="standard" if "Standard orientation:" in text else "input",
    )
    if wf and wf.orbital_kind == "molecular" and not wf.spin_resolved:
        _resolve_spatial_occupations(wf, fields, records.get("electron_counts"))
    attach_wavefunction(fields, wf, index_base=1)


def _resolve_spatial_occupations(
    wf: Wavefunction, fields: dict[str, Any], counts: tuple[int, int] | None
) -> None:
    if not counts or wf.occupations is None:
        return
    alpha, beta = counts
    if not 0 <= beta <= alpha <= wf.n_functions or any(
        (index <= alpha) != (value > 0)
        for index, value in zip(wf.source_indices, wf.occupations, strict=True)
    ):
        return
    # Gaussian marks every occupied ROHF orbital O, including the SOMOs.
    if alpha != beta:
        wf.occupations = np.asarray([float((i <= alpha) + (i <= beta)) for i in wf.source_indices])
        wf.occupancy_origin = "electron_counts"
    mo = fields.get("molecular_orbitals")
    if not isinstance(mo, dict) or "alpha_energies" not in mo or "beta_energies" in mo:
        return
    energies = mo["alpha_energies"]
    if len(energies) < alpha:
        return
    occupations = [float((i < alpha) + (i < beta)) for i in range(len(energies))]
    shared = MolecularOrbitals.from_spatial_orbitals(
        energies,
        occupations,
        closed_shell=alpha == beta,
        high_spin=alpha != beta,
        symmetries=mo.get("alpha_symmetries"),
    )
    shared.occupancy_origin = "electron_counts"
    shared.electronic_state = mo.get("electronic_state")
    fields["molecular_orbitals"] = shared
