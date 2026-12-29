"""Molden GTO contractions and source-ordered MO columns."""

from __future__ import annotations

from collections.abc import Iterable, Iterator
from io import StringIO

import numpy as np

from molop.io.base_models.data_classes.wavefunction import OrbitalSpin
from molop.io.base_models.DataClasses import GaussianBasis, Wavefunction
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.wavefunction.parsers._basis import ANGULAR, BasisBuilder
from molop.io.logic.wavefunction.parsers._common import integer, number
from molop.unit import atom_ureg


_FLAGS = MolOPPattern(content_pattern=r"(?P<count>\d+)(?P<shell>[dfghi])", content_repeat=0)
_SPIN: dict[str, OrbitalSpin] = {"alpha": "alpha", "beta": "beta", "alpha+beta": "alpha_beta"}


def _spherical_shells(headers: Iterable[str]) -> set[str]:
    flags: dict[str, bool] = {}
    for header in headers:
        if not header or not header[0].isdecimal():
            continue
        for match in _FLAGS.find_matches(header):
            shell = match.group("shell")
            l_value = ANGULAR.index(shell)
            count = integer(match.group("count"))
            if count not in (2 * l_value + 1, (l_value + 1) * (l_value + 2) // 2):
                raise ValueError(f"Invalid Molden angular convention [{header}]")
            pure = count == 2 * l_value + 1
            if shell in flags and flags[shell] != pure:
                raise ValueError(f"Conflicting Molden angular convention [{header}]")
            flags[shell] = pure
    # A lone [5D] also switches f to pure functions. [5D10F] overrides it.
    flags.setdefault("f", flags.get("d", False))
    return {shell for shell, pure in flags.items() if pure}


def _lines(text: str) -> Iterator[str]:
    for raw in StringIO(text):
        line = raw.strip()
        if line and not line.startswith(("#", "!")):
            yield line


def extract_basis(text: str, headers: Iterable[str], n_atoms: int) -> GaussianBasis:
    pure = _spherical_shells(headers)
    center = None
    needs_shell = False
    lines = _lines(text)
    builder = BasisBuilder(normalization="source")
    for line in lines:
        tokens = line.lower().split()
        if tokens[0].isdecimal():
            center = integer(tokens[0]) - 1
            if (
                needs_shell
                or len(tokens) > 2
                or (len(tokens) == 2 and integer(tokens[1]) != 0)
                or not 0 <= center < n_atoms
            ):
                raise ValueError(f"Invalid Molden GTO center {line!r}")
            needs_shell = True
            continue
        if center is None or len(tokens) not in (2, 3) or tokens[0] not in (*ANGULAR, "sp"):
            raise ValueError(f"Invalid Molden shell {line!r}")
        shells, count = tokens[0], integer(tokens[1])
        scale = number(tokens[2]) if len(tokens) == 3 else 1.0
        if count < 1:
            raise ValueError("Molden shells require at least one primitive")
        primitives = []
        for _ in range(count):
            row = next(lines, "").split()
            if len(row) != 1 + len(shells):
                raise ValueError(f"Incomplete Molden {shells} primitive")
            primitives.append([number(value) for value in row])
        builder.add(center, shells, primitives, pure=shells in pure, scale=scale)
        needs_shell = False
    if needs_shell:
        raise ValueError("Missing shell for Molden GTO center")
    return builder.build()


_ATTRIBUTE = MolOPPattern(
    content_pattern=r"(?<=^[ \t]*(?P<key>[A-Za-z]+)[ \t]*)=(?P<value>[^\r\n]*)",
    content_repeat=0,
)


def _coefficients(block: str, axis: tuple[str, ...]) -> np.ndarray | None:
    """Decode one orbital. Only the explicit AO index identifies a column."""
    block = block.strip()
    if not block:
        return None
    if "#" in block or "!" in block:
        block = "\n".join(_lines(block))
        if not block:
            return None
    if "_" in block or not block.isascii():
        raise ValueError("Invalid Molden MO coefficient")
    lines = block.replace("D", "E").replace("d", "e").splitlines()
    try:
        columns, tokens = zip(*filter(None, map(str.split, lines)), strict=True)
    except ValueError as exc:
        raise ValueError("Expected a Molden AO index and coefficient on each row") from exc
    values = np.asarray(tokens, dtype=float)
    if not np.isfinite(values).all():
        raise ValueError("Non-finite Molden MO coefficient")
    if columns == axis:
        return values
    # Sparse writers omit zeros, and rows can be in arbitrary order.
    indices = [int(i) - 1 for i in columns]
    if len(set(indices)) != len(indices) or min(indices) < 0 or max(indices) >= len(axis):
        raise ValueError("Duplicate or out-of-range Molden MO column")
    row = np.zeros(len(axis))
    row[indices] = values
    return row


def _mo_rows(text: str, axis: tuple[str, ...]) -> Iterator[tuple[dict[str, str], np.ndarray]]:
    metadata: dict[str, str] = {}
    start = 0
    for header in _ATTRIBUTE.find_iter(text) or ():
        row = _coefficients(text[start : header.start("key")], axis)
        if row is not None:
            if not metadata:
                raise ValueError("Missing Molden MO header")
            yield metadata, row
            metadata = {}
        key = header["key"].lower()
        if key not in {"sym", "ene", "spin", "occup"} or key in metadata:
            raise ValueError(f"Unexpected Molden MO header {key!r}")
        metadata[key] = header["value"].strip()
        start = header.end()
    row = _coefficients(text[start:], axis)
    if row is None or not metadata:
        raise ValueError("Incomplete Molden MO record")
    yield metadata, row


def extract_wavefunction(
    basis: GaussianBasis, charges: list[float], sections: Iterable[str]
) -> Wavefunction:
    rows, symmetries, energies, occupations = [], [], [], []
    spins: list[OrbitalSpin] = []
    axis = tuple(map(str, range(1, basis.n_functions + 1)))
    for section in sections:
        for metadata, row in _mo_rows(section, axis):
            rows.append(row)
            symmetries.append(metadata.get("sym"))
            if "ene" in metadata:
                energies.append(number(metadata["ene"]))
            if "occup" in metadata:
                occupations.append(number(metadata["occup"]))
            spin = metadata.get("spin", "").lower()
            if spin and spin not in _SPIN:
                raise ValueError(f"Unknown Molden spin label {spin!r}")
            spins.append(_SPIN[spin] if spin else "unknown")
    return Wavefunction(
        source_format="molden",
        orbital_kind="molecular" if rows else "unknown",
        basis=basis,
        nuclear_charges=np.asarray(charges),
        coefficients=np.stack(rows) if rows else np.empty((0, basis.n_functions)),
        energies=np.asarray(energies) * atom_ureg.hartree if energies else None,
        occupations=np.asarray(occupations) if occupations else None,
        spins=spins,
        symmetries=symmetries,
        spin_resolved="beta" in spins,
        spin_assignment="reported" if spins and "unknown" not in spins else "unknown",
        occupancy_origin="observed" if occupations else "unknown",
    )
