"""Molden GTO contractions and source-ordered MO columns."""

from __future__ import annotations

from collections.abc import Iterable, Iterator
from io import StringIO

import numpy as np

from molop.io.base_models.data_classes.wavefunction import OrbitalSpin
from molop.io.base_models.DataClasses import GaussianBasis, Wavefunction
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.wavefunction.parsers._basis import ANGULAR, BasisBuilder
from molop.io.logic.wavefunction.parsers._common import number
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
            count = int(match.group("count"))
            if count not in (2 * l_value + 1, (l_value + 1) * (l_value + 2) // 2):
                raise ValueError(f"Invalid Molden angular convention [{header}]")
            flags[shell] = count == 2 * l_value + 1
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
    lines = _lines(text)
    builder = BasisBuilder("molden")
    for line in lines:
        tokens = line.lower().split()
        if tokens[0].isdecimal():
            center = int(tokens[0]) - 1
            if len(tokens) > 2 or not 0 <= center < n_atoms:
                raise ValueError(f"Invalid Molden GTO center {line!r}")
            continue
        if center is None or len(tokens) not in (2, 3) or tokens[0] not in (*ANGULAR, "sp"):
            raise ValueError(f"Invalid Molden shell {line!r}")
        shells, count = tokens[0], int(tokens[1])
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
    return builder.build()


def _mo_rows(text: str, width: int) -> Iterator[tuple[dict[str, str], np.ndarray]]:
    metadata: dict[str, str] = {}
    row = np.zeros(width)
    seen: set[int] = set()
    for line in _lines(text):
        if "=" in line:
            if seen:
                yield metadata, row
                metadata, row, seen = {}, np.zeros(width), set()
            key, _, value = line.partition("=")
            key = key.strip().lower()
            if key not in {"sym", "ene", "spin", "occup"} or key in metadata:
                raise ValueError(f"Unexpected Molden MO header {line!r}")
            metadata[key] = value.strip()
        else:
            tokens = line.split()
            if not metadata or len(tokens) != 2:
                raise ValueError(f"Invalid Molden MO coefficient {line!r}")
            index = int(tokens[0]) - 1
            if not 0 <= index < width or index in seen:
                raise ValueError(f"Duplicate or out-of-range Molden MO column {index + 1}")
            # Sparse writers omit zero entries. Only the explicit AO index
            # identifies a column, never the position within this block.
            row[index] = number(tokens[1])
            seen.add(index)
    if not seen:
        raise ValueError("Molden MO record has no coefficients")
    yield metadata, row


def extract_wavefunction(
    basis: GaussianBasis, charges: list[float], sections: list[str]
) -> Wavefunction:
    rows, symmetries, energies, occupations = [], [], [], []
    spins: list[OrbitalSpin] = []
    for section in sections:
        for metadata, row in _mo_rows(section, basis.n_functions):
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
