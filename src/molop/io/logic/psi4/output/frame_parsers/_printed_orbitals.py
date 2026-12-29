"""The optional PRINT_MOS coefficient blocks and their ordered AO basis."""

from __future__ import annotations

import numpy as np

from molop.io.base_models.data_classes.wavefunction import GaussianBasisFunction, OrbitalSpin
from molop.io.base_models.DataClasses import GaussianBasis, MolecularOrbitals, Wavefunction
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.qm.sections import QMSections
from molop.io.logic.wavefunction.parsers._basis import ANGULAR, BasisBuilder
from molop.io.logic.wavefunction.parsers._common import number
from molop.io.logic.wavefunction.parsers._tables import OrbitalBlocks, index_row, numeric_tail
from molop.structure.utils import ATOMIC_NUMBERS


_CENTER = MolOPPattern(content_pattern=r"^(?P<element>[A-Za-z]+)(?P<index>\d+)$")
_GAUSSIAN_ORDER = MolOPPattern(content_pattern=r"Solid Harmonics ordering: +Gaussian")
_EQUIVALENT = MolOPPattern(
    content_pattern=r"atoms +(?P<first>\d+)-(?P<last>\d+) +entry +(?P<symbol>[A-Za-z]+)\b",
    content_repeat=0,
)
_WIDTH = MolOPPattern(content_pattern=r"Number of basis functions?: +(?P<width>\d+)")


def _label(function: GaussianBasisFunction, pure: bool) -> str:
    shell = ANGULAR[function.angular_momentum]
    if function.spherical_m is not None:
        m = function.spherical_m
        return shell + (f"{m:+d}" if m else "0")
    assert function.cartesian_powers is not None
    suffix = "".join(a * n for a, n in zip("xyz", function.cartesian_powers, strict=True))
    if pure:
        suffix = {"": "0", "x": "+1", "y": "-1", "z": "0"}[suffix]
    return shell + suffix


def _basis(sections: QMSections, atoms: list[int], blocks: OrbitalBlocks) -> GaussianBasis | None:
    lines = [line for line in sections.last_table("basis") if line]
    if len(lines) < 4 or lines[2] not in {"spherical", "cartesian"} or lines[3] != "****":
        return None
    pure = lines[2] == "spherical"
    builder = BasisBuilder(high_l_order="lexicographic")
    # Only symmetry-unique centers may be printed. Reuse an explicit
    # assignment from the orbital basis loading table, never just the element.
    representatives = {}
    loading = sections.text.partition("Role: ORBITAL")[2].partition("==> Geometry <==")[0]
    for match in _EQUIVALENT.find_iter(loading) or ():
        first, last = int(match["first"]) - 1, int(match["last"])
        if (
            0 <= first < last <= len(atoms)
            and ATOMIC_NUMBERS.get(match["symbol"].capitalize()) == atoms[first]
        ):
            representatives.update(dict.fromkeys(range(first, last), first))
    by_center: dict[int, list[str]] = {}
    gaussian_order = _GAUSSIAN_ORDER.search(sections.text) is not None
    try:
        cursor = 4
        while cursor < len(lines):
            symbol, index = lines[cursor].split()
            center = int(index) - 1
            if (
                not 0 <= center < len(atoms)
                or ATOMIC_NUMBERS.get(symbol.capitalize()) != atoms[center]
                or center in by_center
            ):
                return None
            end = lines.index("****", cursor + 1)
            by_center[center] = lines[cursor + 1 : end]
            cursor = end + 1
        for center, atom in enumerate(atoms):
            source = center if center in by_center else representatives.get(center, center)
            if source not in by_center or atoms[source] != atom:
                return None
            rows = iter(by_center[source])
            for row in rows:
                name, count, scale = row.lower().split()
                if pure and name not in ("s", "p") and not gaussian_order:
                    return None
                primitives = [[number(v) for v in next(rows).split()] for _ in range(int(count))]
                start = len(builder.functions)
                builder.add(center, name, primitives, pure=pure, scale=number(scale))
                # The source uses p0, p+1, p-1 for spherical p shells, and
                # xx, xy, xz, yy, yz, zz for Cartesian d. Order by AO labels.
                functions = builder.functions[start:]
                labels = blocks.labels[start : len(builder.functions)]
                lookup = {_label(f, pure): f for f in functions}
                if len(labels) != len(functions) or set(labels) != lookup.keys():
                    return None
                builder.functions[start:] = [lookup[label] for label in labels]
        basis = builder.build()
        if basis is not None:
            # Psi4 prints its internal coefficients. Retain the original
            # numbers here and convert the shell normalization on export.
            basis.normalization = "shell_normalized"
        return basis
    except (StopIteration, ValueError):
        return None


def _channel(
    lines: list[str],
    atoms: list[int],
    width: int,
    blocks: OrbitalBlocks,
    levels: MolecularOrbitals,
    spin: OrbitalSpin,
) -> None:
    reference = levels.beta_energies if spin == "beta" else levels.alpha_energies
    expected = reference.m_as("hartree")
    irreps = levels.beta_symmetries if spin == "beta" else levels.alpha_symmetries
    occupancies = {
        "alpha": levels.alpha_occupancies,
        "beta": levels.beta_occupancies,
        "alpha_beta": levels.total_occupancies,
    }[spin]
    start, offset = 1, 0
    while start < len(lines) and (indices := index_row(lines[start])):
        size = len(indices)
        tail = start + 1 + width
        if indices[0] != offset + 1 or indices[-1] > len(expected) or tail + 3 > len(lines):
            raise ValueError("Incomplete Psi4 orbital block")
        labels, centers, coefficients = [], [], []
        for i, line in enumerate(lines[start + 1 : tail], 1):
            prefix, values = numeric_tail(line, size, 13)
            index, center, label = prefix.split()
            marker = _CENTER.match(center)
            if int(index) != i or marker is None:
                raise ValueError("Missing Psi4 AO label")
            atom = int(marker["index"]) - 1
            if not 0 <= atom < len(atoms) or atoms[atom] != ATOMIC_NUMBERS.get(
                marker["element"].capitalize()
            ):
                raise ValueError("Inconsistent Psi4 AO center")
            labels.append(label.lower())
            centers.append(atom)
            coefficients.append(values)
        ene, energies = numeric_tail(lines[tail], size, 13)
        sym = lines[tail + 1].split()
        occ, occupations = numeric_tail(lines[tail + 2], size, 13)
        if (ene, sym[0], occ) != ("Ene", "Sym", "Occ") or len(sym) != size + 1:
            raise ValueError("Incomplete Psi4 MO metadata")
        span = slice(offset, offset + size)
        if (
            sym[1:] != irreps[span]
            or occupations != occupancies[span]
            or not np.allclose(energies, expected[span], atol=6e-7, rtol=0)
        ):
            raise ValueError("Psi4 orbital levels disagree")
        blocks.add(
            indices, spin, energies, occupations, centers, labels, coefficients, list(sym[1:])
        )
        start, offset = tail + 3, offset + size
    if offset != len(expected):
        raise ValueError("Incomplete Psi4 coefficient table")


def printed_orbitals(
    sections: QMSections, atoms: list[int], levels: MolecularOrbitals
) -> Wavefunction | None:
    if not (width := _WIDTH.search(sections.text)):
        return None
    tables = {table[0]: [line for line in table if line] for table in sections.tables("printed")}
    spins: dict[str, OrbitalSpin] = (
        {"Alpha-Spin ": "alpha", "Beta-Spin ": "beta"}
        if levels.orbital_basis == "spin_resolved"
        else {"": "alpha_beta"}
    )
    blocks = OrbitalBlocks()
    try:
        for prefix, spin in spins.items():
            if not (lines := tables.get(f"==> {prefix}Molecular Orbitals <==")):
                return None
            _channel(lines, atoms, int(width["width"]), blocks, levels, spin)
        return blocks.wavefunction("psi4out", atoms, _basis(sections, atoms, blocks), {}, None)
    except ValueError:
        # A truncated coefficient table does not invalidate earlier orbital energies.
        return None
