"""Lift a periodic bond graph into a finite, optionally hydrogen-terminated cluster."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from heapq import heappop, heappush
from itertools import pairwise, product
from math import isfinite, prod, sqrt
from numbers import Real
from typing import TypeAlias

import numpy as np
from rdkit import Chem

from molop.io.base_models.data_classes import periodic_structure
from molop.io.base_models.data_classes.periodic_cell import PeriodicCell
from molop.structure.utils import pt


_Image: TypeAlias = tuple[int, int, int]
_Offset: TypeAlias = tuple[float, float, float]
_Axes: TypeAlias = tuple[bool, bool, bool]
_ZERO: _Image = (0, 0, 0)
_CUT_TOL = 1e-12
# Heuristics in angstrom for capping a severed link. A clear separation
# from comparable links on both ends allows a longer candidate.
_DOUBLE_LIMITS = {(6, 6): 1.38, (6, 7): 1.33, (7, 7): 1.29}
_TRIPLE_CC_LIMIT = 1.25
_LENGTH_GAP = 0.05
_NEUTRAL_VALENCE = {6: 4.0, 7: 3.0}


@dataclass(frozen=True, slots=True)
class Cluster:
    """Real atoms come first, followed by artificial hydrogens with site -1.

    For every real atom k, coords[k] is the original Cartesian position of
    sites[k] plus images[k] times the original row-vector lattice, in angstrom.
    """

    symbols: tuple[str, ...]
    coords: np.ndarray
    sites: tuple[int, ...]
    images: tuple[_Image, ...]
    center: tuple[int, ...]
    cap_parents: tuple[int, ...] = ()

    @property
    def cap_count(self) -> int:
        return self.sites.count(-1)


def _add(a: _Image, b: _Image) -> _Image:
    return a[0] + b[0], a[1] + b[1], a[2] + b[2]


def _negative(a: _Image) -> _Image:
    return -a[0], -a[1], -a[2]


def _crossings(
    structure: periodic_structure.PeriodicStructure, images: list[_Image]
) -> list[_Image]:
    """After lifting i and j, the destination tile is t + image_i + s - image_j."""
    return [
        _add(_add(images[edge.i], edge.image_shift), _negative(images[edge.j]))
        for edge in structure.topology.bonds
    ]


def _prune(tree: list[list[int]], terminals: set[int]) -> list[int]:
    """Attach finite branches to the paths between nonzero cycle endpoints."""
    degree = list(map(len, tree))
    leaves = [i for i, d in enumerate(degree) if d == 1 and i not in terminals]
    removed = []
    while leaves:
        i = leaves.pop()
        if not degree[i]:
            continue
        j = next(j for j in tree[i] if degree[j])
        removed.append((i, j))
        degree[i] = 0
        degree[j] -= 1
        if degree[j] == 1 and j not in terminals:
            leaves.append(j)
    anchors = list(range(len(tree)))
    for i, j in reversed(removed):
        anchors[i] = anchors[j]
    return anchors


def _shared_edges(
    structure: periodic_structure.PeriodicStructure,
    parent: list[int],
    branches: dict[int, int],
    group: list[int],
    loops: list[_Image],
) -> set[int]:
    """Find links shared by otherwise distinct paths to the same neighboring image.

    A short link between two rings may have entered the spanning tree before
    the rings closed. Orient each nonzero loop consistently. Its endpoints
    contribute +1 and -1, so the subtree sum is the signed number of loop
    paths crossing the parent edge. A common link can carry all translations
    on its own if it does not belong to a zero-translation ring.
    """
    flow = [0] * len(parent)
    winding: dict[int, list[_Image]] = {}
    for bond, step in zip(structure.topology.bonds, loops, strict=True):
        if step == _ZERO:
            continue
        sign = 1 if step > _ZERO else -1
        flow[bond.i] += sign
        flow[bond.j] -= sign
        winding.setdefault(bond.i, []).append(step if sign == 1 else _negative(step))
    for child in reversed(branches.values()):
        flow[parent[child]] += flow[child]
    edge_of = {site: k for k, site in branches.items()}
    shared = set()
    for component in structure.topology.components:
        steps = [s for i in component.atom_indices for s in winding.get(i, ())]
        if len(steps) > 1 and len(set(steps)) == 1:
            for i in component.atom_indices:
                if group[i] == i and abs(flow[i]) == len(steps):
                    shared.add(edge_of[i])
                    break
    return shared


def _anchors(
    structure: periodic_structure.PeriodicStructure, exclude: set[int] | None = None
) -> tuple[list[_Image], list[list[int]], list[set[int]]]:
    """Find the image of each site relative to its periodic backbone.

    A short-edge spanning forest places each finite molecule in one image.
    A non-tree edge closes either a local ring or a path to another cell.
    Contract local rings before peeling side chains, so cutting a polymer
    between two rings can keep both rings and their substituents intact.
    """
    bonds = structure.topology.bonds
    n = len(structure.atoms)
    rows: list[list[tuple[float, int, int]]] = [[] for _ in range(n)]
    for k, (edge, length) in enumerate(zip(bonds, structure.bond_lengths.m, strict=True)):
        if exclude and k in exclude:
            continue
        rows[edge.i].append((length, k, edge.j))
        rows[edge.j].append((length, k, edge.i))
    parent = list(range(n))
    depth = [0] * n
    potential = [_ZERO] * n
    seen: set[int] = set()
    branches: dict[int, int] = {}
    for root in range(n):
        if root in seen:
            continue
        pending = [(0.0, -1, root, root)]
        while pending:
            _, k, i, j = heappop(pending)
            if j in seen:
                continue
            seen.add(j)
            if k >= 0:
                edge = bonds[k]
                step = edge.image_shift if edge.i == i else _negative(edge.image_shift)
                potential[j] = _add(potential[i], step)
                depth[j] = depth[i] + 1
                parent[j] = i
                branches[k] = j
            for length, index, site in rows[j]:
                if site not in seen:
                    heappush(pending, (length, index, j, site))

    group = list(range(n))

    def find(i: int) -> int:
        while group[i] != i:
            group[i] = group[group[i]]
            i = group[i]
        return i

    terminals: list[set[int]] = [set(), set(), set()]
    loops = _crossings(structure, potential)
    for k, shift in enumerate(loops):
        if k in branches:
            continue
        i, j = bonds[k].i, bonds[k].j
        if any(shift):
            for axis, delta in enumerate(shift):
                if delta:
                    terminals[axis].update((i, j))
        else:
            # Merge the entire tree path of this zero-translation loop.
            # Each step permanently contracts one edge, including fused rings.
            i, j = find(i), find(j)
            while i != j:
                if depth[i] < depth[j]:
                    i, j = j, i
                group[i] = find(parent[i])
                i = group[i]

    if exclude is None and sum(s != _ZERO for s in loops) > 1:
        shared = _shared_edges(structure, parent, branches, group, loops)
        if shared:
            return _anchors(structure, shared)

    tree: list[list[int]] = [[] for _ in range(n)]
    for i, j in enumerate(parent):
        a, b = find(i), find(j)
        if a != b:
            tree[a].append(b)
            tree[b].append(a)
    # A polymer can cross a cell face transverse to the chain without
    # propagating along that lattice vector. Peel each axis independently.
    anchors = []
    for ends in terminals:
        core = _prune(tree, {find(i) for i in ends})
        anchors.append([core[find(i)] for i in range(n)])
    return potential, anchors, terminals


def _cut_positions(
    structure: periodic_structure.PeriodicStructure,
) -> tuple[list[_Image], list[list[int]], np.ndarray]:
    """For a chain along one lattice row, cut perpendicular to its propagation.

    An oblique transverse row can put consecutive sites on the same crystal
    face. Unfold transverse images first, then project onto the chain. Only
    the positions used for selecting images change, never the real geometry.
    """
    potential, anchors, terminals = _anchors(structure)
    xyz = structure.coords.m_as("angstrom")
    vectors = structure.cell.vectors.m_as("angstrom")
    gram = vectors @ vectors.T
    np.fill_diagonal(gram, 0.0)
    if not gram.any():
        return potential, anchors, xyz
    positions = xyz.copy()
    fractions = structure.cell.to_fractional(xyz)
    _, wraps = structure.cell.wrap_with_shift(xyz)
    for component in structure.topology.components:
        if component.dimensionality != 1:
            continue
        sites = list(component.atom_indices)
        axes = [a for a, ends in enumerate(terminals) if not ends.isdisjoint(sites)]
        if len(axes) != 1:
            continue
        (axis,) = axes
        vector = vectors[axis]
        # Restore the transverse contribution to the projection in units
        # of this lattice row. The tree root is the first site, at image 0.
        unfolded = fractions[sites] + [potential[i] for i in sites] + wraps[sites[0]]
        delta = (unfolded @ gram[axis]) / (vector @ vector)
        positions[sites] += delta[:, None] * vector
    return potential, anchors, positions


def _axes(structure: periodic_structure.PeriodicStructure) -> _Axes:
    if structure.pbc is None:
        raise ValueError("Periodic reconstruction requires known periodic axes (pbc)")
    return structure.pbc


def alternate_offsets(
    structure: periodic_structure.PeriodicStructure, active: _Axes
) -> tuple[_Offset, ...]:
    """Cover the first distinct gap of each connected backbone on each active axis."""
    pbc = _axes(structure)
    _, anchors, positions = _cut_positions(structure)
    fractions = structure.cell.to_fractional(structure.cell.wrap(positions))
    offsets = []
    for axis, enabled in enumerate(active):
        if not enabled or not pbc[axis]:
            continue
        # In a doubled cell a half-cell offset may reproduce the original
        # cut. Move past just the first group of connected backbone sites.
        intervals = []
        for component in structure.topology.components:
            if component.dimensionality == 0:
                continue
            points = sorted(
                {float(fractions[anchors[axis][i], axis]) for i in component.atom_indices}
            )
            for left, right in pairwise(points):
                if right - left > _CUT_TOL:
                    intervals.append((right, left))
                    break

        # Visit the earliest closing interval first. All subsequent gaps
        # containing its right edge can share a single cut in the overlap.
        groups: list[tuple[float, float]] = []
        for right, left in sorted(intervals):
            if groups and groups[-1][1] - left > _CUT_TOL:
                lo, hi = groups[-1]
                groups[-1] = max(left, lo), hi
            else:
                groups.append((left, right))
        for lo, hi in groups:
            row = [0.0] * 3
            row[axis] = 0.5 if lo + _CUT_TOL < 0.5 < hi - _CUT_TOL else (lo + hi) / 2
            offsets.append((row[0], row[1], row[2]))
    return tuple(offsets)


def _lift(
    structure: periodic_structure.PeriodicStructure, offset: _Offset
) -> tuple[list[_Image], list[_Image], _Image]:
    pbc = _axes(structure)
    if len(offset) != 3 or any(
        isinstance(x, bool) or not isinstance(x, Real) or not isfinite(x) for x in offset
    ):
        raise ValueError("Expected three finite fractional offsets")
    if any(x and not flag for x, flag in zip(offset, pbc, strict=True)):
        raise ValueError("A nonperiodic axis cannot have a cutting offset")
    cell = PeriodicCell.model_validate(structure.cell)
    origin = np.asarray(offset) @ cell.vectors.m
    potential, anchors, positions = _cut_positions(structure)
    _, wraps = cell.wrap_with_shift(positions - origin)
    images: list[_Image] = []
    for i, position in enumerate(potential):
        row = []
        for axis in range(3):
            root = anchors[axis][i]
            row.append(int(wraps[root, axis]) + position[axis] - potential[root][axis])
        images.append((row[0], row[1], row[2]))
    crossings = _crossings(structure, images)
    sizes = [2 * max((abs(s[a]) for s in crossings), default=0) + 1 for a in range(3)]
    return images, crossings, (sizes[0], sizes[1], sizes[2])


def required_repeats(structure: periodic_structure.PeriodicStructure, offset: _Offset) -> _Image:
    """Smallest odd tile counts retaining every immediate neighbor of every central site."""
    return _lift(structure, offset)[2]


def _directions(axis: np.ndarray, neighbors: list[np.ndarray], count: int) -> np.ndarray:
    """Replace a missing neighbor with one, two or three tetrahedrally spaced H atoms."""
    if count == 1:
        return axis[None, :]
    # At a planar alkene terminus place the two new H atoms on opposite
    # sides of the local bond plane, independent of the Cartesian frame.
    normals = np.cross(axis, neighbors)
    normal = normals[np.argmax(np.linalg.norm(normals, axis=1))]
    if np.linalg.norm(normal) < 1e-8:
        normal = np.cross(axis, np.eye(3)[np.argmin(np.abs(axis))])
    normal /= np.linalg.norm(normal)
    if count == 2:
        return axis / sqrt(3) + sqrt(2 / 3) * np.array([normal, -normal])
    side = sqrt(3) / 2 * np.cross(axis, normal)
    return axis / 3 + sqrt(8 / 9) * np.array([normal, -normal / 2 + side, -normal / 2 - side])


def _local_rings(
    structure: periodic_structure.PeriodicStructure, crossings: list[_Image]
) -> list[tuple[int, ...]]:
    """Find small intact rings in one unfolded cell, excluding lattice windings."""
    graph = Chem.RWMol()
    for z in structure.atoms:
        graph.AddAtom(Chem.Atom(z))
    for bond, shift in zip(structure.periodic_bonds, crossings, strict=True):
        if shift == _ZERO:
            graph.AddBond(bond.i, bond.j, Chem.BondType.SINGLE)
    return [tuple(ring) for ring in Chem.GetSymmSSSR(graph) if len(ring) <= 8]


def _conjugated_sites(
    structure: periodic_structure.PeriodicStructure, rings: list[tuple[int, ...]]
) -> set[int]:
    """Identify five- and six-membered rings that can retain a six-electron pi system."""
    sites: set[int] = set()
    for ring in rings:
        if len(ring) not in (5, 6):
            continue
        members = [(structure.atoms[i], structure.topology.coordination(i)) for i in ring]
        one_electron = sum(atom in ((6, 3), (7, 2)) for atom in members)
        two_electrons = sum(atom in ((7, 3), (8, 2), (16, 2)) for atom in members)
        if one_electron + two_electrons == len(ring) and one_electron + 2 * two_electrons == 6:
            sites.update(ring)
    return sites


def _cap_count(
    structure: periodic_structure.PeriodicStructure,
    termination: str,
    lengths: np.ndarray,
    conjugated: set[int],
) -> list[int]:
    """Estimate missing hydrogens for each edge, without assigning a periodic bond order."""
    bonds = structure.topology.bonds
    if termination == "hydrogen":
        return [1] * len(bonds)
    # These empirical lengths (angstrom) select candidate caps only. The
    # projected bond orders come from MolGR. A short contact must also have
    # spare valence on both ends, counting both images for a self bond.
    remaining = [_NEUTRAL_VALENCE.get(z, 0.0) for z in structure.atoms]
    contacts: dict[tuple[int, int], list[int]] = defaultdict(list)
    ring_neighbors: set[int] = set()
    triples: list[int] = []
    doubles: list[int] = []
    counts = []
    for k, bond in enumerate(bonds):
        order = bond.bond_order
        counts.append(int(order) if order in (1, 2, 3) else 1)
        i, j = bond.i, bond.j
        remaining[i] -= order
        remaining[j] -= order
        if order == 1:
            contacts[i, structure.atoms[j]].append(k)
            contacts[j, structure.atoms[i]].append(k)
            if i in conjugated:
                ring_neighbors.add(j)
            if j in conjugated:
                ring_neighbors.add(i)
    # In a polyyne both C-C distances can fall below the double-bond
    # threshold. Reserve valence for the much shorter link first. Share
    # each tier equally so atom ordering cannot break a symmetry.
    for k, (bond, length) in enumerate(zip(bonds, lengths, strict=True)):
        i, j = bond.i, bond.j
        if bond.bond_order != 1 or min(remaining[i], remaining[j]) < 1:
            continue
        # A thermally shortened inter-ring link can be shorter than a ring
        # bond. Keep the pi valence available to the intact rings. Explicit
        # multiple bonds have already been accounted for above.
        if i in conjugated or j in conjugated:
            continue
        a, b = structure.atoms[i], structure.atoms[j]
        limit = _DOUBLE_LIMITS.get((min(a, b), max(a, b)))
        if limit is None:
            continue
        # A vinylene bridge between intact pi systems needs two H per
        # severed end even in a starting geometry with equalized C-C lengths.
        if (
            a == b == 6
            and remaining[i] == remaining[j] == 1
            and i in ring_neighbors
            and j in ring_neighbors
            and length < limit + _LENGTH_GAP - _CUT_TOL
        ):
            doubles.append(k)
            continue
        # Compare the nearest alternative of the same element at each end.
        # A long contact cannot take valence from a clearly shorter one.
        alternatives = [
            min((lengths[m] for m in contacts[key] if m != k), default=float("inf"))
            for key in ((i, b), (j, a))
        ]
        gap = min(alternatives) - length
        if gap < -_LENGTH_GAP - _CUT_TOL:
            continue
        distinctly_shorter = gap > _LENGTH_GAP + _CUT_TOL
        allowance = _LENGTH_GAP if distinctly_shorter and all(map(isfinite, alternatives)) else 0
        # Nearly equal links straddling the length threshold must not
        # acquire an artificial single/triple alternation.
        if a == b == 6 and distinctly_shorter and length < _TRIPLE_CC_LIMIT + allowance - _CUT_TOL:
            triples.append(k)
        elif length < limit + allowance - _CUT_TOL:
            doubles.append(k)
    for candidates, extra in ((triples, 2), (doubles, 1)):
        if not candidates:
            continue
        demand = [0] * len(remaining)
        for k in candidates:
            demand[bonds[k].i] += 1
            demand[bonds[k].j] += 1
        available = [max(0, int(v / n)) if n else 0 for v, n in zip(remaining, demand, strict=True)]
        for k in candidates:
            i, j = bonds[k].i, bonds[k].j
            added = min(extra, available[i], available[j])
            counts[k] += added
            remaining[i] -= added
            remaining[j] -= added
    return counts


def exceeds_cluster_budget(
    structure: periodic_structure.PeriodicStructure,
    repeats: _Image,
    offsets: tuple[_Offset, ...],
    termination: str,
    max_atoms: int,
) -> bool:
    """Check a full rectangular expansion including both ends of every cut."""
    copies = prod(repeats)
    spare = max_atoms - copies * len(structure.atoms)
    if spare < 0:
        return True
    if termination == "none" or repeats == (1, 1, 1):
        return False
    # Each translated edge survives in the overlap of the original box and
    # its translation. Every missing copy leaves two ends, each with 1-3 H.
    for offset in offsets:
        _, crossings, _ = _lift(structure, offset)
        ends = [
            2 * (copies - prod(m - abs(d) for m, d in zip(repeats, shift, strict=True)))
            for shift in crossings
        ]
        total = sum(ends)
        if total > spare:
            return True
        if termination == "auto" and 3 * total > spare:
            rings = _local_rings(structure, crossings)
            counts = _cap_count(
                structure,
                termination,
                structure.bond_lengths.m_as("angstrom"),
                _conjugated_sites(structure, rings),
            )
            if sum(n * c for n, c in zip(ends, counts, strict=True)) > spare:
                return True
    return False


# A key consists of a source site and a translation of its unfolded cell.
_Key: TypeAlias = tuple[int, _Image]


def _neighbor_shells(
    structure: periodic_structure.PeriodicStructure,
    crossings: list[_Image],
    rings: list[tuple[int, ...]],
    depth: int,
    max_atoms: int,
) -> list[_Key]:
    """Grow whole bond neighborhoods, including intact rings and terminal atoms."""
    n = len(structure.atoms)
    neighbors: list[list[_Key]] = [[] for _ in range(n)]
    for bond, shift in zip(structure.periodic_bonds, crossings, strict=True):
        neighbors[bond.i].append((bond.j, shift))
        neighbors[bond.j].append((bond.i, _negative(shift)))
    # Expand through ring bonds without consuming another shell. This avoids
    # cutting through partially included aromatic rings and fused ring systems.
    together: list[set[int]] = [set() for _ in range(n)]
    for ring in rings:
        for i, j in pairwise((*ring, ring[0])):
            together[i].add(j)
            together[j].add(i)
    keys = [(i, _ZERO) for i in range(n)]
    present = set(keys)

    def include(i: int, tile: _Image) -> None:
        if (i, tile) not in present:
            if len(keys) >= max_atoms:
                raise ValueError(f"Bond neighborhood exceeds max_atoms={max_atoms}")
            present.add((i, tile))
            keys.append((i, tile))

    start = 0
    for _ in range(depth):
        stop = len(keys)
        for i, tile in keys[start:stop]:
            for j, shift in neighbors[i]:
                include(j, _add(tile, shift))
        start = stop
        # Complete each added group, including e.g. hydrogens and carbonyl
        # oxygens. Ring edges stay inside one unfolded tile.
        while stop < len(keys):
            i, tile = keys[stop]
            for j, shift in neighbors[i]:
                if len(neighbors[j]) == 1 or (shift == _ZERO and j in together[i]):
                    include(j, _add(tile, shift))
            stop += 1
    return keys


def _plan_caps(
    structure: periodic_structure.PeriodicStructure,
    keys: list[_Key],
    crossings: list[_Image],
    rings: list[tuple[int, ...]],
    termination: str,
    max_atoms: int,
) -> tuple[list[tuple[int, np.ndarray]], int]:
    """Locate each severed end, including cuts on a nonrectangular boundary."""
    if termination == "none" or not any(s != _ZERO for s in crossings):
        return [], 0
    vectors = structure.bond_vectors.m_as("angstrom")
    lengths = np.linalg.norm(vectors, axis=1)
    if not np.isfinite(lengths).all() or np.any(lengths <= 0):
        raise ValueError("Hydrogen termination requires finite nonzero bond lengths")
    bonds = structure.topology.bonds
    units = vectors / lengths[:, None]
    neighbors: list[list[np.ndarray]] = [[] for _ in structure.atoms]
    by_site: list[list[tuple[int, _Image]]] = [[] for _ in structure.atoms]
    for k, (i, tile) in enumerate(keys):
        by_site[i].append((k, tile))
    for bond, unit in zip(bonds, units, strict=True):
        neighbors[bond.i].append(unit)
        neighbors[bond.j].append(-unit)
    counts = _cap_count(structure, termination, lengths, _conjugated_sites(structure, rings))
    present = set(keys)
    caps: list[tuple[int, np.ndarray]] = []
    total = 0
    for k, (bond, shift) in enumerate(zip(bonds, crossings, strict=True)):
        for i, j, step, unit in (
            (bond.i, bond.j, shift, units[k]),
            (bond.j, bond.i, _negative(shift), -units[k]),
        ):
            parents = [p for p, tile in by_site[i] if (j, _add(tile, step)) not in present]
            if not parents:
                continue
            if termination == "auto" and bond.bond_order not in (1, 1.5, 2, 3):
                raise ValueError(
                    f"Unsupported bond order {bond.bond_order} for automatic termination"
                )
            total += len(parents) * counts[k]
            if len(keys) + total > max_atoms:
                raise ValueError(f"Hydrogen-terminated cluster exceeds max_atoms={max_atoms}")
            z = structure.atoms[i]
            if z not in (5, 6, 7, 8, 14, 15, 16):
                raise ValueError(f"Unsupported hydrogen termination on {pt.GetElementSymbol(z)}")
            distance = 1.09 if z == 6 else pt.GetRcovalent(z) + pt.GetRcovalent(1)
            offsets = distance * _directions(unit, neighbors[i], counts[k])
            caps.extend((parent, offsets) for parent in parents)
    return caps, total


def build_cluster(
    structure: periodic_structure.PeriodicStructure,
    repeats: _Image,
    offset: _Offset,
    termination: str,
    *,
    max_atoms: int,
    shell_depth: int | None = None,
) -> Cluster:
    """Tile odd numbers of images around the reference cell, then cap outer cuts."""
    if termination not in ("auto", "hydrogen", "none"):
        raise ValueError("termination must be 'auto', 'hydrogen' or 'none'")
    if isinstance(max_atoms, bool) or not isinstance(max_atoms, (int, np.integer)) or max_atoms < 1:
        raise ValueError("max_atoms must be a positive integer")
    if shell_depth is not None and (
        isinstance(shell_depth, bool)
        or not isinstance(shell_depth, (int, np.integer))
        or shell_depth < 1
    ):
        raise ValueError("shell_depth must be a positive integer")
    if len(repeats) != 3 or any(
        isinstance(m, bool) or not isinstance(m, (int, np.integer)) or m < 1 or m % 2 != 1
        for m in repeats
    ):
        raise ValueError("Expected three positive odd repeats")
    repeats = int(repeats[0]), int(repeats[1]), int(repeats[2])
    if any(m != 1 and not flag for m, flag in zip(repeats, _axes(structure), strict=True)):
        raise ValueError("A nonperiodic axis must have one repeat")
    n = len(structure.atoms)
    copies = prod(repeats)
    if n > max_atoms:
        raise ValueError(f"Source cell exceeds max_atoms={max_atoms}")
    if shell_depth is None and n * copies > max_atoms:
        raise ValueError(f"Cluster of {n * copies} real atoms exceeds max_atoms={max_atoms}")
    base, crossings, minimum = _lift(structure, offset)
    if any(m < needed for m, needed in zip(repeats, minimum, strict=True)):
        raise ValueError(f"Cluster cuts a central bond. Minimum repeats are {minimum}")
    rings = (
        _local_rings(structure, crossings)
        if shell_depth is not None or (termination == "auto" and minimum != (1, 1, 1))
        else []
    )
    if shell_depth is not None:
        keys = _neighbor_shells(structure, crossings, rings, shell_depth, max_atoms)
        center = tuple(range(n))
    else:
        a, b, c = (m // 2 for m in repeats)
        ranges = (range(-a, a + 1), range(-b, b + 1), range(-c, c + 1))
        keys = [(i, tile) for tile in product(*ranges) for i in range(n)]
        center = tuple(range((copies // 2) * n, (copies // 2 + 1) * n))
    caps, cap_count = _plan_caps(structure, keys, crossings, rings, termination, max_atoms)
    real = len(keys)
    sites = tuple(i for i, _ in keys)
    images = tuple(_add(tile, base[i]) for i, tile in keys)
    coordinates = np.empty((real + cap_count, 3))
    positions = structure.coords.m_as("angstrom")
    vectors = structure.cell.vectors.m_as("angstrom")
    coordinates[:real] = positions[list(sites)] + np.asarray(images, dtype=float) @ vectors

    cursor = real
    cap_parents: list[int] = []
    for parent, offsets in caps:
        end = cursor + len(offsets)
        coordinates[cursor:end] = coordinates[parent] + offsets
        cap_parents.extend([parent] * len(offsets))
        cursor = end
    if not np.isfinite(coordinates).all():
        raise ValueError("Periodic cluster coordinates must be finite")
    coordinates.setflags(write=False)
    symbols = structure.atom_symbols
    return Cluster(
        symbols=tuple(symbols[i] for i in sites) + ("H",) * cap_count,
        coords=coordinates,
        sites=sites + (-1,) * cap_count,
        images=images + (_ZERO,) * cap_count,
        center=center,
        cap_parents=tuple(cap_parents),
    )
