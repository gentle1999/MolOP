"""Project the central sites of a finite RDKit graph onto the source lattice."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from itertools import pairwise
from typing import TYPE_CHECKING, TypeAlias

import numpy as np
from molgr.utils.converter import get_atom_unpaired_electrons
from rdkit import Chem

from molop.io.base_models.data_classes.periodic_topology import PeriodicBond
from molop.structure.topology_reconstruction import is_suspicious_graph
from molop.structure.utils import pt
from molop.utils.consts import NON_METAL_DICT


if TYPE_CHECKING:
    from molop.io.base_models.data_classes.periodic_structure import PeriodicStructure

    from .cluster import Cluster


_Shift: TypeAlias = tuple[int, int, int]
_Neighbors: TypeAlias = dict[tuple[int, _Shift], float]
# MolGR's Python backend can round Cartesian coordinates to five decimals.
MAPPING_ATOL = 1e-5
_LENGTH_GAP = 0.05 + MAPPING_ATOL
_ORDERS = {
    Chem.BondType.SINGLE: 1.0,
    Chem.BondType.DOUBLE: 2.0,
    Chem.BondType.TRIPLE: 3.0,
    Chem.BondType.AROMATIC: 1.5,
}
# Index by the number of electrons on a site. Zero represents a bare proton.
_VALENCES = ((0,),) + tuple(tuple(v for v in pt.GetValenceList(z) if v >= 0) for z in range(1, 119))
# Every accepted neighbor contributes at least one unit in the Kekule graph.
MAX_COORDINATION = max(v for allowed in _VALENCES for v in allowed)


@dataclass(frozen=True, slots=True)
class Projection:
    """A candidate in source site order, with reasons to withhold acceptance."""

    bonds: tuple[PeriodicBond, ...]
    formal_charges: tuple[int, ...]
    radicals: tuple[int, ...]
    issues: tuple[str, ...]


def _integer(value: object) -> bool:
    return isinstance(value, (int, np.integer)) and not isinstance(value, bool)


def _unpaired(atom: Chem.Atom, issues: list[str]) -> int:
    # MolGR stores local metal spins in an atom property. Keep an inspectable
    # candidate even if that property is unreadable.
    try:
        return get_atom_unpaired_electrons(atom)
    except (RuntimeError, TypeError, ValueError, OverflowError):
        issues.append(f"chemistry: invalid spin metadata on cluster atom {atom.GetIdx()}")
        return atom.GetNumRadicalElectrons()


def _mapping_error(structure: PeriodicStructure, cluster: Cluster, mol: Chem.Mol) -> str | None:
    """Establish an index-preserving map before looking up any graph attributes."""
    n, size = len(structure.atoms), len(cluster.symbols)
    if mol.GetNumAtoms() != size:
        return "MolGR changed the cluster atom count"
    if (
        len(cluster.sites) != size
        or len(cluster.images) != size
        or cluster.coords.shape != (size, 3)
    ):
        return "cluster arrays disagree on the atom count"
    if len(cluster.center) != n or any(
        not _integer(k) or not 0 <= k < size or cluster.sites[k] != i
        for i, k in enumerate(cluster.center)
    ):
        return "central indices do not match the source site order"
    if mol.GetNumConformers() != 1:
        return "expected one RDKit conformer to check the coordinate mapping"
    observed = mol.GetConformer().GetPositions()
    if not np.isfinite(cluster.coords).all() or not np.allclose(
        observed, cluster.coords, rtol=0, atol=MAPPING_ATOL
    ):
        return "MolGR changed the coordinates or atom order"
    if tuple(a.GetSymbol() for a in mol.GetAtoms()) != cluster.symbols:
        return "MolGR changed the elements or atom order"

    occupied = set()
    symbols = structure.atom_symbols
    axes = structure.pbc or (False, False, False)
    real_count = size - cluster.cap_count
    if cluster.cap_parents and (
        len(cluster.cap_parents) != cluster.cap_count
        or any(not _integer(k) or not 0 <= k < real_count for k in cluster.cap_parents)
    ):
        return "inconsistent cap parent indices"
    for k, (i, shift) in enumerate(zip(cluster.sites, cluster.images, strict=True)):
        if not _integer(i) or not -1 <= i < n:
            return f"invalid site index for cluster atom {k}"
        if k >= real_count:
            if i != -1 or cluster.symbols[k] != "H":
                return f"expected a hydrogen cap at cluster atom {k}"
            continue
        if i == -1:
            return "caps must follow all real sites"
        if cluster.symbols[k] != symbols[i]:
            return f"cluster element at atom {k} does not match site {i}"
        if (
            not isinstance(shift, tuple)
            or len(shift) != 3
            or any(
                not _integer(t) or (t and not periodic)
                for t, periodic in zip(shift, axes, strict=True)
            )
        ):
            return f"invalid image translation for cluster atom {k}"
        if (i, shift) in occupied:
            return f"duplicate image of site {i} at {shift}"
        occupied.add((i, shift))
    sites = np.asarray(cluster.sites[:real_count])
    expected = structure.coords.m_as("angstrom")[sites] + np.asarray(
        cluster.images[:real_count], dtype=float
    ) @ structure.cell.vectors.m_as("angstrom")
    if not np.allclose(expected, cluster.coords[:real_count], atol=MAPPING_ATOL, rtol=0):
        return "cluster coordinates do not match source sites and image translations"
    return None


def _cut_sites(structure: PeriodicStructure, cluster: Cluster) -> set[int]:
    """Identify truncated sites from the supplied scaffold before checking MolGR's bonds."""
    available = set(zip(cluster.sites, cluster.images, strict=True))
    cut = set()
    for k, (site, origin) in enumerate(zip(cluster.sites, cluster.images, strict=True)):
        if site < 0:
            continue
        for edge in structure.topology.neighbors(site):
            shift = edge.image_shift
            target = origin[0] + shift[0], origin[1] + shift[1], origin[2] + shift[2]
            if (edge.j, target) not in available:
                cut.add(k)
                break
    return cut


def _check_caps(cluster: Cluster, mol: Chem.Mol, cut: set[int], issues: list[str]) -> None:
    first = len(cluster.sites) - cluster.cap_count
    for index, k in enumerate(range(first, len(cluster.sites))):
        atom = mol.GetAtomWithIdx(k)
        if atom.GetFormalCharge() or atom.GetNumRadicalElectrons() or atom.GetNumExplicitHs():
            issues.append(
                f"chemistry: cap {k} must be neutral with no radicals or hidden hydrogens"
            )
        bonds = atom.GetBonds()
        if (
            len(bonds) != 1
            or bonds[0].GetBondType() != Chem.BondType.SINGLE
            or bonds[0].GetIsAromatic()
        ):
            issues.append(f"chemistry: cap {k} requires exactly one single bond")
            continue
        parent = bonds[0].GetOtherAtomIdx(k)
        if parent not in cut or (cluster.cap_parents and parent != cluster.cap_parents[index]):
            issues.append(f"periodicity: cap {k} is not bonded to its expected cut-site parent")


def _neighbors(
    cluster: Cluster,
    atom: Chem.Atom,
    linkers: dict[int, float],
    issues: list[str],
) -> _Neighbors:
    """Express a local graph using relative images of the original unwrapped sites."""
    k = atom.GetIdx()
    origin = cluster.images[k]
    site = cluster.sites[k]
    result: _Neighbors = {}
    for bond in atom.GetBonds():
        other = bond.GetOtherAtomIdx(k)
        j = cluster.sites[other]
        if j < 0:
            location = "central" if cluster.center[site] == k else "internal"
            issues.append(f"periodicity: {location} site {site} is bonded to a cap")
            continue
        target = cluster.images[other]
        shift = (target[0] - origin[0], target[1] - origin[1], target[2] - origin[2])
        kind = bond.GetBondType()
        if kind not in _ORDERS:
            issues.append(f"chemistry: unsupported {kind} bond between sites {site} and {j}")
            continue
        if (j, shift) in result:
            issues.append(f"periodicity: duplicate bond from site {site} to {j} at {shift}")
        order = 1.5 if bond.GetIsAromatic() else _ORDERS[kind]
        result[j, shift] = linkers.get(bond.GetIdx(), order)
    return result


def _center_bonds(
    structure: PeriodicStructure,
    rows: list[_Neighbors],
    issues: list[str],
) -> tuple[PeriodicBond, ...]:
    bonds: dict[tuple[int, int, _Shift], PeriodicBond] = {}
    for i, row in enumerate(rows):
        expected = {(e.j, e.image_shift): e.bond_order for e in structure.topology.neighbors(i)}
        missing, extra = expected.keys() - row.keys(), row.keys() - expected.keys()
        if missing:
            issues.append(f"periodicity: site {i} is missing {len(missing)} expected bond(s)")
        if extra:
            issues.append(f"periodicity: site {i} has {len(extra)} extra bond(s)")
        for (j, shift), order in row.items():
            edge = PeriodicBond(i=i, j=j, image_shift=shift, bond_order=order).canonical()
            key = edge.i, edge.j, edge.image_shift
            # A self-image edge has two distinct neighbors at +T and -T.
            # On a conflict keep the canonical direction as a diagnostic candidate.
            if key in bonds and key != (i, j, shift):
                continue
            bonds[key] = edge
            reverse = rows[j].get((i, (-shift[0], -shift[1], -shift[2])))
            if reverse is None:
                issues.append(f"periodicity: missing reverse image of bond {key}")
            elif reverse != order:
                issues.append(f"periodicity: conflicting bond orders for reverse images of {key}")
            # A geometry-derived single bond only specifies adjacency.
            prior = expected.get((j, shift), 1.0)
            if prior != 1.0 and order != prior:
                issues.append(
                    f"chemistry: bond order {order} for {key} disagrees with supplied {prior}"
                )
    return tuple(bonds[key] for key in sorted(bonds))


def _check_equivalent_sites(
    cluster: Cluster,
    mol: Chem.Mol,
    cut: set[int],
    rows: list[_Neighbors],
    charges: tuple[int, ...],
    radicals: tuple[int, ...],
    linkers: dict[int, float],
    issues: list[str],
) -> None:
    for k, site in enumerate(cluster.sites):
        if site < 0 or k == cluster.center[site] or k in cut:
            continue
        atom = mol.GetAtomWithIdx(k)
        if atom.GetNumExplicitHs():
            issues.append(f"chemistry: internal image of site {site} has unindexed hydrogens")
        if atom.GetFormalCharge() != charges[site] or _unpaired(atom, issues) != radicals[site]:
            issues.append(
                f"periodicity: internal images of site {site} disagree on charge or radicals"
            )
        if _neighbors(cluster, atom, linkers, issues) != rows[site]:
            issues.append(
                f"periodicity: internal images of site {site} disagree on connectivity or bond order"
            )


def _translated_sites(structure: PeriodicStructure) -> list[int]:
    """Recognize repeated local environments inside a supplied supercell.

    Use oriented neighbor vectors so only translations, including the
    different images of one unwrapped input, can match. Keep independent
    components separate. The labels are used for consistency checks only.
    """
    rows: list[list[tuple[int, float, float, float]]] = [[] for _ in structure.atoms]
    for bond, vector in zip(structure.periodic_bonds, structure.bond_vectors.m, strict=True):
        i, j = bond.i, bond.j
        x, y, z = np.round(vector, 5)
        rows[i].append((structure.atoms[j], x, y, z))
        rows[j].append((structure.atoms[i], -x, -y, -z))
    labels = list(range(len(rows)))
    for component in structure.topology.components:
        if not component.dimensionality:
            continue
        representatives: dict[tuple, int] = {}
        for i in component.atom_indices:
            key = structure.atoms[i], tuple(sorted(rows[i]))
            labels[i] = representatives.setdefault(key, i)
    return labels


def _check_lengths(
    structure: PeriodicStructure, bonds: tuple[PeriodicBond, ...], issues: list[str]
) -> None:
    positions = structure.coords.m_as("angstrom")
    cell = structure.cell.vectors.m_as("angstrom")
    labels = _translated_sites(structure)

    def pair_of(bond: PeriodicBond) -> tuple[int, int]:
        i, j = labels[bond.i], labels[bond.j]
        return (i, j) if i <= j else (j, i)

    lengths: dict[tuple[int, int], dict[float, list[float]]] = {}
    for bond in bonds:
        i, j = bond.i, bond.j
        d = float(np.linalg.norm(positions[j] - positions[i] + np.asarray(bond.image_shift) @ cell))
        a, b = structure.atoms[i], structure.atoms[j]
        # Broad bounds rule out gross clashes and stretched contacts. An
        # absolute length alone does not select between single and double.
        nominal = pt.GetRcovalent(a) + pt.GetRcovalent(b)
        if not 0.65 * nominal <= d <= 1.35 * nominal:
            issues.append(
                f"chemistry: implausible bond length {d:.3f} angstrom between sites {i} and {j}"
            )
        lengths.setdefault(pair_of(bond), {}).setdefault(bond.bond_order, []).append(d)

    # Only compare the same two crystallographic sites. For example the
    # 1.34/1.46 angstrom contacts of polyacetylene can be interchanged by
    # termination while both carbon valences remain perfectly satisfied.
    specified = {pair_of(b) for b in structure.periodic_bonds if b.bond_order != 1.0}
    for pair, by_order in lengths.items():
        if pair not in specified:
            # The two sites can be coplanar with every possible cutting
            # plane along an oblique lattice axis. A single termination
            # then selects an arbitrary phase of an equal-length chain.
            ordered = sorted((d, order) for order, values in by_order.items() for d in values)
            for (d1, first), (d2, second) in pairwise(ordered):
                tolerance = _LENGTH_GAP if abs(first - second) == 2 else MAPPING_ATOL
                if first != second and d2 - d1 <= tolerance:
                    issues.append(
                        f"chemistry: ambiguous orders on similar-length images of sites {pair}"
                    )
                    break
            # A short and a long link in a two-coordinate carbon chain
            # can both be capped as doubles and consistently yield 2/2.
            doubles = by_order.get(2.0, [])
            if (
                len(doubles) > 1
                and max(doubles) - min(doubles) > _LENGTH_GAP
                and all(structure.atoms[k] == 6 for k in pair)
            ):
                issues.append(
                    f"chemistry: unequal carbon links both assigned double at sites {pair}"
                )
        shortest = float("inf")
        for order in sorted(by_order):
            distances = by_order[order]
            if max(distances) > shortest + _LENGTH_GAP:
                issues.append(
                    f"chemistry: bond order inversion for sites {pair}, higher order on the longer image bond"
                )
                break
            shortest = min(shortest, min(distances))


def _pore_linkers(
    structure: PeriodicStructure, cluster: Cluster, mol: Chem.Mol, kekule: Chem.Mol
) -> dict[int, float]:
    """Keep local aromatic rings distinct from bonds around a framework pore.

    In an extended sheet a vinylene link can be aromatic on the perimeter
    of a closed pore but single/double at an open boundary of the same
    cluster. Use the finite graph's Kekule orders on those links. Require
    agreement across copies and cuts exactly as for other bond orders.
    """
    network = {
        i
        for component in structure.topology.components
        if component.dimensionality >= 2
        for i in component.atom_indices
    }
    if not network:
        return {}
    rings = kekule.GetRingInfo().AtomRings()
    # Only normalize a vinylene bridge between distinct aromatic rings.
    # Keep other macrocycles and all bonds inside smaller rings untouched.
    local: dict[int, set[int]] = defaultdict(set)
    for index, ring in enumerate(rings):
        if len(ring) in (5, 6) and all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
            for i in ring:
                local[i].add(index)
    protected = {i for ring in rings if len(ring) < 12 for i in ring}

    def vinylene_carbon(i: int) -> bool:
        if i in protected or cluster.sites[i] not in network:
            return False
        atom = mol.GetAtomWithIdx(i)
        return (
            atom.GetAtomicNum() == 6
            and atom.GetDegree() == 3
            and any(n.GetAtomicNum() == 1 for n in atom.GetNeighbors())
        )

    orders = {}
    for ring in rings:
        if len(ring) < 12:
            continue
        cycle = (*ring, *ring[:3])
        for start, left in enumerate(ring):
            if left not in local:
                continue
            i, j, right = cycle[start + 1 : start + 4]
            if right not in local or not local[left].isdisjoint(local[right]):
                continue
            if not (vinylene_carbon(i) and vinylene_carbon(j)):
                continue
            bonds = [mol.GetBondBetweenAtoms(a, b) for a, b in pairwise((left, i, j, right))]
            if all(b.GetIsAromatic() for b in bonds):
                for bond in bonds:
                    k = bond.GetIdx()
                    orders[k] = kekule.GetBondWithIdx(k).GetBondTypeAsDouble()
    return orders


def _check_valence(
    cluster: Cluster, mol: Chem.Mol, radicals: tuple[int, ...], issues: list[str]
) -> Chem.Mol | None:
    # Count explicit bonds in a private Kekule form. Summing aromatic orders
    # directly would give e.g. 4.5 at a fused carbon or 3 at a furan oxygen.
    graph = Chem.Mol(mol)
    try:
        graph.UpdatePropertyCache(strict=False)
        if any(b.GetIsAromatic() for b in graph.GetBonds()):
            Chem.Kekulize(graph, clearAromaticFlags=True)
    except (RuntimeError, ValueError) as exc:
        issues.append(f"chemistry: cannot verify valence or aromaticity ({exc})")
        return None
    for i, k in enumerate(cluster.center):
        atom = graph.GetAtomWithIdx(int(k))
        z, charge = atom.GetAtomicNum(), atom.GetFormalCharge()
        if atom.GetNumImplicitHs() or atom.GetNumExplicitHs():
            issues.append(f"chemistry: site {i} has implicit or unindexed hydrogens")
        if z not in NON_METAL_DICT and atom.GetDegree():
            issues.append(
                f"chemistry: metal coordination at site {i} is not represented by periodic bond orders"
            )
            continue
        if any(b.GetBondType() not in _ORDERS for b in atom.GetBonds()):
            continue
        # Charged main-group atoms are checked against the valence list of
        # the isoelectronic element, including zero for a bare proton.
        electrons = z - charge
        allowed = _VALENCES[electrons] if 0 <= electrons < len(_VALENCES) else ()
        valence = sum(_ORDERS[b.GetBondType()] for b in atom.GetBonds())
        if not 0 <= radicals[i] <= electrons <= 118 or valence + radicals[i] not in allowed:
            issues.append(
                f"chemistry: invalid valence at site {i} ({atom.GetSymbol()}, "
                f"bond sum {valence:g}, charge {charge}, radicals {radicals[i]})"
            )
    return graph


def project_center(
    structure: PeriodicStructure,
    cluster: Cluster,
    mol: Chem.Mol,
    *,
    total_charge: int = 0,
    spin_multiplicity: int = 1,
) -> Projection:
    """Project a finite graph and independently check it against the periodic scaffold.

    Charges and spin refer to one unit cell. Only a failed index mapping prevents
    projection. Other inconsistencies leave a candidate for diagnostic inspection.
    """
    error = _mapping_error(structure, cluster, mol)
    if error:
        return Projection((), (), (), (f"mapping: {error}",))

    issues: list[str] = []
    if is_suspicious_graph(mol):
        issues.append("chemistry: MolGR reported a suspicious reconstruction")
    centers = [mol.GetAtomWithIdx(int(k)) for k in cluster.center]
    charges = tuple(atom.GetFormalCharge() for atom in centers)
    radicals = tuple(_unpaired(atom, issues) for atom in centers)
    if sum(charges) != total_charge:
        issues.append(
            f"chemistry: unit-cell charge {sum(charges)} differs from requested {total_charge}"
        )
    if sum(radicals) != spin_multiplicity - 1:
        issues.append(
            f"chemistry: {sum(radicals)} unit-cell radicals disagree with spin multiplicity {spin_multiplicity}"
        )
    kekule = _check_valence(cluster, mol, radicals, issues)
    linkers = {} if kekule is None else _pore_linkers(structure, cluster, mol, kekule)
    rows = [_neighbors(cluster, atom, linkers, issues) for atom in centers]
    bonds = _center_bonds(structure, rows, issues)
    cut = _cut_sites(structure, cluster)
    _check_caps(cluster, mol, cut, issues)
    _check_equivalent_sites(cluster, mol, cut, rows, charges, radicals, linkers, issues)
    _check_lengths(structure, bonds, issues)
    return Projection(bonds, charges, radicals, tuple(dict.fromkeys(issues)))
