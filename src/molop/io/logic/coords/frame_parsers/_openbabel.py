"""Project plugin geometry and retain graph data only for formats that declare it."""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterator
from enum import Enum, auto
from math import isfinite
from typing import Any

import numpy as np
from openbabel import openbabel as ob
from openbabel import pybel
from rdkit import Chem

from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.codec_exceptions import ParseError
from molop.io.logic.coords._xyz_comment import xyz_state
from molop.io.logic.coords.frame_parsers._coords_extractors import (
    _DECLARED_GRAPH_OPS,
    _topology_payload,
)
from molop.structure.FormatConverter import omol_to_rdmol_by_graph
from molop.unit import atom_ureg


def plugin_molecules(infmt: str, text: str) -> Iterator[pybel.Molecule]:
    """Read all records from a decoded document using the same plugin as readfile."""
    conversion = ob.OBConversion()
    if not conversion.SetInFormat(infmt):
        raise ParseError(f"Open Babel input plugin {infmt!r} is unavailable")
    molecule = ob.OBMol()
    found = conversion.ReadString(molecule, text)
    while found:
        yield pybel.Molecule(molecule)
        molecule = ob.OBMol()
        found = conversion.Read(molecule)


def _best_effort_charge(mol: pybel.Molecule) -> int:
    for attr in ("charge", "formalcharge"):
        if hasattr(mol, attr):
            try:
                return int(getattr(mol, attr))
            except (TypeError, ValueError):
                pass
    try:
        return int(mol.OBMol.GetTotalCharge())
    except Exception:
        return 0


def _best_effort_multiplicity(mol: pybel.Molecule) -> int:
    for attr in ("spin", "multiplicity"):
        if hasattr(mol, attr):
            try:
                value = int(getattr(mol, attr))
                if value:
                    return value
            except (TypeError, ValueError):
                pass
    try:
        value = int(mol.OBMol.GetTotalSpinMultiplicity())
        if value:
            return value
    except Exception:
        pass
    return 1


class OpenBabelFrameParsePhase(Enum):
    GEOMETRY = auto()
    STATE = auto()
    DONE = auto()


def extract_openbabel_frame(
    mol: pybel.Molecule,
    payload: dict[str, Any] | None = None,
) -> ModelParseResult:
    phase = OpenBabelFrameParsePhase.GEOMETRY
    result = ModelParseResult()
    while phase is not OpenBabelFrameParsePhase.DONE:
        if phase is OpenBabelFrameParsePhase.GEOMETRY:
            # pybel builds all Atom wrappers on every access to mol.atoms.
            source_atoms = mol.atoms
            atoms = [atom.atomicnum for atom in source_atoms]
            coords = np.asarray([atom.coords for atom in source_atoms], dtype=float)
            if not atoms or not np.isfinite(coords).all():
                raise ParseError("Open Babel returned empty or non-finite coordinates.")
            if payload is not None:
                if payload["atoms"] != atoms:
                    raise ParseError("Open Babel returned inconsistent XYZ elements.")
                coords = payload["coords"].m_as("angstrom")
            result.update({"atoms": atoms, "coords": coords * atom_ureg.angstrom})
            phase = OpenBabelFrameParsePhase.STATE
        elif phase is OpenBabelFrameParsePhase.STATE:
            if payload is not None and xyz_state(payload["comment"]):
                charge, multiplicity = payload["charge"], payload["multiplicity"]
            else:
                charge = _best_effort_charge(mol)
                multiplicity = _best_effort_multiplicity(mol)
            result.update({"charge": charge, "multiplicity": multiplicity})
            phase = OpenBabelFrameParsePhase.DONE
        else:
            raise AssertionError(f"Unexpected Open Babel frame phase {phase!r}")
    return result


def extract_inchi_frame(molecule: pybel.Molecule | str) -> ModelParseResult:
    """Depict the selected InChI graph, using RDKit when the plugin is absent."""
    from rdkit.Chem.rdDepictor import Compute2DCoords

    graph = (
        Chem.MolFromInchi(molecule, removeHs=False)
        if isinstance(molecule, str)
        else omol_to_rdmol_by_graph(molecule)
    )
    if graph is None or not graph.GetNumAtoms():
        raise ParseError("Cannot represent the InChI graph")
    Compute2DCoords(graph)
    return ModelParseResult(_topology_payload(graph))


def valid_pdb_coordinates(row: str) -> bool:
    try:
        return len(row.rstrip("\r\n")) >= 54 and all(
            isfinite(float(row[pos : pos + 8])) for pos in (30, 38, 46)
        )
    except ValueError:
        return False


def _pdb_charges(atoms: list[str]) -> list[int]:
    charges = []
    for row in atoms:
        token = row[78:80].strip()
        if not token:
            charges.append(0)
            continue
        if token[-1] in "+-":
            token = token[-1] + token[:-1]
        try:
            charges.append(int(token))
        except ValueError as exc:
            raise ParseError("Invalid PDB atomic charge in columns 79–80") from exc
    return charges


def _pdb_bonds(atoms: list[str], connections: list[str]) -> dict[tuple[int, int], int]:
    # CONECT uses atom serials, not positions in the file. A reciprocal
    # record repeats a bond. Repeated targets on the same side encode order.
    try:
        indices = {int(row[6:11]): i for i, row in enumerate(atoms)}
        if len(indices) != len(atoms):
            raise ParseError("Duplicate PDB atom serial in a model with CONECT")
        counts: Counter[tuple[int, int]] = Counter()
        for row in connections:
            first = indices[int(row[6:11])]
            for start in range(11, 31, 5):
                if value := row[start : start + 5].strip():
                    second = indices[int(value)]
                    if first == second:
                        raise ParseError("PDB CONECT references the same atom twice")
                    counts[first, second] += 1
    except ParseError:
        raise
    except (KeyError, ValueError) as exc:
        raise ParseError("Invalid atom serial in PDB CONECT") from exc
    bonds: dict[tuple[int, int], int] = {}
    for (first, second), order in counts.items():
        pair = min(first, second), max(first, second)
        if order > 4:
            raise ParseError("Unsupported PDB CONECT bond order")
        bonds[pair] = max(order, bonds.get(pair, 0))
    return bonds


def extract_pdb_frame(atoms: list[str], connections: list[list[str]]) -> ModelParseResult:
    # Even with CONECT present the plugin can add bonds from interatomic
    # distances and change single bonds to double. Read only its atom table.
    if not all(map(valid_pdb_coordinates, atoms)):
        raise ParseError("Invalid PDB coordinates")
    try:
        molecule = pybel.readstring("pdb", "".join(atoms), opt={"b": None})
    except (OSError, ValueError) as exc:
        raise ParseError("Invalid PDB atom record") from exc
    if molecule.OBMol.NumAtoms() != len(atoms):
        raise ParseError("Open Babel did not read the complete PDB atom table")
    charges = _pdb_charges(atoms)
    bonds: dict[tuple[int, int], int] = {}
    for table in connections:
        if table:
            for pair, order in _pdb_bonds(atoms, table).items():
                if bonds.setdefault(pair, order) != order:
                    raise ParseError("Conflicting model and shared PDB CONECT bond orders")
    if not bonds:
        result = extract_openbabel_frame(molecule)
        if any(charges):
            result.update({"formal_charges": charges, "charge": sum(charges)})
        return result

    editable = Chem.RWMol()
    conformer = Chem.Conformer(len(atoms))
    for index, atom in enumerate(ob.OBMolAtomIter(molecule.OBMol)):
        site = Chem.Atom(atom.GetAtomicNum())
        site.SetFormalCharge(charges[index])
        site.SetIsotope(atom.GetIsotope())
        editable.AddAtom(site)
        conformer.SetAtomPosition(index, (atom.GetX(), atom.GetY(), atom.GetZ()))
    for (first, second), order in bonds.items():
        editable.AddBond(first, second, Chem.BondType.values[order])
    editable.AddConformer(conformer)
    graph = editable.GetMol()
    if Chem.SanitizeMol(graph, sanitizeOps=_DECLARED_GRAPH_OPS, catchErrors=True):
        raise ParseError("Invalid valence in PDB CONECT graph")
    # Keep stereochemistry encoded by the positions of explicitly linked
    # atoms. This operation neither infers edges nor changes their orders.
    Chem.AssignStereochemistryFrom3D(graph)
    return ModelParseResult(_topology_payload(graph))


def _mol2_sections(text: str) -> dict[str, list[str]]:
    sections: dict[str, list[str]] = {}
    name = ""
    for line in text.splitlines():
        if line.upper().startswith("@<TRIPOS>"):
            name = line[9:].strip().upper()
            if name in {"ATOM", "BOND", "MOLECULE"} and name in sections:
                raise ParseError(f"Duplicate MOL2 {name} section")
            sections.setdefault(name, [])
        elif name and not line.startswith("#") and (line.strip() or name == "MOLECULE"):
            sections[name].append(line)
    return sections


def _mol2_charges(rows: list[str], indices: dict[int, int]) -> dict[int, int]:
    charges: dict[int, int] = {}
    entries = iter(rows)
    for header in entries:
        site, count = map(int, header.split())
        index = indices[site]
        if not 0 <= count <= len(rows):
            raise ParseError("Invalid MOL2 UNITY_ATOM_ATTR count")
        for _ in range(count):
            name, *values = next(entries).split()
            if name.lower() == "charge":
                (value,) = values
                charge = int(value)
                if not -128 <= charge <= 127 or charges.setdefault(index, charge) != charge:
                    raise ParseError("Invalid MOL2 UNITY charge")
    return charges


_MOL2_ORDERS = {
    "1": Chem.BondType.SINGLE,
    "2": Chem.BondType.DOUBLE,
    "3": Chem.BondType.TRIPLE,
    "4": Chem.BondType.QUADRUPLE,
    "am": Chem.BondType.SINGLE,
    "0": Chem.BondType.UNSPECIFIED,
    "un": Chem.BondType.UNSPECIFIED,
    "du": Chem.BondType.UNSPECIFIED,
}


def _restore_mol2_atoms(graph: Chem.Mol) -> None:
    # The Open Babel bridge fixes its H counts on every atom. Keep normal
    # valence-derived hydrogens implicit, including on Kekulé ring atoms.
    for atom in graph.GetAtoms():
        atom.SetIsAromatic(any(b.GetIsAromatic() for b in atom.GetBonds()))
        count = atom.GetNumExplicitHs()
        if not count:
            continue
        atom.SetNumExplicitHs(0)
        atom.SetNoImplicit(False)
        atom.UpdatePropertyCache(strict=False)
        if atom.GetNumImplicitHs() != count:
            atom.SetNumExplicitHs(count)
            atom.SetNoImplicit(True)
    if Chem.SanitizeMol(graph, sanitizeOps=_DECLARED_GRAPH_OPS, catchErrors=True):
        raise ParseError("Invalid valence in MOL2 connection table")


def extract_mol2_frame(text: str) -> ModelParseResult:
    """Validate the declared table and normalize arbitrary atom IDs for Open Babel."""
    sections = _mol2_sections(text)
    atoms = sections.get("ATOM", [])
    bonds = sections.get("BOND", [])
    try:
        header = sections["MOLECULE"]
        counts = header[1].split()
        n_atoms = int(counts[0])
        n_bonds = int(counts[1]) if len(counts) > 1 else len(bonds)
        if not n_atoms or n_atoms != len(atoms) or n_bonds != len(bonds):
            raise ParseError("MOL2 atom or bond count does not match the supplied table")
        indices: dict[int, int] = {}
        for index, row in enumerate(atoms, 1):
            tokens = row.split()
            serial = int(tokens[0])
            if (
                serial in indices
                or len(tokens) < 6
                or not all(isfinite(float(value)) for value in tokens[2:5])
            ):
                raise ParseError("Invalid or duplicate MOL2 atom")
            indices[serial] = index
            atoms[index - 1] = " ".join([str(index), *tokens[1:]])
        charges = _mol2_charges(sections.get("UNITY_ATOM_ATTR", []), indices)
        seen: set[tuple[int, int]] = set()
        edges: list[tuple[int, int, str]] = []
        for row in bonds:
            _, left, right, kind, *_ = row.split()
            first, second = indices[int(left)], indices[int(right)]
            pair = min(first, second), max(first, second)
            if first == second or pair in seen:
                raise ParseError("Invalid or duplicate MOL2 bond")
            seen.add(pair)
            kind = kind.lower()
            if kind == "nc":
                continue
            if kind != "ar" and kind not in _MOL2_ORDERS:
                raise ParseError(f"Unsupported MOL2 bond type {kind!r}")
            edges.append((first, second, kind))
    except ParseError:
        raise
    except (IndexError, KeyError, StopIteration, ValueError) as exc:
        raise ParseError("Invalid MOL2 atom, bond or charge data") from exc

    # The optional ATOM charge column is a partial charge. Only UNITY
    # charges and atom types convey formal charges to the MOL2 plugin.
    header[1] = f"{n_atoms} {len(edges)} 0 0 0"
    rows = ["@<TRIPOS>MOLECULE", *header, "@<TRIPOS>ATOM", *atoms]
    if charges:
        rows.append("@<TRIPOS>UNITY_ATOM_ATTR")
        rows.extend(f"{site} 1\ncharge {value}" for site, value in charges.items())
    rows.append("@<TRIPOS>BOND")
    rows.extend(f"{i} {a} {b} {kind}" for i, (a, b, kind) in enumerate(edges, 1))
    rows.append("")
    try:
        molecule = pybel.readstring("mol2", "\n".join(rows))
    except OSError as exc:
        raise ParseError("Invalid MOL2 document") from exc
    if molecule.OBMol.NumAtoms() != n_atoms:
        raise ParseError("Open Babel did not read the complete MOL2 atom table")
    if len(counts) == 1 and "BOND" not in sections:
        # Both num_bonds and the BOND section are optional. With neither,
        # disconnected atoms and an omitted connection table are ambiguous.
        result = extract_openbabel_frame(molecule)
        if charges:
            values = [charges.get(i, 0) for i in range(1, n_atoms + 1)]
            result.update({"formal_charges": values, "charge": sum(values)})
        return result
    graph = omol_to_rdmol_by_graph(molecule)
    if graph is None or graph.GetNumAtoms() != n_atoms or graph.GetNumBonds() != len(edges):
        raise ParseError("Open Babel did not preserve the MOL2 graph")
    if any(graph.GetAtomWithIdx(i - 1).GetFormalCharge() != q for i, q in charges.items()):
        raise ParseError("Open Babel did not preserve the MOL2 formal charges")
    for a, b, kind in edges:
        bond = graph.GetBondBetweenAtoms(a - 1, b - 1)
        if bond is None:
            raise ParseError("Open Babel did not preserve the MOL2 connectivity")
        if kind in _MOL2_ORDERS:
            # Sanitization can aromatize a literal alternating ring. Use the
            # original pair and order even if the plugin chose another form.
            bond.SetIsAromatic(False)
            bond.SetBondType(_MOL2_ORDERS[kind])
            continue
        # Acyclic 'ar' also marks delocalized bonds such as those in
        # carboxylates. In a ring an unresolved H/charge can instead
        # cause the backend to silently turn an aromatic ring aliphatic.
        if bond.IsInRing() and not bond.GetIsAromatic():
            raise ParseError(
                "Cannot preserve the MOL2 aromatic ring. Provide explicit hydrogens "
                "and formal charges to disambiguate its valence."
            )
    _restore_mol2_atoms(graph)
    return ModelParseResult(_topology_payload(graph))
