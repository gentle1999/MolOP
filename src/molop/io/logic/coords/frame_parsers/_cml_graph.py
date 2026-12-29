"""Read geometry and declared connectivity from the same ordered CML atom table."""

from __future__ import annotations

from math import isfinite
from typing import Any
from xml.etree import ElementTree as ET

import numpy as np
from rdkit import Chem

from molop.io.codec_exceptions import ParseError
from molop.io.logic.coords.frame_parsers._cml_tables import crystal_cell, entries
from molop.io.logic.coords.frame_parsers._coords_extractors import (
    _DECLARED_GRAPH_OPS,
    topology_fields,
)
from molop.structure.serialization import (
    COORDINATION_STEREO_FIELD,
    EXPLICIT_H_FIELD,
    restore_explicit_hydrogens,
    restore_stereo_record,
    stereo_record,
)
from molop.structure.topology import record_coupled_spin
from molop.structure.utils import atomic_number
from molop.unit import atom_ureg


_WEDGES = {"W": Chem.BondDir.BEGINWEDGE, "H": Chem.BondDir.BEGINDASH}
_ORDERS = {
    "0": Chem.BondType.ZERO,
    "1": Chem.BondType.SINGLE,
    "S": Chem.BondType.SINGLE,
    "2": Chem.BondType.DOUBLE,
    "D": Chem.BondType.DOUBLE,
    "3": Chem.BondType.TRIPLE,
    "T": Chem.BondType.TRIPLE,
    "4": Chem.BondType.QUADRUPLE,
    "A": Chem.BondType.AROMATIC,
    "1.5": Chem.BondType.AROMATIC,
    "9": Chem.BondType.DATIVE,
    "": Chem.BondType.UNSPECIFIED,
    "UNKNOWN": Chem.BondType.UNSPECIFIED,
}


def _integer(value: str, name: str, lower: int, upper: int) -> int:
    if value.isascii() and value.strip().lstrip("+-").isdigit():
        try:
            number = int(value)
            if lower <= number <= upper:
                return number
        except ValueError:
            pass
    raise ParseError(f"Invalid CML {name}={value!r}")


def _indices(refs: str, count: int, ids: dict[str, int]) -> list[int]:
    tokens = refs.split()
    if len(tokens) != count or not all(key in ids for key in tokens):
        raise ParseError(f"Invalid CML atomRefs{count}={refs!r}")
    return [ids[key] for key in tokens]


def _order(row: ET.Element) -> Chem.BondType:
    if row.get("queryType") == "Any":
        return Chem.BondType.UNSPECIFIED
    if row.get("convention") == "cxn:coord":
        return Chem.BondType.DATIVE
    order = row.get("order", "").strip().upper()
    whole, point, fraction = order.partition(".")
    if point and fraction.isdigit() and whole.isdigit():
        order = order.rstrip("0").removesuffix(".")
    if order not in _ORDERS:
        raise ParseError(f"Unsupported CML bond order {order!r}")
    return _ORDERS[order]


def _atom_parity(
    atom: Chem.Atom, parity: ET.Element, ids: dict[str, int], *, rdkit_cml: bool
) -> None:
    """Positive CML chiral volume is clockwise in the given reference order."""
    raw = parity.get("atomRefs4", "")
    neighbors = [n.GetIdx() for n in atom.GetNeighbors()]
    if len(neighbors) == 3:
        # CML uses the central atom as the placeholder for the fourth ligand.
        neighbors.append(atom.GetIdx())
        if rdkit_cml and len(tokens := raw.split()) == 4:
            # MolToCMLBlock uses a0 or, in some Windows builds, an out-of-table
            # numeric ID for the non-vertex H. Still verify all three ligands.
            last = tokens[-1]
            if last == "a0" or (
                atom.GetTotalNumHs() == 1
                and last not in ids
                and last.startswith("a")
                and last.isascii()
                and last[1:].isdigit()
            ):
                tokens[-1] = f"a{atom.GetIdx()}"
                raw = " ".join(tokens)
    refs = _indices(raw, 4, ids)
    if len(neighbors) != 4 or set(refs) != set(neighbors):
        raise ParseError("CML atomParity references do not match bonded neighbors")
    try:
        value = float(parity.text or "")
    except ValueError as exc:
        raise ParseError("Invalid CML atomParity") from exc
    if not isfinite(value):
        raise ParseError("Non-finite CML atomParity")
    if not value:
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        return
    order = [neighbors.index(i) for i in refs]
    odd = sum(a > b for j, a in enumerate(order) for b in order[j + 1 :]) % 2
    atom.SetChiralTag(
        Chem.ChiralType.CHI_TETRAHEDRAL_CW
        if (value > 0) != (bool(odd) != rdkit_cml)
        else Chem.ChiralType.CHI_TETRAHEDRAL_CCW
    )


def _double_stereo(
    graph: Chem.Mol, bond: Chem.Bond, row: ET.Element, tag: str, ids: dict[str, int]
) -> None:
    refs = _indices(row.get("atomRefs4", ""), 4, ids)
    begin, end = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
    if refs[1:3] == [end, begin]:
        refs.reverse()
    if (
        len(set(refs)) != 4
        or refs[1:3] != [begin, end]
        or graph.GetBondBetweenAtoms(refs[0], begin) is None
        or graph.GetBondBetweenAtoms(end, refs[-1]) is None
        or bond.GetBondType() != Chem.BondType.DOUBLE
    ):
        raise ParseError("CML bondStereo references do not match the double bond")
    bond.SetStereoAtoms(refs[0], refs[-1])
    bond.SetStereo(Chem.BondStereo.STEREOCIS if tag in {"C", "Z"} else Chem.BondStereo.STEREOTRANS)


def _add_bonds(
    graph: Chem.RWMol, rows: list[ET.Element], ids: dict[str, int]
) -> list[tuple[int, int, ET.Element, str]]:
    """Orient wedges by the sharp end, independently of the parent bond order."""
    annotations = []
    for row in rows:
        a, b = _indices(row.get("atomRefs2", ""), 2, ids)
        if a == b or graph.GetBondBetweenAtoms(a, b) is not None:
            raise ParseError(f"Duplicate or self-referential CML bond {a + 1}–{b + 1}")
        order = _order(row)
        stereo = row.find("bondStereo")
        if stereo is None:
            stereo = row
            tag = row.get("bondStereo", "")
        else:
            tag = stereo.text or ""
        tag = tag.strip().upper()
        if stereo.get("convention") == "MDL" and stereo.get("conventionValue") == "3":
            tag = "U"
        if tag in _WEDGES:
            if order != Chem.BondType.SINGLE:
                raise ParseError("CML wedge or hatch requires a single bond")
            if "atomRefs2" in stereo.attrib:
                tip, end = _indices(stereo.attrib["atomRefs2"], 2, ids)
                if {tip, end} != {a, b}:
                    raise ParseError("CML bondStereo references do not match the single bond")
                a, b = tip, end
        graph.AddBond(a, b, order)
        if tag:
            annotations.append((a, b, stereo, tag))
    return annotations


def _apply_stereo(
    graph: Chem.Mol,
    atoms: list[ET.Element],
    annotations: list[tuple[int, int, ET.Element, str]],
    ids: dict[str, int],
    *,
    marvin: bool,
    rdkit_cml: bool,
) -> None:
    # A 2-D drawing can carry a wedge. A 3-D structure can encode
    # chirality directly. Explicit references always take priority.
    has_wedges = False
    doubles = []
    for a, b, stereo, tag in annotations:
        bond = graph.GetBondBetweenAtoms(a, b)
        if tag in {"C", "T", "Z", "E", "U"}:
            doubles.append((bond, stereo, tag))
        elif not marvin and tag in _WEDGES:
            bond.SetBondDir(_WEDGES[tag])
            has_wedges = True
    if not marvin and graph.GetNumConformers():
        if graph.GetConformer().Is3D():
            Chem.AssignStereochemistryFrom3D(graph)
        if has_wedges:
            Chem.AssignChiralTypesFromBondDirs(graph)
    for atom, row in zip(graph.GetAtoms(), atoms, strict=True):
        parity = row.find("atomParity")
        if parity is not None:
            _atom_parity(atom, parity, ids, rdkit_cml=rdkit_cml)
        annotation = row.find(f"scalar[@title='{COORDINATION_STEREO_FIELD}']")
        if annotation is not None:
            record = " ".join((annotation.text or "").split())
            restore_stereo_record(atom, record)
            if not record.startswith(("SP", "TB", "OH")) or stereo_record(atom) != record:
                raise ParseError("Invalid CML coordination stereo or ligand order")
    if doubles:
        for bond in graph.GetBonds():
            if bond.GetBondDir() in (Chem.BondDir.ENDUPRIGHT, Chem.BondDir.ENDDOWNRIGHT):
                bond.SetBondDir(Chem.BondDir.NONE)
        for bond, stereo, tag in doubles:
            if tag == "U":
                bond.SetStereo(Chem.BondStereo.STEREOANY)
                bond.SetBondDir(Chem.BondDir.EITHERDOUBLE)
            else:
                _double_stereo(graph, bond, stereo, tag, ids)
        Chem.SetDoubleBondNeighborDirections(graph)
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    for bond, stereo, tag in doubles:
        if tag == "U":
            if stereo.get("title") == "MolOP_STEREO_NONE":
                bond.SetStereo(Chem.BondStereo.STEREONONE)
                bond.SetBondDir(Chem.BondDir.NONE)
            else:
                bond.SetStereo(Chem.BondStereo.STEREOANY)
                bond.SetBondDir(Chem.BondDir.EITHERDOUBLE)
    if not graph.GetNumConformers():
        # A wedge alone cannot determine an absolute configuration. Keep the
        # direction even though RDKit removes unassigned wedges at cleanup.
        for a, b, _, tag in annotations:
            if tag in _WEDGES and atoms[a].find("atomParity") is None:
                graph.GetBondBetweenAtoms(a, b).SetBondDir(_WEDGES[tag])


def _graph_atoms(rows: list[ET.Element], charge: int | None) -> tuple[Chem.RWMol, dict[str, int]]:
    ids: dict[str, int] = {}
    graph = Chem.RWMol()
    for i, row in enumerate(rows):
        element = row.get("elementType")
        try:
            atom = Chem.Atom(1 if element in {"D", "T"} else atomic_number(element))
        except ValueError as exc:
            raise ParseError(f"Invalid CML element {element!r} at atom {i + 1}") from exc
        key = row.get("id") or row.get("atomID") or row.get("atomId")
        if key:
            if key in ids or len(key.split()) != 1:
                raise ParseError(f"Duplicate or invalid CML atom id {key!r}")
            ids[key] = i
        if "formalCharge" in row.attrib:
            atom.SetFormalCharge(_integer(row.attrib["formalCharge"], "formalCharge", -128, 127))
        elif len(rows) == 1 and charge is not None:
            atom.SetFormalCharge(_integer(str(charge), "formalCharge", -128, 127))
        isotope = row.get("isotopeNumber", row.get("isotope"))
        if isotope is not None:
            atom.SetIsotope(_integer(isotope, "isotopeNumber", 0, 65535))
        elif element in {"D", "T"}:
            atom.SetIsotope(2 if element == "D" else 3)
        if "mrvMap" in row.attrib:
            atom.SetAtomMapNum(_integer(row.attrib["mrvMap"], "mrvMap", 0, 2**31 - 1), strict=False)
        graph.AddAtom(atom)
    return graph, ids


def _hydrogens(graph: Chem.Mol, rows: list[ET.Element], *, marvin: bool) -> None:
    """Keep H vertices and translate each dialect's non-vertex H count."""
    graph.UpdatePropertyCache(strict=False)
    for atom, row in zip(graph.GetAtoms(), rows, strict=True):
        spin = row.get("spinMultiplicity")
        if spin is not None:
            atom.SetNumRadicalElectrons(_integer(spin, "spinMultiplicity", 1, 256) - 1)
        if "hydrogenCount" not in row.attrib:
            continue
        total = _integer(row.attrib["hydrogenCount"], "hydrogenCount", 0, 255)
        if marvin:
            # The MRV reader materializes every hydrogenCount as bracket H.
            # Recompute the normal valence before deciding which are implicit.
            atom.SetNoImplicit(False)
            atom.SetNumExplicitHs(0)
            atom.UpdatePropertyCache(strict=False)
        else:
            total -= sum(n.GetAtomicNum() == 1 for n in atom.GetNeighbors())
        implicit = max(0, total)
        # Let RDKit keep a normal valence-derived implicit H count. Bracket
        # atoms such as [nH] need the count encoded on the atom itself.
        if atom.GetTotalNumHs() != implicit or atom.GetIsAromatic() and atom.GetAtomicNum() == 7:
            atom.SetNoImplicit(True)
            atom.SetNumExplicitHs(implicit)
        annotation = row.find(f"scalar[@title='{EXPLICIT_H_FIELD}']")
        if annotation is not None:
            restore_explicit_hydrogens(atom, annotation.text or "")


def _positions(record: ET.Element, rows: list[ET.Element]) -> np.ndarray:
    """Project validated Cartesian coordinates, preferring 3-D over a 2-D drawing."""
    points = []
    fractional = []
    for row in rows:
        attrs = row.attrib
        if "x3" in attrs:
            points.append((attrs["x3"], attrs["y3"], attrs["z3"]))
        elif "xyz3" in attrs:
            x, y, z = attrs["xyz3"].split()
            points.append((x, y, z))
        elif "xFract" in attrs:
            fractional.append(len(points))
            points.append((attrs["xFract"], attrs["yFract"], attrs["zFract"]))
        elif "x2" in attrs:
            points.append((attrs["x2"], attrs["y2"], "0"))
        elif "xy2" in attrs:
            x, y = attrs["xy2"].split()
            points.append((x, y, "0"))
    if points and len(points) != len(rows):
        raise ParseError("CML coordinates do not cover every atom")
    positions = np.asarray(points, dtype=float).reshape(-1, 3)
    if fractional:
        cell = crystal_cell(record)
        try:
            positions[fractional] = cell.to_cartesian(positions[fractional]).m_as("angstrom")
        except ValueError as exc:
            raise ParseError(f"Invalid fractional CML coordinates: {exc}") from exc
    return positions


def cml_graph_fields(record: ET.Element, *, marvin: bool) -> dict[str, Any]:
    """Keep XML-provided topology distinct from a coordinate-only molecule."""
    rows = entries(record, "atom")
    bonds = entries(record, "bond")
    total = record.get("formalCharge")
    charge = _integer(total, "formalCharge", -(2**31), 2**31 - 1) if total is not None else None
    spin = record.get("spinMultiplicity")
    if not rows:
        if bonds or record.find("bondArray") is not None:
            raise ParseError("CML bond table has no identifiable atoms")
        raise ParseError("Cannot read selected CML molecule without atoms")
    positions = _positions(record, rows)
    has_coords = bool(len(positions))
    graph, ids = _graph_atoms(rows, charge)
    numbers = [a.GetAtomicNum() for a in graph.GetAtoms()]
    charges = [a.GetFormalCharge() for a in graph.GetAtoms()]
    total_charge = charge if charge is not None else sum(charges)
    fields: dict[str, Any] = {
        "atoms": numbers,
        "coords": positions * atom_ureg.angstrom,
        "charge": total_charge,
        "multiplicity": (
            _integer(spin, "spinMultiplicity", 1, 2**31 - 1)
            if spin is not None
            else 1 + (sum(numbers) - total_charge) % 2
        ),
    }
    if any("formalCharge" in row.attrib for row in rows):
        fields["formal_charges"] = charges
    if not (
        bonds
        or record.find("bondArray") is not None
        or marvin
        or any("hydrogenCount" in r.attrib for r in rows)
        or not has_coords
        and all(charges)
        or len(rows) == 1
        and (
            any(charges)
            or any(k in rows[0].attrib for k in ("isotope", "isotopeNumber", "spinMultiplicity"))
        )
    ):
        return fields
    if charge is not None and sum(charges) != charge:
        raise ParseError("CML molecular charge disagrees with the atom formal charges")
    annotations = _add_bonds(graph, bonds, ids)
    try:
        if marvin:
            # RDKit's own dialect can encode non-standard valence, radical
            # and atom map information without explicit CML hydrogen counts.
            native = Chem.MolFromMrvBlock(
                '<cml xmlns="http://www.chemaxon.com"><MDocument><MChemicalStruct>'
                + ET.tostring(record, encoding="unicode")
                + "</MChemicalStruct></MDocument></cml>",
                removeHs=False,
                sanitize=False,
            )
            if (
                native is None
                or [a.GetAtomicNum() for a in native.GetAtoms()] != fields["atoms"]
                or native.GetNumBonds() != len(bonds)
                or [a.GetFormalCharge() for a in native.GetAtoms()] != charges
                or any(
                    (edge := native.GetBondBetweenAtoms(b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
                    is None
                    or edge.GetBondType() != b.GetBondType()
                    for b in graph.GetBonds()
                )
            ):
                raise ParseError("Marvin XML graph disagrees with the CML record")
            graph = Chem.RWMol(native)
            # The unsanitized MRV reader sets the bond type only.
            for edge in graph.GetBonds():
                if edge.GetBondType() == Chem.BondType.AROMATIC:
                    edge.SetIsAromatic(True)
                    edge.GetBeginAtom().SetIsAromatic(True)
                    edge.GetEndAtom().SetIsAromatic(True)
        _hydrogens(graph, rows, marvin=marvin)
        Chem.SanitizeMol(graph, sanitizeOps=_DECLARED_GRAPH_OPS)
        if any(b.GetIsAromatic() and not b.IsInRing() for b in graph.GetBonds()):
            raise ParseError("CML aromatic bond outside a ring")
        for atom, row in zip(graph.GetAtoms(), rows, strict=True):
            if "spinMultiplicity" in row.attrib:
                atom.SetNumRadicalElectrons(int(row.attrib["spinMultiplicity"]) - 1)
        if not marvin and has_coords:
            conf = Chem.Conformer(len(rows))
            conf.Set3D(any(key in row.attrib for row in rows for key in ("x3", "xyz3", "xFract")))
            for i, position in enumerate(positions):
                conf.SetAtomPosition(i, position)
            graph.AddConformer(conf)
        rdkit_cml = (
            record.get("id") == "m-1"
            and spin is not None
            and charge is not None
            and all(
                row.get("id") == f"a{i}"
                and "hydrogenCount" in row.attrib
                and "formalCharge" in row.attrib
                for i, row in enumerate(rows)
            )
            and all(row.get("id") == f"b{i}" for i, row in enumerate(bonds))
        )
        _apply_stereo(graph, rows, annotations, ids, marvin=marvin, rdkit_cml=rdkit_cml)
    except (RuntimeError, ValueError, OverflowError) as exc:
        if isinstance(exc, ParseError):
            raise
        raise ParseError(f"Invalid CML molecular graph: {exc}") from exc

    data = topology_fields(graph)
    if spin is not None:
        data["multiplicity"] = fields["multiplicity"]
        record_coupled_spin(graph, data["multiplicity"], sum(data["formal_num_radicals"]))
    fields.update(data)
    return fields
