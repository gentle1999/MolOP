"""
Author: TMJ
Date: 2026-07-10 00:00:00
LastEditors: TMJ
LastEditTime: 2026-07-10 00:00:00
Description: Coordinate file extraction helpers
"""

from typing import Any, cast

import numpy as np
from rdkit import Chem
from rdkit.Chem.rdDepictor import Compute2DCoords

from molop.io.base_models.DataClasses import Comment, CommentContainer
from molop.io.codec_exceptions import FormatMismatchError
from molop.io.logic.coords._xyz_comment import CHARGE_MULTIPLICITY, STATE_PREFIX
from molop.io.logic.coords.frame_parsers._xyz_patterns import xyz_patterns
from molop.structure.serialization import restore_topology_annotations
from molop.structure.topology import (
    coupled_multiplicity,
    get_bond_pairs,
    get_formal_charges,
    get_formal_num_radicals,
)
from molop.structure.utils import atomic_number
from molop.unit import atom_ureg


def _xyz_atomic_number(symbol: str) -> int:
    return atomic_number(int(symbol) if symbol.isdecimal() else symbol.capitalize())


def extract_xyz_frame_payload(block: str) -> dict[str, Any]:
    charge = 0
    multiplicity = 1
    lines = block.splitlines()
    if len(lines) < 3:
        raise FormatMismatchError("Not an XYZ frame: missing header or coordinate lines.")
    try:
        atom_num = int(lines[0].strip())
    except ValueError as exc:
        raise FormatMismatchError("Not an XYZ frame: first line is not an atom count.") from exc
    if atom_num <= 0 or not lines[0].strip().removeprefix("+").isdecimal():
        raise FormatMismatchError("Not an XYZ frame: atom count must be a positive integer.")
    comment = lines[1].strip()
    if matched := CHARGE_MULTIPLICITY.match(comment):
        charge = int(matched.group("charge"))
        multiplicity = int(matched.group("multiplicity"))
        if multiplicity < 1:
            raise FormatMismatchError("Not an XYZ frame: multiplicity must be positive.")
    elif STATE_PREFIX.match(comment):
        raise FormatMismatchError("Not an XYZ frame: invalid charge or multiplicity.")
    if matches := xyz_patterns.ATOMS.find_matches("\n".join(lines[2:])):
        if len(matches) != atom_num:
            raise FormatMismatchError("Not an XYZ frame: atom number does not match.")
        try:
            atoms = [_xyz_atomic_number(matched.group("symbol")) for matched in matches]
        except ValueError as exc:
            raise FormatMismatchError("Not an XYZ frame: unknown element symbol.") from exc
        coords = np.array(
            [
                [
                    float(matched.group(axis).replace("D", "E").replace("d", "e"))
                    for axis in ("x", "y", "z")
                ]
                for matched in matches
            ],
            dtype=float,
        )
        if not np.isfinite(coords).all():
            raise FormatMismatchError("Not an XYZ frame: coordinates must be finite.")
        return {
            "comment": comment,
            "atoms": atoms,
            "coords": coords * atom_ureg.angstrom,
            "charge": charge,
            "multiplicity": multiplicity,
        }
    raise FormatMismatchError("Not an XYZ frame: no valid atom coordinates found.")


def _single_mol_record(block: str) -> str:
    """Reject trailing structures that SDMolSupplier would silently ignore."""
    lines = block.splitlines(keepends=True)
    start = 0
    # Extra separators can precede a blank title. Keep all three header lines.
    for index in range(len(lines) - 3):
        if lines[index + 3].rstrip().endswith(("V2000", "V3000")):
            start = index
            break
        if lines[index].strip():
            break
    for index in range(start + 4, len(lines)):
        if lines[index].strip() == "M  END":
            break
    else:
        raise FormatMismatchError("Not an SDF/MOL frame: missing M  END.")
    in_data = False
    for line in lines[index + 1 :]:
        stripped = line.strip()
        if not stripped:
            in_data = False
        elif stripped == "$$$$":
            break
        elif stripped.startswith(">"):
            in_data = True
        elif not in_data:
            raise FormatMismatchError(
                "Unexpected content after M  END. Missing SDF $$$$ delimiter?"
            )
    return "".join(lines[start:]) if start else block


def extract_sdf_frame_payload(block: str) -> dict[str, Any]:
    suppl = Chem.SDMolSupplier()
    suppl.SetData(_single_mol_record(block), removeHs=False, sanitize=False)
    # SetData resets the supplier options. Read raw fields first so an
    # oversized property list cannot consume all subsequent SD fields.
    suppl.SetProcessPropertyLists(False)
    fake_mol: Chem.Mol | None = next(suppl, None)
    if fake_mol is None:
        raise FormatMismatchError("Not an SDF/MOL frame: invalid mol block.")
    restore_topology_annotations(fake_mol)
    formal_charges = get_formal_charges(fake_mol)
    formal_num_radicals = get_formal_num_radicals(fake_mol)
    unpaired = sum(formal_num_radicals)
    payload: dict[str, Any] = {
        "provided_topology": fake_mol,
        "atoms": [cast(Chem.Atom, atom).GetAtomicNum() for atom in fake_mol.GetAtoms()],
        "coords": fake_mol.GetConformer().GetPositions() * atom_ureg.angstrom,
        "charge": sum(formal_charges),
        "multiplicity": coupled_multiplicity(fake_mol, unpaired) or unpaired + 1,
        "bonds": get_bond_pairs(fake_mol),
        "formal_charges": formal_charges,
        "formal_num_radicals": formal_num_radicals,
    }
    if fake_mol.HasProp("_Name") and (name := fake_mol.GetProp("_Name").strip()):
        payload["comments"] = CommentContainer(
            items=[
                Comment(
                    text=name,
                    kind="title",
                    source_format="sdf",
                    source_line=0,
                )
            ]
        )
    return payload


def extract_smi_frame_payload(block: str) -> dict[str, Any]:
    smiles = block.strip().split()[0] if block.strip() else ""
    rdmol = Chem.MolFromSmiles(smiles) if smiles else None
    if rdmol is None:
        raise FormatMismatchError("Not a SMILES frame: invalid SMILES token.")
    # RDKit's valence heuristic can assign nine radicals to [Li+2]. For an
    # isolated atom with zero or one electron the count is unambiguous.
    for atom in rdmol.GetAtoms():
        if not atom.GetAtomicNum():
            continue
        electrons = atom.GetAtomicNum() - atom.GetFormalCharge()
        if 0 <= electrons <= 1 and not atom.GetTotalDegree():
            atom.SetNumRadicalElectrons(electrons)
        elif atom.GetNumRadicalElectrons() > electrons:
            raise FormatMismatchError("SMILES radical count exceeds the available electrons.")
    Compute2DCoords(rdmol)
    coords = rdmol.GetConformer().GetPositions()
    formal_charges = get_formal_charges(rdmol)
    formal_num_radicals = get_formal_num_radicals(rdmol)
    return {
        "provided_topology": rdmol,
        "atoms": [cast(Chem.Atom, atom).GetAtomicNum() for atom in rdmol.GetAtoms()],
        "coords": coords * atom_ureg.angstrom,
        "charge": sum(formal_charges),
        "multiplicity": sum(formal_num_radicals) + 1,
        "bonds": get_bond_pairs(rdmol),
        "formal_charges": formal_charges,
        "formal_num_radicals": formal_num_radicals,
    }
