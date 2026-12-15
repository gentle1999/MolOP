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
from molop.io.logic.coords._xyz_comment import CHARGE_MULTIPLICITY
from molop.io.logic.coords.frame_parsers._xyz_patterns import xyz_patterns
from molop.structure.serialization import restore_topology_annotations
from molop.structure.topology import (
    get_bond_pairs,
    get_formal_charges,
    get_formal_num_radicals,
)
from molop.unit import atom_ureg


pt = Chem.GetPeriodicTable()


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
    comment = lines[1].strip()
    if matched := CHARGE_MULTIPLICITY.match(comment):
        charge = int(matched.group("charge"))
        multiplicity = int(matched.group("multiplicity"))
        if multiplicity < 1:
            raise FormatMismatchError("Not an XYZ frame: multiplicity must be positive.")
    if matches := xyz_patterns.ATOMS.find_matches("\n".join(lines[2:])):
        if len(matches) != atom_num:
            raise FormatMismatchError("Not an XYZ frame: atom number does not match.")
        try:
            atoms = [pt.GetAtomicNumber(matched.group("symbol")) for matched in matches]
        except RuntimeError as exc:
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


def extract_sdf_frame_payload(block: str) -> dict[str, Any]:
    suppl = Chem.SDMolSupplier()
    suppl.SetData(block, removeHs=False, sanitize=False)
    fake_mol: Chem.Mol | None = next(suppl, None)
    if fake_mol is None:
        raise FormatMismatchError("Not an SDF/MOL frame: invalid mol block.")
    restore_topology_annotations(fake_mol)
    formal_charges = get_formal_charges(fake_mol)
    formal_num_radicals = get_formal_num_radicals(fake_mol)
    payload: dict[str, Any] = {
        "provided_topology": fake_mol,
        "atoms": [cast(Chem.Atom, atom).GetAtomicNum() for atom in fake_mol.GetAtoms()],
        "coords": fake_mol.GetConformer().GetPositions() * atom_ureg.angstrom,
        "charge": sum(formal_charges),
        "multiplicity": sum(formal_num_radicals) + 1,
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
