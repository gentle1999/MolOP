"""Coordinate records. XYZ is count-delimited, SDF and SMILES supply a graph."""

from __future__ import annotations

from collections import deque
from enum import Enum, auto
from typing import Any, cast

import numpy as np
from rdkit import Chem
from rdkit.Chem.rdDepictor import Compute2DCoords

from molop.io.base_models.DataClasses import Comment, CommentContainer
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import FormatMismatchError
from molop.io.logic.coords._xyz_comment import CHARGE_MULTIPLICITY, STATE_PREFIX
from molop.io.logic.coords.frame_parsers._xyz_patterns import xyz_patterns
from molop.structure.serialization import read_sdf_graph
from molop.structure.topology import (
    coupled_multiplicity,
    get_bond_pairs,
    get_formal_charges,
    get_formal_num_radicals,
)
from molop.structure.utils import atomic_number
from molop.unit import atom_ureg


class CoordinateParsePhase(Enum):
    XYZ_HEADER = auto()
    XYZ_ROWS = auto()
    MOL_BLOCK = auto()
    SMILES = auto()
    DEPICT = auto()
    TOPOLOGY = auto()
    DONE = auto()


_MOL_END = MolOPPattern(content_pattern=r"(?<=^[ \t]*)M  END[ \t]*\r?$")


def _xyz_atomic_number(symbol: str) -> int:
    return atomic_number(int(symbol) if symbol.isdecimal() else symbol.capitalize())


def _run_xyz_header_phase(block: str, result: dict[str, Any]) -> tuple[int, int]:
    first = block.find("\n")
    second = block.find("\n", first + 1)
    if first < 0 or second < 0 or second + 1 == len(block):
        raise FormatMismatchError("Not an XYZ frame: missing header or coordinate lines.")
    header = block[:first].strip()
    try:
        count = int(header)
    except ValueError as exc:
        raise FormatMismatchError("Not an XYZ frame: first line is not an atom count.") from exc
    if count <= 0 or not header.removeprefix("+").isdecimal():
        raise FormatMismatchError("Not an XYZ frame: atom count must be a positive integer.")
    comment = block[first + 1 : second].strip()
    result.update(comment=comment, charge=0, multiplicity=1)
    if matched := CHARGE_MULTIPLICITY.match(comment):
        result.update(
            charge=int(matched.group("charge")), multiplicity=int(matched.group("multiplicity"))
        )
        if result["multiplicity"] < 1:
            raise FormatMismatchError("Not an XYZ frame: multiplicity must be positive.")
    elif STATE_PREFIX.match(comment):
        raise FormatMismatchError("Not an XYZ frame: invalid charge or multiplicity.")
    return count, second + 1


def _run_xyz_rows_phase(text: str, count: int, result: dict[str, Any]) -> None:
    matches = xyz_patterns.ATOMS.find_matches(text)
    if not matches:
        raise FormatMismatchError("Not an XYZ frame: no valid atom coordinates found.")
    if len(matches) != count:
        raise FormatMismatchError("Not an XYZ frame: atom number does not match.")
    try:
        result["atoms"] = [_xyz_atomic_number(match.group("symbol")) for match in matches]
    except ValueError as exc:
        raise FormatMismatchError("Not an XYZ frame: unknown element symbol.") from exc
    coords = np.array(
        [
            [
                float(match.group(axis).replace("D", "E").replace("d", "e"))
                for axis in ("x", "y", "z")
            ]
            for match in matches
        ],
        dtype=float,
    )
    if not np.isfinite(coords).all():
        raise FormatMismatchError("Not an XYZ frame: coordinates must be finite.")
    result["coords"] = coords * atom_ureg.angstrom


def _single_mol_record(block: str) -> str:
    """Reject structures after M  END that SDMolSupplier would silently ignore."""
    # Keep the three MOL header lines, even if the title is blank. A small
    # sliding window handles extra blank lines before a record.
    offsets = deque([0], maxlen=5)
    while True:
        newline = block.find("\n", offsets[-1])
        if newline < 0:
            raise FormatMismatchError("Not an SDF/MOL frame: missing M  END.")
        offsets.append(newline + 1)
        if len(offsets) == 5:
            start = offsets[0]
            if (
                block[offsets[-2] : newline].rstrip().endswith(("V2000", "V3000"))
                or block[start : offsets[1]].strip()
            ):
                break
    end = _MOL_END.search(block, offsets[-1])
    if end is None:
        raise FormatMismatchError("Not an SDF/MOL frame: missing M  END.")
    in_data = False
    for line in block[end.end() :].splitlines():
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
    return block[start:]


def _run_depict_phase(rdmol: Chem.Mol) -> None:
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


def _run_topology_phase(mol: Chem.Mol, *, sdf: bool) -> dict[str, Any]:
    formal_charges = get_formal_charges(mol)
    formal_num_radicals = get_formal_num_radicals(mol)
    unpaired = sum(formal_num_radicals)
    coupled = coupled_multiplicity(mol, unpaired) if sdf else None
    payload: dict[str, Any] = {
        "provided_topology": mol,
        "atoms": [cast(Chem.Atom, atom).GetAtomicNum() for atom in mol.GetAtoms()],
        "coords": mol.GetConformer().GetPositions() * atom_ureg.angstrom,
        "charge": sum(formal_charges),
        "multiplicity": coupled or unpaired + 1,
        "bonds": get_bond_pairs(mol),
        "formal_charges": formal_charges,
        "formal_num_radicals": formal_num_radicals,
    }
    if sdf and mol.HasProp("_Name") and (name := mol.GetProp("_Name").strip()):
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


def _parse_coordinate_record(block: str, phase: CoordinateParsePhase) -> dict[str, Any]:
    result: dict[str, Any] = {}
    sdf = phase is CoordinateParsePhase.MOL_BLOCK
    molecule: Chem.Mol | None = None
    count = cursor = 0
    while phase is not CoordinateParsePhase.DONE:
        if phase is CoordinateParsePhase.XYZ_HEADER:
            count, cursor = _run_xyz_header_phase(block, result)
            phase = CoordinateParsePhase.XYZ_ROWS
        elif phase is CoordinateParsePhase.XYZ_ROWS:
            _run_xyz_rows_phase(block[cursor:], count, result)
            phase = CoordinateParsePhase.DONE
        elif phase is CoordinateParsePhase.MOL_BLOCK:
            molecule = read_sdf_graph(_single_mol_record(block))
            if molecule is None:
                raise FormatMismatchError("Not an SDF/MOL frame: invalid mol block.")
            phase = CoordinateParsePhase.TOPOLOGY
        elif phase is CoordinateParsePhase.SMILES:
            tokens = block.split(maxsplit=1)
            molecule = Chem.MolFromSmiles(tokens[0]) if tokens else None
            if molecule is None:
                raise FormatMismatchError("Not a SMILES frame: invalid SMILES token.")
            phase = CoordinateParsePhase.DEPICT
        elif phase is CoordinateParsePhase.DEPICT:
            assert molecule is not None
            _run_depict_phase(molecule)
            phase = CoordinateParsePhase.TOPOLOGY
        elif phase is CoordinateParsePhase.TOPOLOGY:
            assert molecule is not None
            result.update(_run_topology_phase(molecule, sdf=sdf))
            phase = CoordinateParsePhase.DONE
        else:
            raise AssertionError(f"Unexpected coordinate phase: {phase!r}")
    return result


def extract_xyz_frame_payload(block: str) -> dict[str, Any]:
    return _parse_coordinate_record(block, CoordinateParsePhase.XYZ_HEADER)


def extract_sdf_frame_payload(block: str) -> dict[str, Any]:
    return _parse_coordinate_record(block, CoordinateParsePhase.MOL_BLOCK)


def extract_smi_frame_payload(block: str) -> dict[str, Any]:
    return _parse_coordinate_record(block, CoordinateParsePhase.SMILES)
