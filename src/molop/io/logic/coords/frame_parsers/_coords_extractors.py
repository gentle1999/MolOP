"""Shared record phases and graph projection for coordinate frame parsers."""

from __future__ import annotations

from collections.abc import Callable
from enum import Enum, auto
from typing import Any, TypeVar, cast

import numpy as np
from rdkit import Chem

from molop.io.codec_exceptions import FormatMismatchError
from molop.io.logic.coords._smiles import depicted_smiles_graph
from molop.io.logic.coords.frame_parsers._sdf import (
    add_sdf_metadata,
    read_mol_graph,
    single_mol_record,
)
from molop.io.logic.coords.frame_parsers._xyz import (
    add_xyz_boundaries,
    read_xyz_header,
    xyz_atom_count,
    xyz_geometry,
)
from molop.structure.topology import get_bond_pairs, get_formal_charges, get_formal_num_radicals
from molop.unit import atom_ureg


# Validate valences without aromatizing explicit orders, changing metal
# coordination or redistributing source formal charges.
_DECLARED_GRAPH_OPS = (
    Chem.SanitizeFlags.SANITIZE_SYMMRINGS
    | Chem.SanitizeFlags.SANITIZE_PROPERTIES
    | Chem.SanitizeFlags.SANITIZE_FINDRADICALS
    | Chem.SanitizeFlags.SANITIZE_SETCONJUGATION
    | Chem.SanitizeFlags.SANITIZE_SETHYBRIDIZATION
)

_Block = TypeVar("_Block")
_Record = TypeVar("_Record")


class CoordinateParsePhase(Enum):
    READ = auto()
    PROJECT = auto()
    DONE = auto()


def _topology_payload(mol: Chem.Mol) -> dict[str, Any]:
    coords = mol.GetConformer().GetPositions()
    if not np.isfinite(coords).all():
        raise FormatMismatchError("Molecular coordinates must be finite.")
    return {**topology_fields(mol), "coords": coords * atom_ureg.angstrom}


def topology_fields(mol: Chem.Mol) -> dict[str, Any]:
    """Keep the native graph, including atom stereo and non-vertex hydrogens."""
    formal_charges = get_formal_charges(mol)
    formal_num_radicals = get_formal_num_radicals(mol)
    unpaired = sum(formal_num_radicals)
    return {
        "provided_topology": mol,
        "atoms": [cast(Chem.Atom, atom).GetAtomicNum() for atom in mol.GetAtoms()],
        "charge": sum(formal_charges),
        "multiplicity": unpaired + 1,
        "bonds": get_bond_pairs(mol),
        "formal_charges": formal_charges,
        "formal_num_radicals": formal_num_radicals,
    }


def _parse_coordinate_record(
    block: _Block,
    read: Callable[[_Block], _Record],
    project: Callable[[_Record], dict[str, Any]],
) -> dict[str, Any]:
    phase = CoordinateParsePhase.READ
    record: _Record | None = None
    result: dict[str, Any] = {}
    while phase is not CoordinateParsePhase.DONE:
        if phase is CoordinateParsePhase.READ:
            record = read(block)
            phase = CoordinateParsePhase.PROJECT
        elif phase is CoordinateParsePhase.PROJECT:
            assert record is not None
            result = project(record)
            phase = CoordinateParsePhase.DONE
        else:
            raise AssertionError(f"Unexpected coordinate phase: {phase!r}")
    return result


def extract_xyz_frame_payload(block: str, *, periodic: bool = False) -> dict[str, Any]:
    result = _parse_coordinate_record(block, read_xyz_header, xyz_geometry)
    if periodic:
        add_xyz_boundaries(result)
    return result


def extract_sdf_frame_payload(block: str) -> dict[str, Any]:
    result = _parse_coordinate_record(block, read_mol_graph, _topology_payload)
    add_sdf_metadata(result)
    return result


def extract_smi_frame_payload(block: str) -> dict[str, Any]:
    return _parse_coordinate_record(block, depicted_smiles_graph, _topology_payload)


__all__ = [
    "extract_sdf_frame_payload",
    "extract_smi_frame_payload",
    "extract_xyz_frame_payload",
    "single_mol_record",
    "xyz_atom_count",
]
