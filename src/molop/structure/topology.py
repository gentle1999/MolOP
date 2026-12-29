"""Topology and RDKit field conversion helpers."""

from __future__ import annotations

from collections.abc import Iterator, Sequence

import numpy as np
from molgr.utils.converter import (
    METAL_UNPAIRED_ELECTRONS_PROP,
    get_atom_unpaired_electrons,
    refresh_atom_electron_property_lists,
)
from molgr.utils.smiles import normalize_smiles_hydrogens
from rdkit import Chem

from molop.utils.consts import NON_METAL_DICT
from molop.utils.functions import integer_index
from molop.utils.types import RdMol

from .contracts import BondRecord
from .GeometryTransformation import set_conformer_position
from .utils import atomic_number, bond_list, bond_stereo_list


COUPLED_SPIN_FIELD = "MolOP_COUPLED_SPIN"


def get_bond_pairs(mol: RdMol) -> list[BondRecord]:
    """Return RDKit bonds in MolOP's serialized four-integer representation."""
    return [
        (
            bond.GetBeginAtomIdx(),
            bond.GetEndAtomIdx(),
            bond_list.index(bond.GetBondType()),
            bond_stereo_list.index(bond.GetStereo()),
        )
        for bond in mol.GetBonds()
    ]


def get_formal_charges(mol: RdMol) -> list[int]:
    """Return formal charges in atom-index order."""
    return [atom.GetFormalCharge() for atom in mol.GetAtoms()]


def get_formal_num_radicals(mol: RdMol) -> list[int]:
    """Include MolGR's metal spins, which RDKit stores separately from radicals."""
    return list(_formal_radicals(mol))


def _formal_radicals(mol: RdMol) -> Iterator[int]:
    for atom in mol.GetAtoms():
        count = get_atom_unpaired_electrons(atom)
        if atom.HasProp(METAL_UNPAIRED_ELECTRONS_PROP) and not (
            0 <= count <= atom.GetAtomicNum() - atom.GetFormalCharge()
        ):
            raise ValueError(f"Invalid metal spin count {count} on atom {atom.GetIdx()}")
        yield count


def get_total_charge(mol: RdMol) -> int:
    """Return the total formal charge."""
    return sum(atom.GetFormalCharge() for atom in mol.GetAtoms())


def get_total_num_radical(mol: RdMol) -> int:
    """Return the total number of radical electrons."""
    return sum(_formal_radicals(mol))


def _valid_coupling(multiplicity: int, unpaired: int) -> bool:
    return 1 <= multiplicity < unpaired + 1 and (unpaired + 1 - multiplicity) % 2 == 0


def record_coupled_spin(mol: RdMol, multiplicity: int, unpaired: int) -> None:
    """Record lower total spin without changing any atomic radical counts."""
    if _valid_coupling(multiplicity, unpaired):
        mol.SetProp(COUPLED_SPIN_FIELD, f"{multiplicity} {unpaired}")
    elif mol.HasProp(COUPLED_SPIN_FIELD):
        mol.ClearProp(COUPLED_SPIN_FIELD)


def coupled_multiplicity(mol: RdMol, unpaired: int) -> int | None:
    """Ignore stale coupling data if the local electron count changed."""
    if mol.HasProp(COUPLED_SPIN_FIELD):
        parts = mol.GetProp(COUPLED_SPIN_FIELD).split()
        if (
            len(parts) == 2
            and parts[1] == str(unpaired)
            and len(parts[0]) <= 9
            and parts[0].isdecimal()
            and _valid_coupling(int(parts[0]), unpaired)
        ):
            return int(parts[0])
    return None


def get_total_multiplicity(mol: RdMol) -> int:
    """Use a declared spin coupling, otherwise assume parallel local spins."""
    unpaired = get_total_num_radical(mol)
    return coupled_multiplicity(mol, unpaired) or unpaired + 1


def checked_bond_records(bonds: Sequence[BondRecord], atom_count: int) -> list[BondRecord]:
    """Validate source pairs and RDKit enum indices before creating any bonds."""
    return list(_iter_checked_bond_records(bonds, atom_count))


def _iter_checked_bond_records(
    bonds: Sequence[BondRecord], atom_count: int
) -> Iterator[BondRecord]:
    """Stream normalized records when only validation is needed."""
    seen: set[int] = set()
    for record in bonds:
        start, end, kind, stereo = (
            integer_index(value, message="Bond records require integer indices") for value in record
        )
        if not 0 <= start < atom_count or not 0 <= end < atom_count:
            raise ValueError("Bond atom index is out of range.")
        pair = min(start, end) * atom_count + max(start, end)
        if start == end or pair in seen:
            raise ValueError("Bond records must contain unique pairs of distinct atoms.")
        if not 0 <= kind < len(bond_list) or not 0 <= stereo < len(bond_stereo_list):
            raise ValueError("Bond type or stereo index is out of range.")
        seen.add(pair)
        yield start, end, kind, stereo


_ALKENE_STEREO = frozenset(
    {
        Chem.BondStereo.STEREOCIS,
        Chem.BondStereo.STEREOTRANS,
        Chem.BondStereo.STEREOE,
        Chem.BondStereo.STEREOZ,
    }
)


def _alkene_reference(atom: Chem.Atom, opposite: Chem.Atom, stereo: Chem.BondStereo) -> int:
    candidates = [other for other in atom.GetNeighbors() if other.GetIdx() != opposite.GetIdx()]
    if len(candidates) == 1:
        return candidates[0].GetIdx()
    # E/Z refers to the higher-priority ligand. Relative cis/trans records
    # cannot identify the chosen ligand when there are several candidates.
    if (
        len(candidates) == 2
        and stereo in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ)
        and all(other.HasProp("_CIPRank") for other in candidates)
    ):
        priorities = [other.GetIntProp("_CIPRank") for other in candidates]
        if priorities[0] != priorities[1]:
            return candidates[priorities.index(max(priorities))].GetIdx()
    raise ValueError(f"Cannot determine the stereo reference at atom {atom.GetIdx()}")


def build_mol_from_atoms_and_bonds(
    atoms: Sequence[int | str],
    bonds: Sequence[BondRecord],
    formal_charges: Sequence[int] | None = None,
    formal_num_radicals: Sequence[int] | None = None,
    *,
    coords: Sequence[tuple[float, float, float]] | None = None,
    perceive_chemistry: bool = True,
) -> RdMol:
    """Build an RDKit molecule from MolOP atom, bond, and optional coordinate fields."""
    numbers = [atomic_number(atom) for atom in atoms]
    atom_count = len(numbers)
    bonds = checked_bond_records(bonds, atom_count)
    if formal_charges is None:
        formal_charges = [0] * atom_count
    if formal_num_radicals is None:
        formal_num_radicals = [0] * atom_count
    if len(formal_charges) != atom_count or len(formal_num_radicals) != atom_count:
        raise ValueError("Atom properties must have the same length as atoms.")
    formal_charges = [
        integer_index(q, message="Formal charges must be integers") for q in formal_charges
    ]
    formal_num_radicals = [
        integer_index(n, message="Radical counts must be integers") for n in formal_num_radicals
    ]
    # The corresponding RDKit fields are a signed and an unsigned byte.
    if any(not -128 <= q <= 127 for q in formal_charges) or any(
        not 0 <= n <= 255 for n in formal_num_radicals
    ):
        raise ValueError("Formal charge or radical count is outside the RDKit range.")

    mol = Chem.RWMol()
    for element, formal_charge, formal_num_radical in zip(
        numbers, formal_charges, formal_num_radicals, strict=True
    ):
        atom = Chem.Atom(element)
        atom.SetFormalCharge(formal_charge)
        atom.SetNumRadicalElectrons(formal_num_radical)
        mol.AddAtom(atom)
    if coords is not None:
        set_conformer_position(mol, np.asarray(coords))

    for begin_atom_idx, end_atom_idx, bond_type_idx, _bond_stereo_idx in bonds:
        mol.AddBond(
            beginAtomIdx=begin_atom_idx,
            endAtomIdx=end_atom_idx,
            order=bond_list[bond_type_idx],
        )

    if perceive_chemistry:
        Chem.SanitizeMol(mol, catchErrors=True)
        Chem.SetAromaticity(mol)
        Chem.DetectBondStereochemistry(mol)
        Chem.SetBondStereoFromDirections(mol)
        Chem.AssignStereochemistryFrom3D(mol)
    else:
        # Historical MolGR records carry explicit atoms and bond types but no
        # atom stereo references. Keep unrecorded centers unassigned.
        for atom in mol.GetAtoms():
            if atom.GetAtomicNum() not in NON_METAL_DICT:
                atom.SetIntProp(METAL_UNPAIRED_ELECTRONS_PROP, atom.GetNumRadicalElectrons())
                atom.SetNumRadicalElectrons(0)
        normalize_smiles_hydrogens(mol)
        Chem.GetSymmSSSR(mol)
        refresh_atom_electron_property_lists(mol)
    # A coordinate-derived slash on a neighboring single bond can override
    # an explicit E/Z record (or create one) when RDKit removes hydrogens.
    for bond in mol.GetBonds():
        if bond.GetBondDir() in (Chem.BondDir.ENDDOWNRIGHT, Chem.BondDir.ENDUPRIGHT):
            bond.SetBondDir(Chem.BondDir.NONE)
    probe = None
    specified = []
    for start, end, _, stereo_index in bonds:
        bond = mol.GetBondBetweenAtoms(start, end)
        stereo = bond_stereo_list[stereo_index]
        if stereo in _ALKENE_STEREO:
            if bond.GetBondType() != Chem.BondType.DOUBLE:
                raise ValueError("Alkene stereo requires a double bond")
            if len(bond.GetStereoAtoms()) != 2:
                # Old four-integer records omit stereo references. Probe a
                # copy so unrelated centers retain their original assignments.
                if probe is None:
                    probe = Chem.Mol(mol)
                    if coords is not None:
                        Chem.AssignStereochemistryFrom3D(probe)
                    Chem.AssignStereochemistry(
                        probe, cleanIt=True, force=True, flagPossibleStereoCenters=True
                    )
                other = probe.GetBondWithIdx(bond.GetIdx())
                refs = other.GetStereoAtoms()
                if len(refs) == 2:
                    bond.SetStereoAtoms(*refs)
                else:
                    left, right = other.GetBeginAtom(), other.GetEndAtom()
                    bond.SetStereoAtoms(
                        _alkene_reference(left, right, stereo),
                        _alkene_reference(right, left, stereo),
                    )
            specified.append((bond, stereo))
        bond.SetStereo(stereo)
    if specified:
        Chem.SetDoubleBondNeighborDirections(mol)
    if perceive_chemistry:
        Chem.AssignCIPLabels(mol)
        # AssignCIPLabels can replace absolute E/Z tags by relative cis/trans.
        for bond, stereo in specified:
            bond.SetStereo(stereo)
    return mol.GetMol()


def reset_atom_index(mol: Chem.rdchem.Mol, mapping: Sequence[int]) -> Chem.rdchem.Mol:
    """Move the selected old atom indices to the front, preserving their order."""
    selected = [
        integer_index(i, message="mapping must contain integer atom indices") for i in mapping
    ]
    atom_count = mol.GetNumAtoms()
    selected_set = set(selected)
    if len(selected_set) != len(selected) or any(idx < 0 or idx >= atom_count for idx in selected):
        raise ValueError("mapping must contain unique valid atom indices.")
    new_idx = selected + [idx for idx in range(atom_count) if idx not in selected_set]
    reordered = Chem.RenumberAtoms(mol, new_idx)
    if mol.HasProp(COUPLED_SPIN_FIELD):
        record_coupled_spin(reordered, get_total_multiplicity(mol), get_total_num_radical(mol))
    # SDF property lists are indexed by the old atom order.
    refresh_atom_electron_property_lists(reordered)
    return reordered
