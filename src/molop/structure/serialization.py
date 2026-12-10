"""Scientific structure serialization helpers."""

from __future__ import annotations

from collections.abc import Iterable, Sequence

from rdkit import Chem

from molop.utils.types import RdMol


def xyz_block(
    atom_symbols: Sequence[str],
    coordinates: Iterable[Sequence[float]],
) -> str:
    """Serialize atom symbols and Cartesian coordinates to MolOP's XYZ format."""

    return f"{len(atom_symbols)}\n\n" + "\n".join(
        f"{atom:10s}{x:18.10f}{y:18.10f}{z:18.10f}"
        for atom, (x, y, z) in zip(atom_symbols, coordinates, strict=True)
    )


def rdmol_to_xyz(rdmol: RdMol) -> str:
    """Serialize the first RDKit conformer to MolOP's XYZ format."""

    return xyz_block(
        [atom.GetSymbol() for atom in rdmol.GetAtoms()],
        rdmol.GetConformer().GetPositions(),
    )


def topology_v3000_block(mol: RdMol) -> str:
    """Write a map-free topology with the original bond orders and assigned stereo."""
    topology = Chem.Mol(mol)
    topology.RemoveAllConformers()
    if topology.HasProp("_Name"):
        topology.ClearProp("_Name")
    coordination_tags = {
        Chem.ChiralType.CHI_SQUAREPLANAR: "SP",
        Chem.ChiralType.CHI_TRIGONALBIPYRAMIDAL: "TB",
        Chem.ChiralType.CHI_OCTAHEDRAL: "OH",
    }
    for atom in topology.GetAtoms():
        atom.SetAtomMapNum(0)
        geometry = coordination_tags.get(atom.GetChiralTag())
        if geometry is not None:
            # CTAB atom CFG represents tetrahedral parity. Store the coordination
            # permutation relative to the ordered, one-based ligand references.
            permutation = (
                atom.GetIntProp("_chiralPermutation") if atom.HasProp("_chiralPermutation") else 0
            )
            ligands = " ".join(str(a.GetIdx() + 1) for a in atom.GetNeighbors())
            group = Chem.CreateMolDataSubstanceGroup(
                topology, "MolOP_COORDINATION_STEREO", f"{geometry}{permutation} {ligands}"
            )
            group.AddAtomWithIdx(atom.GetIdx())
    return Chem.MolToMolBlock(topology, includeStereo=True, kekulize=False, forceV3000=True)


__all__ = ["rdmol_to_xyz", "topology_v3000_block", "xyz_block"]
