"""Scientific structure serialization helpers."""

from __future__ import annotations

from collections.abc import Iterable, Sequence

from molgr.utils.converter import (
    METAL_UNPAIRED_ELECTRONS_PROP,
    get_atom_unpaired_electrons,
    refresh_atom_electron_property_lists,
)
from molgr.utils.smiles import normalize_smiles_hydrogens
from rdkit import Chem

from molop.structure.contracts import BondRecord
from molop.structure.topology import get_bond_pairs, get_formal_charges, get_formal_num_radicals
from molop.utils.consts import NON_METAL_DICT
from molop.utils.types import RdMol


_STEREO_PROPERTY = "MolOP_ATOM_STEREO"
_COORDINATION_FIELD = "MolOP_COORDINATION_STEREO"
_UNPAIRED_FIELD = "MOLGR_UNPAIRED_ELECTRON_COUNT"
_TETRAHEDRAL = (
    Chem.ChiralType.CHI_TETRAHEDRAL_CCW,
    Chem.ChiralType.CHI_TETRAHEDRAL_CW,
)
_COORDINATION_TAGS = {
    Chem.ChiralType.CHI_SQUAREPLANAR: ("SP", 3),
    Chem.ChiralType.CHI_TRIGONALBIPYRAMIDAL: ("TB", 20),
    Chem.ChiralType.CHI_OCTAHEDRAL: ("OH", 30),
}


def _atom_data(mol: RdMol) -> Iterable[tuple[int, str, str]]:
    for group in Chem.GetMolSubstanceGroups(mol):
        if not group.HasProp("FIELDNAME") or not group.HasProp("DATAFIELDS"):
            continue
        name = group.GetProp("FIELDNAME")
        if name not in {_COORDINATION_FIELD, METAL_UNPAIRED_ELECTRONS_PROP, _UNPAIRED_FIELD}:
            continue
        indices = group.GetAtoms()
        values = group.GetStringVectProp("DATAFIELDS")
        if len(indices) == len(values) == 1:
            yield indices[0], name, values[0]


def _stereo_record(atom: Chem.Atom) -> str | None:
    """Encode the local permutation in the original one-based ligand order."""
    tag = atom.GetChiralTag()
    if tag in _TETRAHEDRAL:
        label = f"TH{_TETRAHEDRAL.index(tag) + 1}"
    elif tag in _COORDINATION_TAGS:
        number = atom.GetIntProp("_chiralPermutation") if atom.HasProp("_chiralPermutation") else 0
        label = f"{_COORDINATION_TAGS[tag][0]}{number}"
    elif tag == Chem.ChiralType.CHI_UNSPECIFIED and atom.GetDegree() >= 3:
        label = "NONE"
    else:
        return None
    return " ".join([label, *(str(a.GetIdx() + 1) for a in atom.GetNeighbors())])


def _restore_stereo_record(atom: Chem.Atom, record: str) -> None:
    fields = record.split()
    if not fields or fields[1:] != [str(a.GetIdx() + 1) for a in atom.GetNeighbors()]:
        return
    label = fields[0]
    if label == "NONE":
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    elif label in {"TH1", "TH2"} and atom.GetDegree() in {3, 4}:
        atom.SetChiralTag(_TETRAHEDRAL[int(label[-1]) - 1])
    else:
        for tag, (prefix, limit) in _COORDINATION_TAGS.items():
            number = label[len(prefix) :]
            if (
                label.startswith(prefix)
                and number.isdecimal()
                and len(number) <= 2
                and int(number) <= limit
            ):
                atom.SetChiralTag(tag)
                atom.SetIntProp("_chiralPermutation", int(number))
                return
    if atom.HasProp("_chiralPermutation") and atom.GetChiralTag() not in _COORDINATION_TAGS:
        atom.ClearProp("_chiralPermutation")


def restore_topology_annotations(mol: RdMol, *, clean_stereo: bool = False) -> None:
    """Resolve directional bonds and read atom data without sanitizing the graph."""
    mol.UpdatePropertyCache(strict=False)
    Chem.GetSymmSSSR(mol)
    # With sanitize=False the reader keeps the bond directions, but leaves
    # E/Z unset until stereo assignment. Restore explicit atom tags last.
    Chem.AssignStereochemistry(mol, cleanIt=clean_stereo, force=True)
    spin_restored = False
    for idx, name, value in _atom_data(mol):
        atom = mol.GetAtomWithIdx(idx)
        if name == _UNPAIRED_FIELD:
            if atom.GetAtomicNum() == 1 and value == "1" and not atom.HasProp(name):
                atom.SetIntProp(name, 1)
                spin_restored = True
            continue
        if name == METAL_UNPAIRED_ELECTRONS_PROP:
            if (
                atom.GetAtomicNum() not in NON_METAL_DICT
                and not atom.HasProp(name)
                and value.isdecimal()
                and len(value) <= 3
                and int(value) <= atom.GetAtomicNum() - atom.GetFormalCharge()
            ):
                atom.SetIntProp(name, int(value))
                spin_restored = True
            continue
        _restore_stereo_record(atom, value)
    if spin_restored:
        refresh_atom_electron_property_lists(mol)
    for atom in mol.GetAtoms():
        if atom.HasProp(_STEREO_PROPERTY):
            _restore_stereo_record(atom, atom.GetProp(_STEREO_PROPERTY).replace(".", " "))
        # The CTAB writer omits RAD on isolated H. SDF atom property lists
        # and the portable block's atom data retain the original assignment.
        if (
            atom.GetAtomicNum() == 1
            and not atom.GetDegree()
            and not atom.GetFormalCharge()
            and atom.HasProp(_UNPAIRED_FIELD)
            and atom.GetProp(_UNPAIRED_FIELD) == "1"
        ):
            atom.SetNumRadicalElectrons(1)
        # RDKit can otherwise write bare C for a carbon with valence two,
        # causing the next SMILES reader to add two implicit hydrogens.
        if (
            atom.GetAtomicNum() == 6
            and atom.GetNoImplicit()
            and not atom.GetNumExplicitHs()
            and atom.GetTotalValence() < 4
            and not atom.GetNumRadicalElectrons()
        ):
            atom.SetProp("smilesSymbol", atom.GetSymbol())


def xyz_block(
    atom_symbols: Sequence[str],
    coordinates: Iterable[Sequence[float]],
) -> str:
    """Serialize atom symbols and Cartesian coordinates to MolOP's XYZ format."""

    return f"{len(atom_symbols)}\n\n" + "\n".join(
        f"{atom:10s} {x:17.10f} {y:17.10f} {z:17.10f}"
        for atom, (x, y, z) in zip(atom_symbols, coordinates, strict=True)
    )


def rdmol_to_xyz(rdmol: RdMol) -> str:
    """Serialize the first RDKit conformer to MolOP's XYZ format."""

    return xyz_block(
        [atom.GetSymbol() for atom in rdmol.GetAtoms()],
        rdmol.GetConformer().GetPositions(),
    )


def sdf_block(mol: RdMol, *, reconstructed: bool) -> str:
    """Keep MolGR's assigned and unassigned centers across 3D SDF round trips."""
    if not reconstructed and not mol.HasProp(f"atom.prop.{_STEREO_PROPERTY}"):
        return Chem.SDWriter.GetText(mol)
    graph = Chem.Mol(mol)
    # RDKit perceives stereo again from rounded 3D coordinates on input. Retain
    # the original ligand order so edits to the connectivity invalidate the tag.
    annotated = False
    for atom in graph.GetAtoms():
        if record := _stereo_record(atom):
            atom.SetProp(_STEREO_PROPERTY, record.replace(" ", "."))
            annotated = True
        elif atom.HasProp(_STEREO_PROPERTY):
            atom.ClearProp(_STEREO_PROPERTY)
    if annotated:
        Chem.CreateAtomStringPropertyList(graph, _STEREO_PROPERTY)
    elif graph.HasProp(f"atom.prop.{_STEREO_PROPERTY}"):
        graph.ClearProp(f"atom.prop.{_STEREO_PROPERTY}")
    return Chem.SDWriter.GetText(graph, kekulize=False)


def topology_v3000_block(mol: RdMol) -> str:
    """Write a map-free topology with the original bond orders and assigned stereo."""
    topology = Chem.Mol(mol)
    topology.RemoveAllConformers()
    if topology.HasProp("_Name"):
        topology.ClearProp("_Name")
    existing = {(idx, name) for idx, name, _ in _atom_data(topology)}
    for atom in topology.GetAtoms():
        atom.SetAtomMapNum(0)
        if (
            atom.GetAtomicNum() == 1
            and atom.GetNumRadicalElectrons() == 1
            and (atom.GetIdx(), _UNPAIRED_FIELD) not in existing
        ):
            group = Chem.CreateMolDataSubstanceGroup(topology, _UNPAIRED_FIELD, "1")
            group.AddAtomWithIdx(atom.GetIdx())
        if (
            atom.HasProp(METAL_UNPAIRED_ELECTRONS_PROP)
            and (atom.GetIdx(), METAL_UNPAIRED_ELECTRONS_PROP) not in existing
        ):
            group = Chem.CreateMolDataSubstanceGroup(
                topology, METAL_UNPAIRED_ELECTRONS_PROP, str(get_atom_unpaired_electrons(atom))
            )
            group.AddAtomWithIdx(atom.GetIdx())
        tag = atom.GetChiralTag()
        if (atom.GetIdx(), _COORDINATION_FIELD) in existing:
            continue
        # Wedges can be absent on dative bonds or ambiguous on an inorganic
        # center. Ordinary carbon stereocenters use the native CTAB wedge.
        if tag in _COORDINATION_TAGS or (tag in _TETRAHEDRAL and atom.GetAtomicNum() != 6):
            record = _stereo_record(atom)
            if record:
                group = Chem.CreateMolDataSubstanceGroup(topology, _COORDINATION_FIELD, record)
                group.AddAtomWithIdx(atom.GetIdx())
    return Chem.MolToMolBlock(topology, includeStereo=True, kekulize=False, forceV3000=True)


def topology_from_v3000_block(
    block: str,
    *,
    atoms: Sequence[int],
    bonds: Sequence[BondRecord],
    formal_charges: Sequence[int],
    formal_num_radicals: Sequence[int],
    coords: Sequence[tuple[float, float, float]],
    explicit_hydrogens: bool,
) -> RdMol | None:
    """Restore stereo only when the portable topology agrees with the model fields."""
    if "V3000" not in block or len(coords) != len(atoms):
        return None
    mol = Chem.MolFromMolBlock(block, sanitize=False, removeHs=False)
    if mol is None or not mol.GetNumConformers():
        return None
    if [a.GetAtomicNum() for a in mol.GetAtoms()] != list(atoms):
        return None
    if explicit_hydrogens:
        normalize_smiles_hydrogens(mol)
    restore_topology_annotations(mol, clean_stereo=True)
    if (
        get_formal_charges(mol) != list(formal_charges)
        or get_formal_num_radicals(mol) != list(formal_num_radicals)
        or mol.GetNumBonds() != len(bonds)
    ):
        return None
    for idx, (actual, expected) in enumerate(zip(get_bond_pairs(mol), bonds, strict=True)):
        if actual == expected:
            continue
        # CTAB can reverse a single bond to put a wedge at the stereocenter.
        if (
            mol.GetBondWithIdx(idx).GetBondType() != Chem.BondType.SINGLE
            or (actual[1], actual[0], actual[2], actual[3]) != expected
        ):
            return None
    # V3000 contains drawing coordinates. Always use the original model geometry.
    conf = mol.GetConformer()
    for idx, position in enumerate(coords):
        conf.SetAtomPosition(idx, position)
    conf.Set3D(explicit_hydrogens or any(z != 0 for _, _, z in coords))
    return mol


__all__ = [
    "rdmol_to_xyz",
    "restore_topology_annotations",
    "sdf_block",
    "topology_from_v3000_block",
    "topology_v3000_block",
    "xyz_block",
]
