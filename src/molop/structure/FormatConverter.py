import warnings
from typing import Any

from molgr.utils.converter import (
    METAL_UNPAIRED_ELECTRONS_PROP,
    refresh_atom_electron_property_lists,
)
from openbabel import openbabel as ob
from openbabel import pybel
from rdkit import Chem

from molop.config import moloplogger
from molop.structure.serialization import sdf_block
from molop.structure.topology import (
    COUPLED_SPIN_FIELD,
    coupled_multiplicity,
    get_formal_num_radicals,
)
from molop.structure.utils import bond_type_mapping
from molop.utils.arrays import all_finite
from molop.utils.consts import NON_METAL_DICT


DEBUG_TAG = "[FORMAT CONVERTER]"
# The SWIG config vectors take unsigned references, while the enum is signed.
_IMPLICIT_REF = ob.OBStereo.ImplicitRef & 0xFFFFFFFF
_UNPAIRED = "MOLGR_UNPAIRED_ELECTRON_COUNT"


def _copy_tetrahedral_stereo(atom: Chem.Atom, target: ob.OBMol, facade: ob.OBStereoFacade) -> None:
    center = target.GetAtom(atom.GetIdx() + 1).GetId()
    existing = facade.HasTetrahedralStereo(center)
    tag = atom.GetChiralTag()
    if tag not in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
        if existing:
            _mark_unspecified(facade.GetTetrahedralStereo(center))
        return
    order = [target.GetAtom(n.GetIdx() + 1).GetId() for n in atom.GetNeighbors()]
    if len(order) == 3:
        order.append(_IMPLICIT_REF)
    if len(order) != 4:
        return
    stereo = facade.GetTetrahedralStereo(center) if existing else ob.OBTetrahedralStereo(target)
    config = ob.OBTetrahedralConfig()
    config.center = center
    config.from_or_towards = order[0]
    config.refs = tuple(order[1:])
    config.view = ob.OBStereo.ViewFrom
    config.winding = (
        ob.OBStereo.Clockwise
        if tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW
        else ob.OBStereo.AntiClockwise
    )
    config.specified = True
    stereo.SetConfig(config)
    stereo.SetSpecified(True)
    if not existing:
        target.CloneData(stereo)


def _copy_double_stereo(bond: Chem.Bond, target: ob.OBMol, facade: ob.OBStereoFacade) -> None:
    begin, end = bond.GetBeginAtom(), bond.GetEndAtom()
    ob_bond = target.GetBond(begin.GetIdx() + 1, end.GetIdx() + 1)
    if ob_bond is None:
        raise ValueError("Double bond lost during RDKit to Open Babel conversion")
    key = ob_bond.GetId()
    existing = facade.HasCisTransStereo(key)
    refs = list(bond.GetStereoAtoms())
    tag = bond.GetStereo()
    if len(refs) != 2 or tag in (Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY):
        if existing:
            _mark_unspecified(facade.GetCisTransStereo(key))
        return
    # ShapeU has the first and third ligands trans. RDKit selects one
    # reference atom per end, independent of the order of adjacent bonds.
    order = []
    for atom, other, ref in ((begin, end, refs[0]), (end, begin, refs[1])):
        order.append(target.GetAtom(ref + 1).GetId())
        order.append(
            next(
                (
                    target.GetAtom(n.GetIdx() + 1).GetId()
                    for n in atom.GetNeighbors()
                    if n.GetIdx() not in (ref, other.GetIdx())
                ),
                _IMPLICIT_REF,
            )
        )
    if tag in (Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOZ):
        order[2], order[3] = order[3], order[2]
    stereo = facade.GetCisTransStereo(key) if existing else ob.OBCisTransStereo(target)
    config = ob.OBCisTransConfig()
    config.begin = target.GetAtom(begin.GetIdx() + 1).GetId()
    config.end = target.GetAtom(end.GetIdx() + 1).GetId()
    config.refs = tuple(order)
    config.shape = ob.OBStereo.ShapeU
    config.specified = True
    stereo.SetConfig(config)
    stereo.SetSpecified(True)
    if not existing:
        target.CloneData(stereo)


def _copy_square_planar_stereo(atom: Chem.Atom, target: ob.OBMol) -> None:
    if atom.GetDegree() != 4 or not atom.HasProp("_chiralPermutation"):
        return
    permutation = atom.GetIntProp("_chiralPermutation")
    # In Open Babel's U arrangement the first and third ligands are trans.
    # RDKit SP1, SP2 and SP3 put ligand 3, 2 and 4 opposite ligand 1.
    refs = [target.GetAtom(n.GetIdx() + 1).GetId() for n in atom.GetNeighbors()]
    if permutation == 2:
        refs[1], refs[2] = refs[2], refs[1]
    elif permutation == 3:
        refs[2], refs[3] = refs[3], refs[2]
    elif permutation != 1:
        return
    stereo = ob.OBSquarePlanarStereo(target)
    config = ob.OBSquarePlanarConfig()
    config.center = target.GetAtom(atom.GetIdx() + 1).GetId()
    config.refs = tuple(refs)
    config.shape = ob.OBStereo.ShapeU
    config.specified = True
    stereo.SetConfig(config)
    target.CloneData(stereo)


def _mark_unspecified(stereo: Any) -> None:
    # Both the stored configuration (used by the MDL writer) and the stereo
    # object (queried by the graph converter) carry a specified flag.
    config = stereo.GetConfig()
    config.specified = False
    stereo.SetConfig(config)
    stereo.SetSpecified(False)


def rdmol_to_omol(rdmol: Chem.rdchem.Mol) -> pybel.Molecule:
    """Transfer an RDKit graph to Open Babel without treating a drawing as stereo evidence."""
    graph = Chem.Mol(rdmol)
    graph.UpdatePropertyCache(strict=False)
    if any(a.HasProp(METAL_UNPAIRED_ELECTRONS_PROP) for a in graph.GetAtoms()):
        refresh_atom_electron_property_lists(graph)
    converted = pybel.readstring("sdf", sdf_block(graph, reconstructed=False))
    target = converted.OBMol
    if target.NumAtoms() != graph.GetNumAtoms():
        raise ValueError("Loss of atoms during RDKit to Open Babel conversion")
    positions = graph.GetConformer().GetPositions() if graph.GetNumConformers() else None
    radicals = get_formal_num_radicals(graph)
    stereo = ob.OBStereoFacade(target)
    for source, atom, unpaired in zip(
        graph.GetAtoms(), ob.OBMolAtomIter(target), radicals, strict=True
    ):
        if atom.GetAtomicNum() != source.GetAtomicNum():
            raise ValueError("Atom order changed during RDKit to Open Babel conversion")
        # CTAB valence defaults can add H to isolated radicals. Only count
        # hydrogens on the atom itself. Graph H atoms are already neighbors.
        atom.SetImplicitHCount(source.GetTotalNumHs())
        atom.SetIsotope(source.GetIsotope())
        atom.SetFormalCharge(source.GetFormalCharge())
        # CTAB RAD only encodes a singlet, doublet or triplet. Keep MolGR
        # metal spins in the atom annotations and in the corresponding SD list.
        if source.HasProp(METAL_UNPAIRED_ELECTRONS_PROP) or unpaired > 2:
            data = ob.OBPairData()
            data.SetAttribute(_UNPAIRED)
            data.SetValue(str(unpaired))
            atom.CloneData(data)
            atom.SetSpinMultiplicity(0)
        else:
            atom.SetSpinMultiplicity(unpaired + 1 if unpaired else 0)
        if positions is not None:
            atom.SetVector(*positions[source.GetIdx()])
        _copy_tetrahedral_stereo(source, target, stereo)
        if source.GetChiralTag() == Chem.ChiralType.CHI_SQUAREPLANAR:
            _copy_square_planar_stereo(source, target)
    if positions is None:
        target.SetDimension(0)
    unpaired_total = sum(radicals)
    target.SetTotalSpinMultiplicity(
        coupled_multiplicity(graph, unpaired_total) or unpaired_total + 1
    )
    for bond in graph.GetBonds():
        if bond.GetBondType() == Chem.BondType.DOUBLE:
            _copy_double_stereo(bond, target, stereo)
    return converted


def _copy_ob_spins(source: ob.OBMol, graph: Chem.Mol) -> None:
    if source.HasData(COUPLED_SPIN_FIELD):
        graph.SetProp(COUPLED_SPIN_FIELD, source.GetData(COUPLED_SPIN_FIELD).GetValue())
    field = source.GetData(f"atom.iprop.{METAL_UNPAIRED_ELECTRONS_PROP}")
    entries = field.GetValue().split() if field is not None else []
    changed = False
    for a, b in zip(ob.OBMolAtomIter(source), graph.GetAtoms(), strict=True):
        metal = b.GetAtomicNum() not in NON_METAL_DICT
        if a.HasData(_UNPAIRED):
            value = a.GetData(_UNPAIRED).GetValue()
        elif metal and len(entries) == graph.GetNumAtoms():
            value = entries[b.GetIdx()]
        else:
            continue
        if (
            not value.isdecimal()
            or len(value) > 3
            or int(value) > b.GetAtomicNum() - b.GetFormalCharge()
        ):
            continue
        if metal:
            b.SetNumRadicalElectrons(0)
            b.SetIntProp(METAL_UNPAIRED_ELECTRONS_PROP, int(value))
            changed = True
        else:
            b.SetNumRadicalElectrons(int(value))
    if changed:
        refresh_atom_electron_property_lists(graph)


def _copy_atom_stereo(atom: Chem.Atom, ids: list[int], facade: ob.OBStereoFacade) -> None:
    center = ids[atom.GetIdx()]
    order = [ids[n.GetIdx()] for n in atom.GetNeighbors()]
    if len(order) == 4 and facade.HasSquarePlanarStereo(center):
        square = facade.GetSquarePlanarStereo(center)
        opposite = square.GetTransRef(order[0])
        if square.GetConfig().specified and opposite in order[1:]:
            atom.SetChiralTag(Chem.ChiralType.CHI_SQUAREPLANAR)
            atom.SetIntProp("_chiralPermutation", {1: 2, 2: 1, 3: 3}[order.index(opposite)])
            return
    if len(order) not in (3, 4) or not facade.HasTetrahedralStereo(center):
        return
    stereo = facade.GetTetrahedralStereo(center)
    config = stereo.GetConfig(order[0], ob.OBStereo.Clockwise, ob.OBStereo.ViewFrom)
    if not stereo.IsSpecified() or not config.specified:
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        return
    # Place the implicit ligand last, then compare the three remaining
    # references with the RDKit bond order as seen from the first neighbor.
    if len(order) == 3:
        order.extend(ref for ref in config.refs if ref not in order)
    if len(order) != 4 or set(order[1:]) != set(config.refs):
        return
    i, j, k = map(order.index, config.refs)
    odd = ((i > j) + (j > k) + (i > k)) % 2
    atom.SetChiralTag(
        Chem.ChiralType.CHI_TETRAHEDRAL_CCW if odd else Chem.ChiralType.CHI_TETRAHEDRAL_CW
    )


def _copy_ob_geometry_and_stereo(source: ob.OBMol, graph: Chem.Mol) -> None:
    """Restore full coordinate precision and stereo including 0D inputs."""
    graph.RemoveAllConformers()
    atoms = list(ob.OBMolAtomIter(source))
    if source.GetDimension():
        conf = Chem.Conformer(len(atoms))
        conf.Set3D(source.GetDimension() == 3)
        for index, atom in enumerate(atoms):
            conf.SetAtomPosition(index, (atom.GetX(), atom.GetY(), atom.GetZ()))
        graph.AddConformer(conf)
    ids = [atom.GetId() for atom in atoms]
    facade = ob.OBStereoFacade(source)
    for rd_atom in graph.GetAtoms():
        _copy_atom_stereo(rd_atom, ids, facade)
    for bond in ob.OBMolBondIter(source):
        if not facade.HasCisTransStereo(bond.GetId()):
            continue
        stereo = facade.GetCisTransStereo(bond.GetId())
        if not stereo.IsSpecified() or not stereo.GetConfig().specified:
            continue
        rd_bond = graph.GetBondBetweenAtoms(bond.GetBeginAtomIdx() - 1, bond.GetEndAtomIdx() - 1)
        if rd_bond is None or rd_bond.GetBondType() != Chem.BondType.DOUBLE:
            continue
        refs = []
        for end in (rd_bond.GetBeginAtom(), rd_bond.GetEndAtom()):
            other = rd_bond.GetOtherAtomIdx(end.GetIdx())
            neighbors = [n.GetIdx() for n in end.GetNeighbors() if n.GetIdx() != other]
            if neighbors:
                refs.append(neighbors[0])
        if len(refs) != 2:
            continue
        start, stop = [ids[i] for i in refs]
        if stereo.IsCis(start, stop):
            tag = Chem.BondStereo.STEREOCIS
        elif stereo.IsTrans(start, stop):
            tag = Chem.BondStereo.STEREOTRANS
        else:
            continue
        rd_bond.SetStereoAtoms(*refs)
        rd_bond.SetStereo(tag)
    Chem.SetDoubleBondNeighborDirections(graph)
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)


def omol_to_rdmol_by_graph(omol: pybel.Molecule) -> Chem.rdchem.Mol | None:
    """Build directly from Open Babel atom and bond records in source order."""
    source = ob.OBMol(omol.OBMol)
    rwmol = Chem.RWMol()
    for atom in ob.OBMolAtomIter(source):
        rd_atom = Chem.Atom(atom.GetAtomicNum())
        rd_atom.SetFormalCharge(atom.GetFormalCharge())
        rd_atom.SetIsotope(atom.GetIsotope())
        rd_atom.SetNoImplicit(True)
        rd_atom.SetNumExplicitHs(atom.GetImplicitHCount())
        rd_atom.SetNumRadicalElectrons(max(0, atom.GetSpinMultiplicity() - 1))
        rwmol.AddAtom(rd_atom)
    for bond in ob.OBMolBondIter(source):
        if bond.GetBondOrder() == 9:
            order = Chem.BondType.DATIVE
        elif bond.IsAromatic():
            order = Chem.BondType.AROMATIC
        elif bond.GetBondOrder() in (0, 1, 2, 3, 4):
            order = Chem.BondType.values[bond.GetBondOrder()]
        else:
            return None
        rwmol.AddBond(bond.GetBeginAtomIdx() - 1, bond.GetEndAtomIdx() - 1, order)
    graph = rwmol.GetMol()
    if Chem.SanitizeMol(graph, catchErrors=True):
        return None
    _copy_ob_spins(source, graph)
    _copy_ob_geometry_and_stereo(source, graph)
    return graph


def _radical_count(rdmol: Chem.rdchem.Mol, target: int) -> int:
    counts = get_formal_num_radicals(rdmol)
    if (multiplicity := coupled_multiplicity(rdmol, sum(counts))) is not None:
        return multiplicity - 1
    # The legacy singlet-carbene convention only concerns RDKit radicals.
    # A recorded high-spin metal assignment must never be paired away.
    paired = sum(
        count if atom.HasProp(METAL_UNPAIRED_ELECTRONS_PROP) else count % 2
        for atom, count in zip(rdmol.GetAtoms(), counts, strict=True)
    )
    return paired if paired == target else sum(counts)


def validate_rdmol(rdmol: Chem.rdchem.Mol, total_charge=0, total_radical=0) -> bool:
    """
    Check whether the rdmol is valid or not.
    Parameters:
        rdmol (Chem.rdchem.Mol): The rdmol to be checked.
        total_charge (int): The total charge of the target molecule.
        total_radical (int): The total radical number of the target molecule.
    Returns:
        bool: Whether the rdmol is valid or not.
    """
    if Chem.SanitizeMol(rdmol, catchErrors=True) != 0:
        return False
    charge = sum(atom.GetFormalCharge() for atom in rdmol.GetAtoms())
    radical = _radical_count(rdmol, total_radical)
    moloplogger.debug(
        f"{DEBUG_TAG} | check rdmol, target charge: {total_charge} charge: {charge}, "
        f"target radical: {total_radical} radical: {radical}"
    )
    return charge == total_charge and radical == total_radical


def omol_to_rdmol(omol: pybel.Molecule, total_charge=0, total_radical=0) -> Chem.rdchem.Mol | None:
    """
    Convert a pybel molecule to a rdkit molecule.

    Parameters:
        omol (pybel.Molecule): The pybel molecule to be converted.
        total_charge (int): The total charge of the target molecule.
        total_radical (int): The total radical number of the target molecule.
    Returns:
        Chem.rdchem.Mol: The rdkit molecule.
    """
    source = ob.OBMol(omol.OBMol)
    converted = Chem.MolFromMolBlock(pybel.Molecule(ob.OBMol(source)).write("mol"), removeHs=False)
    if (
        converted is not None
        and converted.GetNumAtoms() == source.NumAtoms()
        and all(
            (a.GetAtomicNum(), a.GetFormalCharge(), a.GetIsotope(), a.GetTotalNumHs())
            == (b.GetAtomicNum(), b.GetFormalCharge(), b.GetIsotope(), b.GetImplicitHCount())
            for a, b in zip(converted.GetAtoms(), ob.OBMolAtomIter(source), strict=True)
        )
    ):
        _copy_ob_spins(source, converted)
        if validate_rdmol(converted, total_charge, total_radical):
            _copy_ob_geometry_and_stereo(source, converted)
            return converted
    graph = omol_to_rdmol_by_graph(omol)
    return (
        graph if graph is not None and validate_rdmol(graph, total_charge, total_radical) else None
    )


def rdmol_to_gjf_geom(rdmol: Chem.rdchem.Mol, total_radical=0) -> str:
    """
    Convert a rdkit molecule to a gjf geometry block.

    Parameters:
        rdmol (Chem.rdchem.Mol): The rdkit molecule to be converted.
        total_radical (int): The total radical number of the target molecule.
    Returns:
        str: The gjf geometry block.
    """
    positions = rdmol.GetConformer().GetPositions()
    if not all_finite(positions):
        raise ValueError("Gaussian geometry requires finite coordinates")
    if any(_gjf_omits_hydrogens(atom) for atom in rdmol.GetAtoms()):
        warnings.warn(
            "Gaussian geometry omits hydrogen counts without separate atom coordinates.",
            RuntimeWarning,
            stacklevel=2,
        )
    charge = sum(atom.GetFormalCharge() for atom in rdmol.GetAtoms())
    radical = _radical_count(rdmol, total_radical)
    spin_multiplicity = radical + 1
    return f"{charge} {spin_multiplicity}\n" + "\n".join(
        [
            f"{atom:10s}{x:18.10f}{y:18.10f}{z:18.10f}"
            for atom, (x, y, z) in zip(
                [atom.GetSymbol() for atom in rdmol.GetAtoms()],
                positions,
                strict=True,
            )
        ]
    )


def rdmol_to_gjf_connectivity(rdmol: Chem.rdchem.Mol) -> str:
    """
    Convert a rdkit molecule to a gjf connectivity block.

    Parameters:
        rdmol (Chem.rdchem.Mol): The rdkit molecule to be converted.
    Returns:
        str: The gjf connectivity block.
    """
    text, directional = _gjf_connectivity(rdmol)
    if directional:
        warnings.warn(
            "Gaussian connectivity writes dative bonds as order 1.0 without their direction.",
            RuntimeWarning,
            stacklevel=2,
        )
    if any(
        atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for atom in rdmol.GetAtoms()
    ) or any(_gjf_omits_bond_stereo(bond) for bond in rdmol.GetBonds()):
        warnings.warn(
            "Gaussian connectivity cannot encode explicit stereochemistry.",
            RuntimeWarning,
            stacklevel=2,
        )
    return text


def _gjf_omits_hydrogens(atom: Chem.Atom) -> bool:
    return atom.GetNumExplicitHs() > 0 or (
        not atom.NeedsUpdatePropertyCache() and atom.GetNumImplicitHs() > 0
    )


def _gjf_omits_bond_stereo(bond: Chem.Bond) -> bool:
    return bond.GetStereo() != Chem.BondStereo.STEREONONE or bond.GetBondDir() != Chem.BondDir.NONE


_GJF_DATIVE = frozenset(
    (Chem.BondType.DATIVE, Chem.BondType.DATIVEONE, Chem.BondType.DATIVEL, Chem.BondType.DATIVER)
)


def _gjf_connectivity(rdmol: Chem.rdchem.Mol) -> tuple[str, bool]:
    """Report directional bonds to both the standalone converter and the writer."""
    lines = []
    directional = False
    for atom_idx in range(rdmol.GetNumAtoms()):
        atom = rdmol.GetAtomWithIdx(atom_idx)
        gjf_idx = atom_idx + 1
        line_parts = [str(gjf_idx)]
        for bond in atom.GetBonds():
            begin_idx = bond.GetBeginAtomIdx()
            end_idx = bond.GetEndAtomIdx()
            neighbor_idx = end_idx if begin_idx == atom_idx else begin_idx
            # Gaussian lists each bond once, on the lower-numbered atom.
            if neighbor_idx < atom_idx:
                continue
            gjf_neighbor_idx = neighbor_idx + 1
            btype = bond.GetBondType()
            if btype not in bond_type_mapping:
                raise ValueError(
                    f"Gaussian connectivity cannot represent {btype} bond "
                    f"{gjf_idx}-{gjf_neighbor_idx}"
                )
            directional |= btype in _GJF_DATIVE
            order = bond_type_mapping[btype]
            line_parts.append(f"{gjf_neighbor_idx} {order}")
        lines.append(" ".join(line_parts))
    return "\n".join(lines), directional
