"""Scientific structure serialization helpers."""

from __future__ import annotations

import math
import textwrap
from collections.abc import Iterable, Sequence

from molgr.utils.converter import (
    METAL_UNPAIRED_ELECTRONS_PROP,
    get_atom_unpaired_electrons,
    refresh_atom_electron_property_lists,
)
from molgr.utils.smiles import normalize_smiles_hydrogens
from rdkit import Chem

from molop.structure.contracts import BondRecord
from molop.structure.topology import (
    COUPLED_SPIN_FIELD,
    get_bond_pairs,
    get_formal_charges,
    get_formal_num_radicals,
)
from molop.utils.consts import NON_METAL_DICT
from molop.utils.types import RdMol


_STEREO_PROPERTY = "MolOP_ATOM_STEREO"
_ALKENE_PROPERTY = "MolOP_DOUBLE_BOND_STEREO"
_ALKENE_TAGS = {
    "E": Chem.BondStereo.STEREOE,
    "Z": Chem.BondStereo.STEREOZ,
    "CIS": Chem.BondStereo.STEREOCIS,
    "TRANS": Chem.BondStereo.STEREOTRANS,
}
_COORDINATION_FIELD = "MolOP_COORDINATION_STEREO"
_EXPLICIT_H_FIELD = "MolOP_EXPLICIT_H_COUNT"
_UNPAIRED_FIELD = "MOLGR_UNPAIRED_ELECTRON_COUNT"
_TOPOLOGY_FIELDS = {
    COUPLED_SPIN_FIELD,
    _ALKENE_PROPERTY,
    _COORDINATION_FIELD,
    _EXPLICIT_H_FIELD,
    METAL_UNPAIRED_ELECTRONS_PROP,
    _UNPAIRED_FIELD,
}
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
        if name not in _TOPOLOGY_FIELDS:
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
    if atom.HasProp("_CIPCode"):
        atom.ClearProp("_CIPCode")


def _alkene_site(atom: Chem.Atom) -> str:
    """Identify one alkene end and its ligands in the indexed connection table."""
    return ".".join(
        f"{a.GetIdx() + 1}:{a.GetAtomicNum()}:{a.GetIsotope()}:{a.GetFormalCharge()}"
        for a in (atom, *atom.GetNeighbors())
    )


def _record_alkene_stereo(mol: RdMol, *, portable: bool = False) -> None:
    """Keep the assignment and both selected ligands when CTAB cannot encode them."""
    if mol.HasProp(_ALKENE_PROPERTY):
        mol.ClearProp(_ALKENE_PROPERTY)
    is_3d = mol.GetNumConformers() and mol.GetConformer().Is3D()
    rows = []
    for bond in mol.GetBonds():
        if (
            bond.GetBondType() != Chem.BondType.DOUBLE
            or bond.GetStereo() not in _ALKENE_TAGS.values()
        ):
            continue
        # 3D readers may infer E/Z from rounded coordinates. Even a 2D
        # drawing cannot identify which ligand pair a cis/trans label used.
        if not is_3d and bond.GetStereo() not in (
            Chem.BondStereo.STEREOCIS,
            Chem.BondStereo.STEREOTRANS,
        ):
            continue
        refs = bond.GetStereoAtoms()
        if len(refs) != 2:
            continue
        tag = next(name for name, value in _ALKENE_TAGS.items() if value == bond.GetStereo())
        record = (
            f"{bond.GetIdx() + 1} {tag} {refs[0] + 1} {refs[1] + 1} "
            f"{_alkene_site(bond.GetBeginAtom())} {_alkene_site(bond.GetEndAtom())}"
        )
        if portable:
            group = Chem.CreateMolDataSubstanceGroup(mol, _ALKENE_PROPERTY, record)
            group.AddAtomWithIdx(bond.GetBeginAtomIdx())
        else:
            rows.append(record)
    if rows:
        mol.SetProp(_ALKENE_PROPERTY, "\n".join(rows))


def _restore_alkene_stereo(mol: RdMol, records: list[tuple[int | None, str]]) -> None:
    if mol.HasProp(_ALKENE_PROPERTY):
        records.extend((None, line) for line in mol.GetProp(_ALKENE_PROPERTY).splitlines())
    changed = False
    for site, row in records:
        fields = row.split()
        if len(fields) != 6 or fields[1] not in _ALKENE_TAGS:
            continue
        index, tag, first, last, left, right = fields
        if not all(v.isdecimal() and len(v) <= 9 for v in (index, first, last)):
            continue
        if not 1 <= int(index) <= mol.GetNumBonds():
            continue
        bond = mol.GetBondWithIdx(int(index) - 1)
        begin, end = bond.GetBeginAtom(), bond.GetEndAtom()
        if (
            bond.GetBondType() != Chem.BondType.DOUBLE
            or (site is not None and site != begin.GetIdx())
            or _alkene_site(begin) != left
            or _alkene_site(end) != right
            or int(first) - 1
            not in {a.GetIdx() for a in begin.GetNeighbors() if a.GetIdx() != end.GetIdx()}
            or int(last) - 1
            not in {a.GetIdx() for a in end.GetNeighbors() if a.GetIdx() != begin.GetIdx()}
        ):
            continue
        bond.SetStereoAtoms(int(first) - 1, int(last) - 1)
        bond.SetStereo(_ALKENE_TAGS[tag])
        changed = True
    if changed:
        for bond in mol.GetBonds():
            if bond.GetBondDir() in (Chem.BondDir.ENDDOWNRIGHT, Chem.BondDir.ENDUPRIGHT):
                bond.SetBondDir(Chem.BondDir.NONE)
        Chem.SetDoubleBondNeighborDirections(mol)


def _needs_radical_record(atom: Chem.Atom, count: int) -> bool:
    # CTAB can omit RAD on isolated atoms and cannot represent counts above two.
    return (
        0 < count <= atom.GetAtomicNum() - atom.GetFormalCharge()
        and not atom.HasProp(METAL_UNPAIRED_ELECTRONS_PROP)
        and (count > 2 or (not atom.GetDegree() and not atom.GetNumExplicitHs()))
    )


def _hydrogen_site(atom: Chem.Atom) -> str:
    neighbors = sorted(neighbor.GetIdx() + 1 for neighbor in atom.GetNeighbors())
    return " ".join(
        map(str, (atom.GetAtomicNum(), atom.GetIsotope(), atom.GetFormalCharge(), *neighbors))
    )


def _prepare_topology_groups(mol: RdMol) -> None:
    """Remove stale topology records before writing the current graph."""
    groups = Chem.GetMolSubstanceGroups(mol)
    other_groups = [
        group
        for group in groups
        if not group.HasProp("FIELDNAME") or group.GetProp("FIELDNAME") not in _TOPOLOGY_FIELDS
    ]
    if len(other_groups) != len(groups):
        Chem.ClearMolSubstanceGroups(mol)
        for group in other_groups:
            Chem.AddMolSubstanceGroup(mol, group)
    # CTAB may discard the H in [nH] or turn [13CH3] into an implicitly
    # hydrogenated carbon. Extra atom nodes would change all source indices.
    for atom in mol.GetAtoms():
        if count := atom.GetNumExplicitHs():
            record = f"{count} {int(atom.GetNoImplicit())} {_hydrogen_site(atom)}"
            group = Chem.CreateMolDataSubstanceGroup(mol, _EXPLICIT_H_FIELD, record)
            group.AddAtomWithIdx(atom.GetIdx())


def _restore_explicit_hydrogens(atom: Chem.Atom, record: str) -> None:
    count, _, remainder = record.partition(" ")
    fixed, _, site = remainder.partition(" ")
    if not (
        site == _hydrogen_site(atom)
        and fixed in {"0", "1"}
        and count.isdecimal()
        and len(count) <= 3
        and 0 < int(count) <= 255
    ):
        return
    # A fixed count must agree with both increases and decreases in valence.
    # Aromatic [nH] can lose its only H in a CTAB with aromatic bonds.
    atom.UpdatePropertyCache(strict=False)
    total = atom.GetTotalNumHs()
    explicit = int(count)
    if fixed == "1" and explicit < total:
        return
    if explicit > total and not (atom.GetIsAromatic() and explicit == 1):
        return
    atom.SetNumExplicitHs(explicit)
    atom.SetNoImplicit(fixed == "1")


def create_bond_double_property_list(mol: RdMol, name: str) -> None:
    create = getattr(Chem, "CreateBondDoublePropertyList", None)
    if create is not None:
        create(mol, name)
        return
    # Older RDKit releases support bond properties but lack the SDF list
    # writer. Match RDKit's default 190-character buffer and missing marker.
    values = " ".join(
        format(bond.GetDoubleProp(name), ".17g") if bond.HasProp(name) else "n/a"
        for bond in mol.GetBonds()
    )
    mol.SetProp(f"bond.dprop.{name}", textwrap.fill(values, width=188, break_on_hyphens=False))


_SD_PROPERTY_SETTERS = {
    "prop": "SetProp",
    "dprop": "SetDoubleProp",
    "iprop": "SetIntProp",
    "bprop": "SetBoolProp",
}


def _sd_list_value(kind: str, token: str) -> str | float | int | bool:
    if kind == "prop":
        return token
    if kind == "bprop":
        if token not in {"0", "1"}:
            raise ValueError("Expected a boolean SD value")
        return token == "1"
    if "_" in token:
        raise ValueError("Invalid numeric SD value")
    if kind == "iprop":
        integer = int(token)
        if not -(2**31) <= integer < 2**31:
            raise ValueError("SD integer out of range")
        return integer
    number = float(token)
    if not math.isfinite(number):
        raise ValueError("Non-finite SD value")
    return number


def _restore_sd_property_lists(mol: RdMol) -> None:
    """Restore typed atom and bond columns only after checking every entry."""
    for field in mol.GetPropNames():
        level, _, key = field.partition(".")
        kind, _, name = key.partition(".")
        if level not in {"atom", "bond"} or kind not in _SD_PROPERTY_SETTERS or not name:
            continue
        count = mol.GetNumAtoms() if level == "atom" else mol.GetNumBonds()
        tokens = mol.GetProp(field).split()
        missing = "n/a"
        # A missing-value marker is an extra token. A bracketed label such
        # as [Cl-] can also be the first value in a string column.
        if len(tokens) == count + 1 and tokens[0].startswith("[") and tokens[0].endswith("]"):
            missing = tokens.pop(0)[1:-1]
        if len(tokens) != count:
            continue
        try:
            values = [None if token == missing else _sd_list_value(kind, token) for token in tokens]
        except ValueError:
            continue
        setter = _SD_PROPERTY_SETTERS[kind]
        sites = mol.GetAtoms() if level == "atom" else mol.GetBonds()
        for site, value in zip(sites, values, strict=True):
            if value is not None:
                getattr(site, setter)(name, value)


def restore_topology_annotations(mol: RdMol, *, clean_stereo: bool = False) -> None:
    """Resolve directional bonds and read atom data without sanitizing the graph."""
    _restore_sd_property_lists(mol)
    # With sanitize=False RDKit sets the aromatic bond flags, but can leave
    # both endpoints aliphatic. Set the flags before evaluating valence.
    for bond in mol.GetBonds():
        if bond.GetIsAromatic():
            bond.GetBeginAtom().SetIsAromatic(True)
            bond.GetEndAtom().SetIsAromatic(True)
    records = list(_atom_data(mol))
    for idx, name, record in records:
        if name == _EXPLICIT_H_FIELD:
            _restore_explicit_hydrogens(mol.GetAtomWithIdx(idx), record)
    mol.UpdatePropertyCache(strict=False)
    Chem.GetSymmSSSR(mol)
    # With sanitize=False the reader keeps the bond directions, but leaves
    # E/Z unset until stereo assignment. Restore explicit atom tags last.
    Chem.AssignStereochemistry(mol, cleanIt=clean_stereo, force=True)
    spin_restored = False
    alkenes: list[tuple[int | None, str]] = []
    for idx, name, value in records:
        atom = mol.GetAtomWithIdx(idx)
        if name == COUPLED_SPIN_FIELD:
            if not mol.HasProp(name):
                mol.SetProp(name, value)
            continue
        if name == _EXPLICIT_H_FIELD:
            continue
        if name == _ALKENE_PROPERTY:
            alkenes.append((idx, value))
            continue
        if name == _UNPAIRED_FIELD:
            if (
                not atom.HasProp(name)
                and value.isdecimal()
                and len(value) <= 3
                and _needs_radical_record(atom, int(value))
            ):
                atom.SetIntProp(name, int(value))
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
        if atom.HasProp(_UNPAIRED_FIELD):
            value = atom.GetProp(_UNPAIRED_FIELD)
            if value.isdecimal() and len(value) <= 3 and _needs_radical_record(atom, int(value)):
                atom.SetNumRadicalElectrons(int(value))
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
    if mol.HasProp(f"atom.prop.{_STEREO_PROPERTY}") or any(
        name == _COORDINATION_FIELD for _, name, _ in records
    ):
        Chem.AssignStereochemistry(mol, cleanIt=False, force=True)
    _restore_alkene_stereo(mol, alkenes)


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


def read_sdf_graph(block: str) -> RdMol | None:
    """Read a single SD record with the same property handling used for export checks."""
    supplier = Chem.SDMolSupplier()
    supplier.SetData(block, removeHs=False, sanitize=False)
    # SetData resets the options. Read raw fields first so an oversized
    # property list cannot consume all subsequent SD fields.
    supplier.SetProcessPropertyLists(False)
    graph = next(supplier, None)
    if graph is not None:
        restore_topology_annotations(graph)
    return graph


def sdf_block(mol: RdMol, *, reconstructed: bool) -> str:
    """Preserve stereo and radical assignments that CTAB alone can lose."""
    preserve_all_stereo = (
        reconstructed
        or mol.HasProp(f"atom.prop.{_STEREO_PROPERTY}")
        or any(name == _COORDINATION_FIELD for _, name, _ in _atom_data(mol))
    )
    graph = Chem.Mol(mol)
    _prepare_topology_groups(graph)
    _record_alkene_stereo(graph)
    is_3d = graph.GetNumConformers() and graph.GetConformer().Is3D()
    # RDKit perceives stereo again from rounded 3D coordinates on input. Retain
    # the original ligand order so edits to the connectivity invalidate the tag.
    annotated = False
    for atom in graph.GetAtoms():
        count = atom.GetNumRadicalElectrons()
        if _needs_radical_record(atom, count) or atom.HasProp(_UNPAIRED_FIELD):
            atom.SetIntProp(_UNPAIRED_FIELD, count)
        if (
            not preserve_all_stereo
            and atom.GetChiralTag() not in _COORDINATION_TAGS
            and not (is_3d and atom.GetChiralTag() in _TETRAHEDRAL)
        ):
            continue
        if record := _stereo_record(atom):
            atom.SetProp(_STEREO_PROPERTY, record.replace(" ", "."))
            annotated = True
        elif atom.HasProp(_STEREO_PROPERTY):
            atom.ClearProp(_STEREO_PROPERTY)
    refresh_atom_electron_property_lists(graph)
    if annotated:
        Chem.CreateAtomStringPropertyList(graph, _STEREO_PROPERTY)
    elif graph.HasProp(f"atom.prop.{_STEREO_PROPERTY}"):
        graph.ClearProp(f"atom.prop.{_STEREO_PROPERTY}")
    return Chem.SDWriter.GetText(graph, kekulize=not preserve_all_stereo)


def topology_v3000_block(mol: RdMol) -> str:
    """Write a map-free topology with the original bond orders and assigned stereo."""
    topology = Chem.Mol(mol)
    topology.RemoveAllConformers()
    _prepare_topology_groups(topology)
    _record_alkene_stereo(topology, portable=True)
    if topology.HasProp(COUPLED_SPIN_FIELD) and topology.GetNumAtoms():
        # V3000 mol blocks lack the SD data section, so use a data SGroup.
        group = Chem.CreateMolDataSubstanceGroup(
            topology, COUPLED_SPIN_FIELD, topology.GetProp(COUPLED_SPIN_FIELD)
        )
        group.AddAtomWithIdx(0)
    if topology.HasProp("_Name"):
        topology.ClearProp("_Name")
    for atom in topology.GetAtoms():
        atom.SetAtomMapNum(0)
        if _needs_radical_record(atom, atom.GetNumRadicalElectrons()):
            group = Chem.CreateMolDataSubstanceGroup(
                topology, _UNPAIRED_FIELD, str(atom.GetNumRadicalElectrons())
            )
            group.AddAtomWithIdx(atom.GetIdx())
        if atom.HasProp(METAL_UNPAIRED_ELECTRONS_PROP):
            group = Chem.CreateMolDataSubstanceGroup(
                topology, METAL_UNPAIRED_ELECTRONS_PROP, str(get_atom_unpaired_electrons(atom))
            )
            group.AddAtomWithIdx(atom.GetIdx())
        tag = atom.GetChiralTag()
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
    if "V3000" not in block or len(coords) not in (0, len(atoms)):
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
        # A writer may add CFG=2 to prevent a 2D drawing from assigning E/Z
        # to an unspecified double bond. Restore the source's exact flag.
        bond = mol.GetBondWithIdx(idx)
        if (
            actual[:3] == expected[:3]
            and bond.GetBondType() == Chem.BondType.DOUBLE
            and bond.GetStereo() == Chem.BondStereo.STEREOANY
            and expected[3] == Chem.BondStereo.STEREONONE
        ):
            bond.SetStereo(Chem.BondStereo.STEREONONE)
            bond.SetBondDir(Chem.BondDir.NONE)
            continue
        # CTAB can reverse a single bond to put a wedge at the stereocenter.
        if (
            mol.GetBondWithIdx(idx).GetBondType() != Chem.BondType.SINGLE
            or (actual[1], actual[0], actual[2], actual[3]) != expected
        ):
            return None
    # V3000 contains drawing coordinates. Always use the original model geometry.
    if not len(coords):
        mol.RemoveAllConformers()
        return mol
    conf = mol.GetConformer()
    for idx, position in enumerate(coords):
        conf.SetAtomPosition(idx, tuple(map(float, position)))
    conf.Set3D(explicit_hydrogens or any(z != 0 for _, _, z in coords))
    return mol


__all__ = [
    "create_bond_double_property_list",
    "rdmol_to_xyz",
    "read_sdf_graph",
    "restore_topology_annotations",
    "sdf_block",
    "topology_from_v3000_block",
    "topology_v3000_block",
    "xyz_block",
]
