"""Scientific structure serialization helpers."""

from __future__ import annotations

import math
import re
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
    coupled_multiplicity,
    get_bond_pairs,
    get_formal_charges,
    get_formal_num_radicals,
    record_coupled_spin,
)
from molop.utils.consts import NON_METAL_DICT
from molop.utils.types import RdMol


_STEREO_PROPERTY = "MolOP_ATOM_STEREO"
_MDL_SINGLET = "_MolOP_MDLSinglet"
_LINE_BREAK = re.compile(r"\r\n|[\n\r\v\f\x1c-\x1e\x85\u2028\u2029]")
_BLANK_OR_DELIMITER = re.compile(r"\s*(?:[$]{4}\s*)?")
_SDF_BOND_TYPES = {
    Chem.BondType.UNSPECIFIED,
    Chem.BondType.SINGLE,
    Chem.BondType.DOUBLE,
    Chem.BondType.TRIPLE,
    Chem.BondType.AROMATIC,
    Chem.BondType.DATIVE,
    Chem.BondType.HYDROGEN,
    Chem.BondType.ZERO,
}
_AROMATIC_PROPERTY = "MolOP_AROMATIC_BONDS"
_ALKENE_PROPERTY = "MolOP_DOUBLE_BOND_STEREO"
_UNASSIGNED_ALKENES = {
    "NONE": Chem.BondStereo.STEREONONE,
    "ANY": Chem.BondStereo.STEREOANY,
}
_ALKENE_TAGS = {
    "E": Chem.BondStereo.STEREOE,
    "Z": Chem.BondStereo.STEREOZ,
    "CIS": Chem.BondStereo.STEREOCIS,
    "TRANS": Chem.BondStereo.STEREOTRANS,
}
COORDINATION_STEREO_FIELD = "MolOP_COORDINATION_STEREO"
EXPLICIT_H_FIELD = "MolOP_EXPLICIT_H_COUNT"
_UNPAIRED_FIELD = "MOLGR_UNPAIRED_ELECTRON_COUNT"
_TOPOLOGY_FIELDS = {
    COUPLED_SPIN_FIELD,
    _MDL_SINGLET,
    _ALKENE_PROPERTY,
    COORDINATION_STEREO_FIELD,
    EXPLICIT_H_FIELD,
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
    # Open Babel can write SD data but may discard CTAB data groups.
    if mol.HasProp(EXPLICIT_H_FIELD):
        for row in mol.GetProp(EXPLICIT_H_FIELD).splitlines():
            index, _, data = row.partition(" ")
            if index.isdecimal() and len(index) <= 9 and 0 < int(index) <= mol.GetNumAtoms():
                yield int(index) - 1, EXPLICIT_H_FIELD, data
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


def stereo_record(atom: Chem.Atom) -> str | None:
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


def restore_stereo_record(atom: Chem.Atom, record: str) -> None:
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


def _record_aromatic_bonds(mol: RdMol) -> None:
    """Keep a portable Kekulé CTAB and the original aromatic edge set."""
    if mol.HasProp(_AROMATIC_PROPERTY):
        mol.ClearProp(_AROMATIC_PROPERTY)
    pairs = [
        f"{bond.GetBeginAtomIdx() + 1} {bond.GetEndAtomIdx() + 1}"
        for bond in mol.GetBonds()
        if bond.GetBondType() == Chem.BondType.AROMATIC
    ]
    if pairs:
        mol.SetProp(_AROMATIC_PROPERTY, "\n".join(pairs))


def _restore_aromatic_bonds(mol: RdMol) -> None:
    """Honor only complete aromatic components still supported by the CTAB."""
    if not mol.HasProp(_AROMATIC_PROPERTY):
        return
    lines = mol.GetProp(_AROMATIC_PROPERTY).splitlines()
    mol.ClearProp(_AROMATIC_PROPERTY)
    if not lines or len(lines) > mol.GetNumBonds():
        return
    marked: set[int] = set()
    sites: set[int] = set()
    for line in lines:
        parts = line.split()
        if len(parts) != 2 or not all(v.isdecimal() and len(v) <= 9 for v in parts):
            return
        a, b = (int(v) - 1 for v in parts)
        if not (0 <= a < mol.GetNumAtoms() and 0 <= b < mol.GetNumAtoms() and a != b):
            return
        edge = mol.GetBondBetweenAtoms(a, b)
        if edge is None or not edge.IsInRing() or edge.GetIdx() in marked:
            return
        sites.update((a, b))
        marked.add(edge.GetIdx())
    # External edits may have saturated a ring or changed its charge.
    # Perceive on a copy so unrelated explicit single/double bonds stay literal.
    checked = Chem.Mol(mol)
    try:
        Chem.SetAromaticity(checked)
    except (ValueError, RuntimeError):
        return
    actual = {
        bond.GetIdx()
        for bond in checked.GetBonds()
        if bond.GetIsAromatic()
        and (bond.GetBeginAtomIdx() in sites or bond.GetEndAtomIdx() in sites)
    }
    if marked != actual:
        return
    counts = {i: mol.GetAtomWithIdx(i).GetTotalNumHs() for i in sites}
    for idx in marked:
        bond = mol.GetBondWithIdx(idx)
        bond.SetBondType(Chem.BondType.AROMATIC)
        bond.SetIsAromatic(True)
    for i, count in counts.items():
        atom = mol.GetAtomWithIdx(i)
        atom.SetIsAromatic(True)
        atom.UpdatePropertyCache(strict=False)
        if atom.GetTotalNumHs() != count:
            atom.SetNumExplicitHs(count)
            atom.SetNoImplicit(True)
            atom.UpdatePropertyCache(strict=False)


def _record_alkene_stereo(mol: RdMol, *, portable: bool = False) -> None:
    """Keep the assignment and both selected ligands when CTAB cannot encode them."""
    if mol.HasProp(_ALKENE_PROPERTY):
        mol.ClearProp(_ALKENE_PROPERTY)
    rows = []
    potential: set[int] | None = None
    for bond in mol.GetBonds():
        if bond.GetBondType() != Chem.BondType.DOUBLE:
            continue
        stereo = bond.GetStereo()
        if stereo in _UNASSIGNED_ALKENES.values():
            if stereo == Chem.BondStereo.STEREONONE:
                if min(bond.GetBeginAtom().GetDegree(), bond.GetEndAtom().GetDegree()) < 2:
                    continue
                if potential is None:
                    potential = {
                        item.centeredOn
                        for item in Chem.FindPotentialStereo(Chem.Mol(mol))
                        if item.type == Chem.StereoType.Bond_Double
                    }
                # An adjacent E/Z assignment can make a plain double bond
                # appear stereospecific in the drawing. Cross only potential
                # stereo bonds and retain the original state in the SD field.
                if bond.GetIdx() in potential:
                    bond.SetStereo(Chem.BondStereo.STEREOANY)
                    bond.SetBondDir(Chem.BondDir.EITHERDOUBLE)
            if portable:
                # The model already stores the original state in its bond tuples.
                continue
            tag = "NONE" if stereo == Chem.BondStereo.STEREONONE else "ANY"
            first = last = 0
        elif stereo in _ALKENE_TAGS.values():
            # The portable topology regenerates its drawing without the
            # supplied coordinates and needs only relative ligand labels.
            if portable and stereo in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ):
                continue
            refs = bond.GetStereoAtoms()
            if len(refs) != 2:
                continue
            tag = next(name for name, value in _ALKENE_TAGS.items() if value == stereo)
            first, last = refs[0] + 1, refs[1] + 1
        else:
            continue
        record = (
            f"{bond.GetIdx() + 1} {tag} {first} {last} "
            f"{_alkene_site(bond.GetBeginAtom())} {_alkene_site(bond.GetEndAtom())}"
        )
        if portable:
            group = Chem.CreateMolDataSubstanceGroup(mol, _ALKENE_PROPERTY, record)
            group.AddAtomWithIdx(bond.GetBeginAtomIdx())
        else:
            rows.append(record)
    if rows:
        mol.SetProp(_ALKENE_PROPERTY, "\n".join(rows))


def _alkene_atom(mol: RdMol, record: str) -> Chem.Atom | None:
    """Match the annotated site even if a writer sorted the connection table."""
    index = record.partition(":")[0]
    if not index.isdecimal() or len(index) > 9 or not 1 <= int(index) <= mol.GetNumAtoms():
        return None
    atom = mol.GetAtomWithIdx(int(index) - 1)
    site, *neighbors = record.split(".")
    actual, *ligands = _alkene_site(atom).split(".")
    if site != actual or sorted(neighbors) != sorted(ligands):
        return None
    return atom


def _restore_alkene_stereo(mol: RdMol, records: list[tuple[int | None, str]]) -> None:
    if mol.HasProp(_ALKENE_PROPERTY):
        records.extend((None, line) for line in mol.GetProp(_ALKENE_PROPERTY).splitlines())
    changed = False
    for site, row in records:
        fields = row.split()
        if len(fields) != 6:
            continue
        index, tag, first, last, left, right = fields
        if not all(v.isdecimal() and len(v) <= 9 for v in (index, first, last)):
            continue
        if not 1 <= int(index) <= mol.GetNumBonds():
            continue
        # Open Babel can reorder bonds by endpoint. An index alone may now
        # refer to another bond (e.g. the edge closing an earlier ring).
        begin, end = _alkene_atom(mol, left), _alkene_atom(mol, right)
        if begin is None or end is None or (site is not None and site != begin.GetIdx()):
            continue
        bond = mol.GetBondBetweenAtoms(begin.GetIdx(), end.GetIdx())
        if bond is None or bond.GetBondType() != Chem.BondType.DOUBLE:
            continue
        if bond.GetBeginAtomIdx() != begin.GetIdx():
            begin, end = end, begin
            first, last = last, first
        if tag in _UNASSIGNED_ALKENES:
            # An external edit may have assigned a formerly unknown bond.
            if first == last == "0" and bond.GetStereo() in _UNASSIGNED_ALKENES.values():
                bond.SetStereo(_UNASSIGNED_ALKENES[tag])
                bond.SetBondDir(Chem.BondDir.NONE if tag == "NONE" else Chem.BondDir.EITHERDOUBLE)
            continue
        if (
            tag not in _ALKENE_TAGS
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
        if record := explicit_hydrogen_record(atom):
            group = Chem.CreateMolDataSubstanceGroup(mol, EXPLICIT_H_FIELD, record)
            group.AddAtomWithIdx(atom.GetIdx())


def explicit_hydrogen_record(atom: Chem.Atom) -> str | None:
    """Keep bracket hydrogens distinct from implicit H and graph vertices."""
    if count := atom.GetNumExplicitHs():
        return f"{count} {int(atom.GetNoImplicit())} {_hydrogen_site(atom)}"
    return None


def restore_explicit_hydrogens(atom: Chem.Atom, record: str) -> None:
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


def _needs_smiles_symbol(atom: Chem.Atom) -> bool:
    # For a neutral, under-valent organic-subset atom, NoImplicit alone
    # does not force brackets. A bare oxygen would read back as water.
    return (
        atom.GetNoImplicit()
        and atom.GetAtomicNum() in (5, 6, 7, 8, 9, 15, 16, 17, 35, 53)
        and not atom.HasProp("smilesSymbol")
        and not atom.GetIsAromatic()
        and not atom.GetFormalCharge()
        and not atom.GetNumExplicitHs()
        and not atom.GetNumRadicalElectrons()
        and atom.GetTotalValence() < Chem.GetPeriodicTable().GetDefaultValence(atom.GetAtomicNum())
    )


def smiles_graph(mol: RdMol) -> RdMol:
    """Preserve explicit H exclusions without mutating a caller's chemical graph."""
    graph = mol
    if mol.NeedsUpdatePropertyCache():
        graph = Chem.Mol(mol)
        graph.UpdatePropertyCache(strict=False)
    for atom in graph.GetAtoms():
        if _needs_smiles_symbol(atom):
            if graph is mol:
                graph = Chem.Mol(mol)
            graph.GetAtomWithIdx(atom.GetIdx()).SetProp("smilesSymbol", atom.GetSymbol())
    return graph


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
    if mol.HasProp(EXPLICIT_H_FIELD):
        mol.ClearProp(EXPLICIT_H_FIELD)
    for idx, name, record in records:
        if name == EXPLICIT_H_FIELD:
            restore_explicit_hydrogens(mol.GetAtomWithIdx(idx), record)
    mol.UpdatePropertyCache(strict=False)
    Chem.GetSymmSSSR(mol)
    _restore_aromatic_bonds(mol)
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
        if name == EXPLICIT_H_FIELD:
            continue
        if name == _MDL_SINGLET:
            if value == "1":
                atom.SetBoolProp(_MDL_SINGLET, True)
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
        restore_stereo_record(atom, value)
    if spin_restored:
        refresh_atom_electron_property_lists(mol)
    for atom in mol.GetAtoms():
        if atom.HasProp(_STEREO_PROPERTY):
            restore_stereo_record(atom, atom.GetProp(_STEREO_PROPERTY).replace(".", " "))
        if atom.HasProp(_UNPAIRED_FIELD):
            value = atom.GetProp(_UNPAIRED_FIELD)
            if value.isdecimal() and len(value) <= 3 and _needs_radical_record(atom, int(value)):
                atom.SetNumRadicalElectrons(int(value))
        if _needs_smiles_symbol(atom):
            atom.SetProp("smilesSymbol", atom.GetSymbol())
    if mol.HasProp(f"atom.prop.{_STEREO_PROPERTY}") or any(
        name == COORDINATION_STEREO_FIELD for _, name, _ in records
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
        # An unsanitized 3D CTAB can carry tentative tags even on methyl
        # carbons and directional bonds beside a symmetric imine. Remove
        # these before restoring any explicit MolOP stereo assignments.
        is_3d = bool(graph.GetNumConformers() and graph.GetConformer().Is3D())
        restore_topology_annotations(graph, clean_stereo=is_3d)
    return graph


def restore_mdl_singlets(mol: RdMol, sites: set[int]) -> None:
    """Preserve the distinction between MDL RAD=1 and RAD=3 lost by RDKit."""
    radicals = get_formal_num_radicals(mol)
    if any(index >= len(radicals) or radicals[index] != 2 for index in sites):
        raise ValueError("SDF RAD=1 conflicts with the local electron count.")
    # Both codes give RDKit two local electrons. A singlet contributes no
    # net spin, while other sites follow the usual parallel-spin default.
    unpaired = sum(radicals)
    maximum = unpaired + 1 - 2 * len(sites)
    declared = coupled_multiplicity(mol, unpaired)
    if declared is not None and declared > maximum:
        raise ValueError("SDF RAD=1 conflicts with the declared spin multiplicity.")
    record_coupled_spin(mol, declared or maximum, unpaired)
    for index in sites:
        mol.GetAtomWithIdx(index).SetBoolProp(_MDL_SINGLET, True)


def _mdl_singlets(mol: RdMol) -> set[int]:
    """Ignore stale local markers when a graph no longer has the same coupling."""
    if not mol.HasProp(COUPLED_SPIN_FIELD):
        return set()
    sites = {
        atom.GetIdx()
        for atom in mol.GetAtoms()
        if atom.HasProp(_MDL_SINGLET) and atom.GetNumRadicalElectrons() == 2
    }
    if sites:
        unpaired = sum(get_formal_num_radicals(mol))
        spin = coupled_multiplicity(mol, unpaired)
        if spin is None or spin > unpaired + 1 - 2 * len(sites):
            return set()
    return sites


def _write_mdl_singlets(block: str, sites: set[int]) -> str:
    """Repair only explicitly supplied singlets in RDKit-generated V3000 rows."""
    if not sites:
        return block
    # RDKit emits RAD=3 for both local spin states, or omits it altogether
    # on an isolated atom. V3000 allows an unambiguous per-atom override.
    lines = block.split("\n")
    i = lines.index("M  V30 BEGIN ATOM", 4) + 1
    for index in range(max(sites) + 1):
        start = i
        while lines[i].endswith("-"):
            i += 1
        i += 1
        if index not in sites:
            continue
        row = "".join(line[7:-1] for line in lines[start : i - 1]) + lines[i - 1][7:]
        row = row.replace(" RAD=3", " RAD=1", 1) if " RAD=3" in row else row + " RAD=1"
        # A V3000 physical line has seven prefix characters and room for
        # 72 data characters plus a continuation mark.
        rows = [row[p : p + 72] for p in range(0, len(row), 72)]
        lines[start:i] = ["M  V30 " + part + "-" for part in rows[:-1]] + ["M  V30 " + rows[-1]]
        i = start + len(rows)
    return "\n".join(lines)


def _check_sdf_bond(kind: Chem.BondType, index: int) -> None:
    if kind not in _SDF_BOND_TYPES:
        raise ValueError(f"SDF cannot preserve bond type {kind} at bond {index + 1}")


def _invalid_sdf_row(value: str) -> bool:
    """Check property-list lines in place, including a single optional final newline."""
    start = 0
    for br in _LINE_BREAK.finditer(value):
        if _BLANK_OR_DELIMITER.fullmatch(value, start, br.start()):
            return True
        start = br.end()
    return start < len(value) and _BLANK_OR_DELIMITER.fullmatch(value, start) is not None


def validate_sdf_fields(graph: RdMol) -> None:
    """Reject fields that a CTAB writer would drop, narrow or split."""
    for bond in graph.GetBonds():
        _check_sdf_bond(bond.GetBondType(), bond.GetIdx())
    if graph.HasProp("_Name"):
        title = graph.GetProp("_Name")
        if "\0" in title or _LINE_BREAK.search(title) or title.strip() == "$$$$":
            raise ValueError("An SDF title must fit on one line and cannot be a delimiter.")
    for key in graph.GetPropNames():
        if not key.strip() or _LINE_BREAK.search(key) or any(c in key for c in "<>\0"):
            raise ValueError(f"Invalid SDF data field name {key!r}.")
        value = graph.GetProp(key)
        if "\0" in value:
            raise ValueError(f"SDF data field {key!r} contains a null character.")
        if _invalid_sdf_row(value):
            raise ValueError(f"SDF data field {key!r} contains a blank line or record delimiter.")


def _requires_v3000(mol: RdMol) -> bool:
    """Use V3000 when V2000 would lose digits or a hydrogen bond."""
    if mol.GetNumAtoms() > 999 or mol.GetNumBonds() > 999:
        return True
    if any(b.GetBondType() == Chem.BondType.HYDROGEN for b in mol.GetBonds()):
        return True
    if any(
        atom.GetAtomMapNum() > 999 or atom.GetIsotope() > 999 or atom.GetFormalCharge() < -99
        for atom in mol.GetAtoms()
    ):
        return True
    if not mol.GetNumConformers() or not mol.GetNumAtoms():
        return False
    coords = mol.GetConformer().GetPositions()
    # RDKit checks the unrounded range. A value just inside the limit can
    # still spill into the adjacent column after rounding to four decimals.
    return len(f"{coords.min():.4f}") > 10 or len(f"{coords.max():.4f}") > 10


def sdf_block(mol: RdMol, *, reconstructed: bool) -> str:
    """Preserve stereo and radical assignments that CTAB alone can lose."""
    validate_sdf_fields(mol)
    return _validated_sdf_block(mol, reconstructed=reconstructed)


def _validated_sdf_block(mol: RdMol, *, reconstructed: bool) -> str:
    """Serialize an isolated graph whose SD fields have already been checked."""
    preserve_all_stereo = (
        reconstructed
        or mol.HasProp(f"atom.prop.{_STEREO_PROPERTY}")
        or any(name == COORDINATION_STEREO_FIELD for _, name, _ in _atom_data(mol))
    )
    graph = Chem.Mol(mol)
    _prepare_topology_groups(graph)
    _record_aromatic_bonds(graph)
    _record_alkene_stereo(graph)
    # A CTAB wedge may be absent or ambiguous when supplied 2D coordinates
    # are collinear. Retain the original ligand order for those drawings
    # and for 3D readers that perceive stereo again from rounded positions.
    annotated = False
    for atom in graph.GetAtoms():
        count = atom.GetNumRadicalElectrons()
        if _needs_radical_record(atom, count) or atom.HasProp(_UNPAIRED_FIELD):
            atom.SetIntProp(_UNPAIRED_FIELD, count)
        if (
            not preserve_all_stereo
            and atom.GetChiralTag() not in _COORDINATION_TAGS
            and atom.GetChiralTag() not in _TETRAHEDRAL
        ):
            continue
        if record := stereo_record(atom):
            atom.SetProp(_STEREO_PROPERTY, record.replace(" ", "."))
            annotated = True
        elif atom.HasProp(_STEREO_PROPERTY):
            atom.ClearProp(_STEREO_PROPERTY)
    refresh_atom_electron_property_lists(graph)
    if annotated:
        Chem.CreateAtomStringPropertyList(graph, _STEREO_PROPERTY)
    elif graph.HasProp(f"atom.prop.{_STEREO_PROPERTY}"):
        graph.ClearProp(f"atom.prop.{_STEREO_PROPERTY}")
    singlets = _mdl_singlets(graph)
    block = Chem.SDWriter.GetText(
        graph,
        kekulize=not preserve_all_stereo,
        force_v3000=bool(singlets) or _requires_v3000(graph),
    )
    return _write_mdl_singlets(block, singlets)


def topology_v3000_block(mol: RdMol) -> str:
    """Write a map-free topology with the original bond orders and assigned stereo."""
    topology = Chem.Mol(mol)
    topology.RemoveAllConformers()
    _prepare_topology_groups(topology)
    _record_alkene_stereo(topology, portable=True)
    singlets = _mdl_singlets(topology)
    # The model's portable topology is read directly by RDKit, which
    # otherwise conflates the two local MDL codes a second time.
    for index in sorted(singlets):
        group = Chem.CreateMolDataSubstanceGroup(topology, _MDL_SINGLET, "1")
        group.AddAtomWithIdx(index)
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
            record = stereo_record(atom)
            if record:
                group = Chem.CreateMolDataSubstanceGroup(
                    topology, COORDINATION_STEREO_FIELD, record
                )
                group.AddAtomWithIdx(atom.GetIdx())
    block = Chem.MolToMolBlock(topology, includeStereo=True, kekulize=False, forceV3000=True)
    return _write_mdl_singlets(block, singlets)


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
    "COORDINATION_STEREO_FIELD",
    "EXPLICIT_H_FIELD",
    "create_bond_double_property_list",
    "explicit_hydrogen_record",
    "rdmol_to_xyz",
    "read_sdf_graph",
    "restore_explicit_hydrogens",
    "restore_mdl_singlets",
    "restore_stereo_record",
    "restore_topology_annotations",
    "sdf_block",
    "smiles_graph",
    "stereo_record",
    "topology_from_v3000_block",
    "topology_v3000_block",
    "validate_sdf_fields",
    "xyz_block",
]
