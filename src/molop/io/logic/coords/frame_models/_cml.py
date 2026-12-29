"""Carry molecular annotations that an XML backend otherwise leaves to the drawing."""

from __future__ import annotations

import warnings
from xml.etree import ElementTree as ET

from molgr.utils.converter import get_atom_unpaired_electrons
from openbabel import openbabel as ob
from openbabel import pybel
from rdkit import Chem

from molop.io.logic.coords._cml import GENERATED_DRAWING, drawing_checksum
from molop.structure.serialization import (
    COORDINATION_STEREO_FIELD,
    EXPLICIT_H_FIELD,
    explicit_hydrogen_record,
    stereo_record,
)
from molop.structure.topology import COUPLED_SPIN_FIELD, coupled_multiplicity, get_total_num_radical


def xml_document(root: ET.Element) -> str:
    """Keep the default XML namespace, required by the native Marvin reader."""
    if root.tag.startswith("{"):
        namespace = root.tag.partition("}")[0][1:]
        root.set("xmlns", namespace)
        prefix = f"{{{namespace}}}"
        for item in root.iter():
            item.tag = item.tag.removeprefix(prefix)
    if root.get("convention") == "convention:molecular":
        root.set("xmlns:convention", "http://www.xml-cml.org/convention/")
    return ET.tostring(root, encoding="unicode", xml_declaration=True)


_TETRAHEDRAL = {
    Chem.ChiralType.CHI_TETRAHEDRAL_CW: "1",
    Chem.ChiralType.CHI_TETRAHEDRAL_CCW: "-1",
}
_ALKENES = {
    Chem.BondStereo.STEREOCIS: "C",
    Chem.BondStereo.STEREOZ: "C",
    Chem.BondStereo.STEREOTRANS: "T",
    Chem.BondStereo.STEREOE: "T",
}


def _atom_parity(node: ET.Element, atom: Chem.Atom, ids: list[str], value: str) -> None:
    refs = [ids[n.GetIdx()] for n in atom.GetNeighbors()]
    if len(refs) == 3:
        refs.append(ids[atom.GetIdx()])
    if len(refs) != 4:
        raise ValueError("CML tetrahedral stereo requires three or four neighbors")
    parity = node.find("{*}atomParity")
    if parity is None:
        parity = ET.SubElement(node, "atomParity")
    parity.set("atomRefs4", " ".join(refs))
    parity.text = value


def _bond_stereo(row: ET.Element, bond: Chem.Bond, ids: list[str], tag: str | None) -> None:
    node = row.find("{*}bondStereo")
    if node is None:
        node = ET.SubElement(row, "bondStereo")
    node.clear()
    if tag is None:
        # MDL code 3 means that either alkene configuration is possible.
        node.set("convention", "MDL")
        node.set("conventionValue", "3")
        if bond.GetStereo() == Chem.BondStereo.STEREONONE:
            # The crossed drawing suppresses E/Z assignment. It does not
            # mean that the source explicitly supplied an unknown stereo.
            node.set("title", "MolOP_STEREO_NONE")
        return
    a, b = bond.GetStereoAtoms()
    refs = (a, bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(), b)
    node.set("atomRefs4", " ".join(ids[i] for i in refs))
    node.text = tag


_STANDARD_ORDERS = {
    Chem.BondType.ZERO: "0",
    Chem.BondType.QUADRUPLE: "4",
    Chem.BondType.UNSPECIFIED: "unknown",
}


def _written_molecule(text: str) -> tuple[ET.Element, ET.Element]:
    root = ET.fromstring(text)
    node = root if root.tag.rsplit("}", 1)[-1] == "molecule" else root.find(".//{*}molecule")
    if node is None:
        raise ValueError("CML writer did not produce a molecule")
    return root, node


def native_openbabel_xml(molecule: pybel.Molecule) -> str:
    """Write a detached OBMol while retaining its name, state and aromatic flags."""
    native = molecule.OBMol
    spin = native.GetTotalSpinMultiplicity() if native.HasFlag(ob.OB_TSPIN_MOL) else None
    # Use stored flags only. Perception here would change explicit bond orders.
    native.SetAromaticPerceived(True)
    text = molecule.write("cml", opt={"A": None})
    if not isinstance(text, str) or not text.lstrip().startswith("<"):
        raise ValueError("CML building failed. No CML text recovered.")
    root, node = _written_molecule(text)
    if spin is not None:
        node.set("spinMultiplicity", str(spin))
    else:
        # The plugin can calculate a spurious doublet for NH3 by counting
        # the atomic numbers of vertices only. Leave undeclared spin unset.
        node.attrib.pop("spinMultiplicity", None)
    if ob.OBStereoFacade(native, False).NumSquarePlanarStereo():
        from molop.structure.FormatConverter import omol_to_rdmol_by_graph

        reference = omol_to_rdmol_by_graph(molecule)
        if reference is None:
            raise ValueError("Cannot recover the Open Babel coordination stereochemistry")
        for row, atom in zip(node.findall(".//{*}atom"), reference.GetAtoms(), strict=True):
            if atom.GetChiralTag() == Chem.ChiralType.CHI_SQUAREPLANAR:
                ET.SubElement(row, "scalar", title=COORDINATION_STEREO_FIELD).text = stereo_record(
                    atom
                )
    return xml_document(root)


def standard_order_xml(graph: Chem.Mol) -> str | None:
    """Use RDKit's CML path for orders the MRV and CTAB bridges cannot both encode."""
    if not any(b.GetBondType() in _STANDARD_ORDERS for b in graph.GetBonds()):
        return None
    warnings.warn(
        "Using RDKit standard CML to preserve a zero, quadruple or unspecified bond order.",
        RuntimeWarning,
        stacklevel=4,
    )
    return Chem.MolToCMLBlock(graph)


def retain_cml_annotations(text: str, graph: Chem.Mol, *, marvin: bool, spin: int | None) -> str:
    """Retain the actual graph on export, even for degenerate or ambiguous coordinates."""
    if not isinstance(text, str) or not text.lstrip().startswith("<"):
        return text
    root, molecule = _written_molecule(text)
    if molecule.get("id") == "m-1" and root.get("convention") == "convention:molecular":
        # RDKit's standard CML fallback uses the opposite atomParity sign.
        # Our annotations below use the CML signed-volume convention.
        molecule.set("id", "m1")
    atoms = molecule.findall(".//{*}atom")
    bonds = molecule.findall(".//{*}bond")
    if len(atoms) != graph.GetNumAtoms() or len(bonds) != graph.GetNumBonds():
        raise ValueError("CML writer changed the number of atoms or bonds")
    if not graph.GetNumConformers() and (checksum := drawing_checksum(atoms)):
        # Other MRV readers need this drawing to recover wedges and cis/trans.
        # Do not promote these generated coordinates to input geometry on read.
        ET.SubElement(molecule, "scalar", title=GENERATED_DRAWING).text = checksum
    ids = [row.attrib["id"] for row in atoms]
    index = {key: i for i, key in enumerate(ids)}
    # A generated 3-D geometry can have accidental chirality. Preserve an
    # unspecified center when it was unspecified in the molecular graph.
    unknown_atoms: set[int] = set()
    unknown_bonds: set[int] = set()
    if graph.GetNumConformers() and graph.GetConformer().Is3D():
        for candidate in Chem.FindPotentialStereo(Chem.Mol(graph)):
            if candidate.specified == Chem.StereoSpecified.Specified:
                continue
            if candidate.type == Chem.StereoType.Atom_Tetrahedral:
                unknown_atoms.add(candidate.centeredOn)
            elif candidate.type == Chem.StereoType.Bond_Double:
                unknown_bonds.add(candidate.centeredOn)
    for row, atom in zip(atoms, graph.GetAtoms(), strict=True):
        if marvin:
            # MRV's hydrogenCount counts only H on the atom. Plain CML counts
            # its hydrogen neighbors too. Supplying both mrvValence and the
            # count is ambiguous for a dative bond.
            row.attrib.pop("mrvValence", None)
        row.set("hydrogenCount", str(atom.GetTotalNumHs(includeNeighbors=not marvin)))
        if atom.GetAtomMapNum():
            row.set("mrvMap", str(atom.GetAtomMapNum()))
        if atom.GetFormalCharge() or "formalCharge" in row.attrib:
            row.set("formalCharge", str(atom.GetFormalCharge()))
        unpaired = get_atom_unpaired_electrons(atom)
        if unpaired or atom.GetNoImplicit() or "spinMultiplicity" in row.attrib:
            row.set("spinMultiplicity", str(unpaired + 1))
        if hydrogens := explicit_hydrogen_record(atom):
            ET.SubElement(row, "scalar", title=EXPLICIT_H_FIELD).text = hydrogens
        value = _TETRAHEDRAL.get(atom.GetChiralTag())
        if value is not None or atom.GetIdx() in unknown_atoms:
            _atom_parity(row, atom, ids, value or "0")
        elif atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED and (
            record := stereo_record(atom)
        ):
            # Tetrahedral parity cannot represent a coordination geometry.
            # Use the same local permutation and ordered ligands as our SDF data.
            ET.SubElement(row, "scalar", title=COORDINATION_STEREO_FIELD).text = record
    for row in bonds:
        a, b = (index[key] for key in row.attrib["atomRefs2"].split())
        bond = graph.GetBondBetweenAtoms(a, b)
        if bond is None:
            raise ValueError("CML writer changed the graph connectivity")
        if bond.GetBondType() in _STANDARD_ORDERS:
            row.set("order", _STANDARD_ORDERS[bond.GetBondType()])
        elif bond.GetBondType() == Chem.BondType.AROMATIC:
            # Both serializers can annotate a temporary Kekulé double bond.
            # That C/T or crossed-bond marker would turn the restored aromatic
            # edge back into a double bond in the Marvin reader.
            row.set("order", "A")
            row.attrib.pop("bondStereo", None)
            for node in row.findall("{*}bondStereo"):
                row.remove(node)
        elif bond.GetBondType() == Chem.BondType.DATIVE and not marvin:
            row.set("order", "9")
            row.set("atomRefs2", f"{ids[bond.GetBeginAtomIdx()]} {ids[bond.GetEndAtomIdx()]}")
        if (
            not graph.GetNumConformers()
            and bond.GetBondDir() in (Chem.BondDir.BEGINWEDGE, Chem.BondDir.BEGINDASH)
            and bond.GetBeginAtom().GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED
        ):
            # Preserve the original sharp end without inventing an atomParity.
            refs = f"{ids[bond.GetBeginAtomIdx()]} {ids[bond.GetEndAtomIdx()]}"
            row.set("atomRefs2", refs)
            wedge = row.find("{*}bondStereo")
            if wedge is None:
                wedge = ET.SubElement(row, "bondStereo")
            if not marvin:
                wedge.set("atomRefs2", refs)
            wedge.text = "W" if bond.GetBondDir() == Chem.BondDir.BEGINWEDGE else "H"
        if bond.GetBondType() == Chem.BondType.DOUBLE:
            tag = _ALKENES.get(bond.GetStereo())
            if (
                tag is not None
                or bond.GetStereo() == Chem.BondStereo.STEREOANY
                or bond.GetIdx() in unknown_bonds
                or row.find("{*}bondStereo") is not None
            ):
                _bond_stereo(row, bond, ids, tag)
    if spin is None and graph.HasProp(COUPLED_SPIN_FIELD):
        spin = coupled_multiplicity(graph, get_total_num_radical(graph))
    if spin is not None:
        molecule.set("spinMultiplicity", str(spin))
    return xml_document(root)
