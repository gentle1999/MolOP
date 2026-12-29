"""Render checked geometries and molecular graphs as structure records."""

from __future__ import annotations

import warnings
from collections.abc import Callable
from types import SimpleNamespace
from typing import Any, Literal, TypeVar
from xml.etree import ElementTree as ET

import numpy as np
from openbabel import openbabel as ob
from openbabel import pybel
from rdkit import Chem

from molop.io.base_models.Molecule import Molecule
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_types import WriterPlan
from molop.io.codecs._shared.export_diagnostics import StoredFields
from molop.io.codecs._shared.graph_input import GraphPlan, graph_frame, omol_with_positions
from molop.io.codecs.writer_requirements import WriterMode
from molop.io.export_report import warn_on_export
from molop.io.logic.coords._diagnostics import check_smi_bonds, missing_cml_graph, smi_spin_warning
from molop.io.logic.coords._diagnostics import check_smi_input as check_smi_input
from molop.io.logic.coords._requirements import graph_engine
from molop.io.logic.coords._xyz_comment import xyz_boundaries, xyz_properties, xyz_state
from molop.io.logic.coords.frame_models._cml import (
    native_openbabel_xml,
    retain_cml_annotations,
    standard_order_xml,
    xml_document,
)
from molop.structure.serialization import (
    EXPLICIT_H_FIELD,
    _mdl_singlets,
    _validated_sdf_block,
    explicit_hydrogen_record,
    read_sdf_graph,
    stereo_record,
    validate_sdf_fields,
)
from molop.structure.topology import coupled_multiplicity, get_formal_num_radicals
from molop.structure.topology_reconstruction import is_suspicious_graph
from molop.utils.arrays import all_finite, iter_array_pairs
from molop.utils.types import RdMol


_Result = TypeVar("_Result")


def graph_plan(graph: GraphPlan, render: Callable[[], _Result]) -> WriterPlan[_Result]:
    return WriterPlan(
        render,
        graph_frames=graph.graph_frames,
        before_graph=graph.before_graph,
        in_process=graph.in_process,
    )


def _xyz_component(value: float) -> str:
    # Keep the regular fixed-width layout unless it would round a tiny
    # coordinate to zero or distort its leading digits.
    if 0 < abs(value) < 1e-10:
        return f"{value:17.17g}"
    return f"{value:17.10f}"


def prepare_xyz_comment(
    target: Any,
    *,
    comment: str | None = None,
    stored_comment: str = "",
    known_state: bool = True,
    checked_coords: bool = False,
) -> str:
    if not target.atoms:
        raise MissingExportData(
            "XYZ output requires at least one atom with coordinates",
            "atoms",
            "coords",
            hint="Use a geometry-bearing input or supply the corresponding geometry with sidecars.",
        )
    if target.coords is None or not target.coords.size:
        raise MissingExportData(
            "XYZ output requires Cartesian coordinates for every atom",
            "coords",
            hint="Supply a conformer with the same atoms in the same order.",
        )
    state = f"charge {target.charge} multiplicity {target.multiplicity}"
    if comment is not None and not isinstance(comment, str):
        raise TypeError("An XYZ comment must be a string")
    line = comment or stored_comment or (state if known_state else "MolOP")
    if "\0" in line or line.splitlines() != [line]:
        raise ValueError("An XYZ comment must fit on one line")
    comment_to_use = line.strip()
    matched = xyz_state(comment_to_use)
    if known_state and not comment:
        if matched:
            comment_to_use = state + comment_to_use[matched.end() :]
        elif (target.charge, target.multiplicity) != (0, 1):
            comment_to_use = f"{state} {comment_to_use.removeprefix('comment ')}"
    if properties := xyz_properties(comment_to_use):
        comment_to_use = properties.coordinate_comment(comment_to_use)
    if (bounds := xyz_boundaries(comment_to_use)) and not comment:
        comment_to_use = bounds.updated_comment(comment_to_use, target)
    if not comment_to_use.startswith("comment "):
        comment_to_use = f"comment {comment_to_use}"
    if not checked_coords and not all_finite(target.coords.m):
        raise ValueError("XYZ coordinates must be finite")
    return comment_to_use


def render_xyz_frame(
    target: Any,
    *,
    comment: str | None = None,
    stored_comment: str = "",
    known_state: bool = True,
    prepared_comment: str | None = None,
) -> str:
    comment_to_use = prepared_comment or prepare_xyz_comment(
        target, comment=comment, stored_comment=stored_comment, known_state=known_state
    )
    coords = target.coords.m_as("angstrom")
    return (
        f"{len(target.atoms)}\n"
        + f"{comment_to_use}\n"
        + "\n".join(
            [
                f"{atom:10s} {_xyz_component(x)} {_xyz_component(y)} {_xyz_component(z)}"
                for atom, (x, y, z) in zip(target.atom_symbols, coords, strict=True)
            ]
        )
    )


def _sdf_matches_graph(block: str, graph: RdMol) -> bool:
    """Detect broken CTAB output, including valid-looking empty V3000 records."""
    if not block.rstrip().endswith("$$$$") or block.splitlines().count("$$$$") != 1:
        return False
    # The OBMol adapter represents both RAD=1 and RAD=3 as two local
    # electrons. Only the annotated CTAB path can write the original code.
    if _mdl_singlets(graph):
        return False
    restored = read_sdf_graph(block)
    if (
        restored is None
        or restored.GetNumAtoms() != graph.GetNumAtoms()
        or restored.GetNumBonds() != graph.GetNumBonds()
    ):
        return False
    # Open Babel can trim the title and significant whitespace in SD data.
    keys = list(graph.GetPropNames())
    if graph.HasProp("_Name"):
        keys.append("_Name")
    for name in keys:
        expected = graph.GetProp(name).replace("\r\n", "\n").replace("\r", "\n").removesuffix("\n")
        if not restored.HasProp(name) or restored.GetProp(name) != expected:
            return False
    if graph.GetNumConformers():
        positions = graph.GetConformer().GetPositions()
        recovered = restored.GetConformer().GetPositions()
        if not all(
            np.allclose(a, b, rtol=0, atol=5.1e-5)
            for a, b in iter_array_pairs(positions, recovered)
        ):
            return False
    for src, dst in zip(graph.GetAtoms(), restored.GetAtoms(), strict=True):
        tag = src.GetChiralTag()
        if (
            src.GetAtomicNum() != dst.GetAtomicNum()
            or src.GetIsotope() != dst.GetIsotope()
            or src.GetFormalCharge() != dst.GetFormalCharge()
            or src.GetAtomMapNum() != dst.GetAtomMapNum()
            or src.GetNumImplicitHs() != dst.GetNumImplicitHs()
            or src.GetNumExplicitHs() != dst.GetNumExplicitHs()
            or (src.GetNumExplicitHs() and src.GetNoImplicit() != dst.GetNoImplicit())
            or tag != dst.GetChiralTag()
        ):
            return False
        # A chiral tag alone omits the ligand order and, for coordination
        # centers, the local permutation (e.g. square-planar SP1 vs SP2).
        if tag != Chem.ChiralType.CHI_UNSPECIFIED and stereo_record(src) != stereo_record(dst):
            return False
    kekule = []
    for bond in graph.GetBonds():
        other = restored.GetBondBetweenAtoms(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
        # The two writers can choose different Kekulé forms.
        if (
            other is None
            or (not bond.GetIsAromatic() and bond.GetBondType() != other.GetBondType())
            or (
                bond.GetBondType() == Chem.BondType.DATIVE
                and bond.GetBeginAtomIdx() != other.GetBeginAtomIdx()
            )
            or bond.GetStereo() != other.GetStereo()
        ):
            return False
        if bond.GetIsAromatic() and not other.GetIsAromatic():
            kekule.append(other)
    if kekule:
        # Accept alternate Kekulé assignments only if the emitted ring is
        # still aromatic. The readback graph is private to this check.
        try:
            Chem.SetAromaticity(restored)
        except (ValueError, RuntimeError):
            return False
        if not all(bond.GetIsAromatic() for bond in kekule):
            return False
    radicals = get_formal_num_radicals(graph)
    return get_formal_num_radicals(restored) == radicals and coupled_multiplicity(
        restored, sum(radicals)
    ) == coupled_multiplicity(graph, sum(radicals))


def render_sdf_frame(
    target: Any,
    *,
    engine: Literal["rdkit", "openbabel"] = "rdkit",
    checked_fields: bool = False,
) -> str:
    engine = graph_engine(engine)
    graph = target.rdmol
    if graph is None or target.topology_reconstruction_status in {"failed", "suspicious_fallback"}:
        return ""
    if not checked_fields:
        validate_sdf_fields(graph)
    if engine == "openbabel":
        return _openbabel_sdf_frame(target, graph)
    return _validated_sdf_block(
        graph, reconstructed=target.topology_reconstruction_status == "succeeded"
    )


def _openbabel_sdf_frame(target: Any, graph: RdMol) -> str:
    omol = target.omol
    if not omol:
        return ""
    # The graph converter keeps RDKit's drawing for file export only.
    # Open Babel needs a 2D flag to write wedge bonds from that drawing.
    drawing = not omol.dim and omol.OBMol.Has2D()
    # OBMol combines bracket and implicit H counts and drops CTAB data
    # groups. Keep a sparse, one-based copy of the same per-atom records.
    hydrogens = [
        f"{atom.GetIdx() + 1} {record}"
        for atom in graph.GetAtoms()
        if (record := explicit_hydrogen_record(atom))
    ]
    if drawing or hydrogens:
        omol = pybel.Molecule(ob.OBMol(omol.OBMol))
        if drawing:
            omol.OBMol.SetDimension(2)
        if hydrogens:
            omol.data[EXPLICIT_H_FIELD] = "\n".join(hydrogens)
    # Open Babel adds MDL's dative bond code 9 to the donor's V2000
    # valence, so an ammonia ligand can be read back as NH12.
    if any(b.GetBondOrder() == 9 for b in ob.OBMolBondIter(omol.OBMol)):
        block = omol.write("sdf", opt={"3": None})
    else:
        block = omol.write("sdf")
    # Some Open Babel builds return zero bond indices or omit charges
    # without raising. Never publish such a record as a successful export.
    if not isinstance(block, str) or not block.strip():
        raise ValueError("Open Babel did not produce a usable SDF record.")
    if _sdf_matches_graph(block, graph):
        return block
    warnings.warn(
        "Open Babel returned an inconsistent SDF record. Using RDKit for this molecule.",
        stacklevel=2,
    )
    return _validated_sdf_block(
        graph, reconstructed=target.topology_reconstruction_status == "succeeded"
    )


def render_smi_frame(target: Any, *, keep_hydrogens: bool = True) -> str:
    # A previously computed identifier can outlive a rejected graph.
    if getattr(target, "topology_reconstruction_status", None) in {
        "failed",
        "suspicious_fallback",
    }:
        return ""
    smiles = target.to_SMILES() if keep_hydrogens else target.to_canonical_SMILES()
    if "~" in smiles:
        check_smi_bonds({bond.GetBondType() for bond in target.rdmol.GetBonds()})
    # Bracket atoms can acquire unpaired electrons on readback, even if
    # the input connection table supplied no local radical counts.
    check_spin = smiles and (
        "[" in smiles
        or "->" in smiles
        or "<-" in smiles
        or sum(target.formal_num_radicals) >= target.multiplicity
    )
    if check_spin and (note := smi_spin_warning(target.rdmol, smiles)):
        warn_on_export(note)
    return smiles


def external_cml_target(source: object, engine: str, modes: tuple[WriterMode, ...]) -> object:
    """Resolve the selected external provider only when its output is needed."""
    if engine == "rdkit":
        embed = getattr(source, "qm_embedded_rdmol", None)
        if not callable(embed):
            return source
        target = SimpleNamespace(rdmol=embed())
    else:
        graph = getattr(source, "omol", None)
        if graph is None:
            return graph_frame(source, modes=modes, unavailable="omol")
        if isinstance(graph, (pybel.Molecule, ob.OBMol)):
            graph = omol_with_positions(source, graph)
        target = SimpleNamespace(omol=graph)
    # A getter can return a fallback and record the failed reconstruction at
    # the same time. Keep that verdict attached to the resolved graph.
    target.topology_reconstruction_status = getattr(source, "topology_reconstruction_status", None)
    return target


def opaque_cml_graph(source: StoredFields, engine: str) -> bool:
    """A direct codec caller can supply a proxy understood only by its backend."""
    if engine == "rdkit":
        graph = getattr(source, "rdmol", None)
        return graph is not None and not isinstance(graph, Chem.Mol)
    graph = getattr(source, "omol", None)
    return not isinstance(graph, (pybel.Molecule, ob.OBMol)) and callable(
        getattr(graph, "write", None)
    )


def provided_native_cml_graph(source: StoredFields, engine: str) -> bool:
    """Identify the preferred backend for diagnostics on a rejected provider."""
    if engine == "rdkit":
        return isinstance(getattr(source, "rdmol", None), Chem.Mol)
    return getattr(source, "omol", None) is not None and getattr(
        source, "topology_reconstruction_status", None
    ) in {"failed", "suspicious_fallback"}


def render_cml_frame(
    frame: object, *, engine: Literal["rdkit", "openbabel"] = "rdkit"
) -> tuple[str, object]:
    # With the Open Babel engine, inspect only a graph the caller has
    # already supplied. Accessing a second provider could rerun inference.
    graph = (
        getattr(frame, "rdmol", None)
        if engine == "rdkit"
        else frame._rdmol
        if isinstance(frame, Molecule)
        else None
    )
    if getattr(frame, "topology_reconstruction_status", None) in {"failed", "suspicious_fallback"}:
        raise missing_cml_graph(engine)
    spin = frame.multiplicity if isinstance(frame, Molecule) else None
    if isinstance(graph, Chem.Mol):
        if not graph.GetNumAtoms() or is_suspicious_graph(graph):
            raise missing_cml_graph(engine)
        if text := standard_order_xml(graph):
            return retain_cml_annotations(text, graph, marvin=False, spin=spin), graph
    if engine == "rdkit":
        if graph is None:
            raise missing_cml_graph(engine)
        rdmol = graph
        cml_text = Chem.MolToMrvBlock(rdmol)
        rendered_graph = rdmol
    elif engine == "openbabel":
        omol = getattr(frame, "omol", None)
        if omol is None or getattr(frame, "topology_reconstruction_status", None) in {
            "failed",
            "suspicious_fallback",
        }:
            raise missing_cml_graph(engine)
        try:
            rdmol = frame._rdmol if isinstance(frame, Molecule) else None
            if rdmol is None and isinstance(omol, pybel.Molecule):
                cml_text = native_openbabel_xml(omol)
            else:
                cml_text = omol.write("cml")
            rendered_graph = frame if isinstance(frame, Molecule) else omol
        except ValueError:
            # Some Open Babel builds omit the XML plugins. Check the same
            # capability as Pybel so that errors from a working writer propagate.
            if ob.OBConversion().SetOutFormat("cml"):
                raise
            rdmol = getattr(frame, "rdmol", None)
            if rdmol is None and isinstance(omol, pybel.Molecule):
                from molop.structure.FormatConverter import omol_to_rdmol_by_graph

                rdmol = omol_to_rdmol_by_graph(omol)
            serializer = getattr(Chem, "MolToCMLBlock", None)
            if (
                rdmol is None
                or not callable(serializer)
                or getattr(frame, "topology_reconstruction_status", None)
                in {"failed", "suspicious_fallback"}
            ):
                raise
            warnings.warn(
                "Open Babel has no CML writer. Using RDKit MolToCMLBlock for CML output.",
                RuntimeWarning,
                stacklevel=3,
            )
            cml_text = serializer(rdmol)
            rendered_graph = rdmol
    else:
        raise ValueError(f"Unsupported engine: {engine}")
    if not isinstance(cml_text, str) or not cml_text.strip():
        raise ValueError("CML building failed. No CML text recovered.")
    if isinstance(rdmol, Chem.Mol):
        cml_text = retain_cml_annotations(cml_text, rdmol, marvin=engine == "rdkit", spin=spin)
    return cml_text, rendered_graph


def combine_cml_frames(blocks: list[str], engine: str) -> str:
    """Keep one XML document, with separate molecules in selection order."""
    if len(blocks) <= 1:
        return "".join(blocks)

    documents = [ET.fromstring(block) for block in blocks]
    structures = [root.find("./{*}MDocument/{*}MChemicalStruct") for root in documents]
    all_marvin = engine == "rdkit" and all(part is not None for part in structures)
    if all_marvin:
        document = documents[0]
        container = structures[0]
        assert container is not None
    else:
        # A standard CML container can also enclose native Marvin documents.
        # Keep their namespaces and hydrogen-count conventions distinct.
        document = container = ET.Element("{http://www.xml-cml.org/schema}cml")
    for number, (root, marvin) in enumerate(zip(documents, structures, strict=True), 1):
        if marvin is not None:
            molecule = marvin.find("./{*}molecule")
        elif root.tag.rsplit("}", 1)[-1] == "cml":
            children = root.findall("./{*}molecule")
            if len(children) != 1:
                raise ValueError(f"Expected one molecule in XML frame {number}")
            molecule = children[0]
        else:
            molecule = root
        if molecule is None or molecule.tag.rsplit("}", 1)[-1] != "molecule":
            raise ValueError(f"Missing molecule in XML frame {number}")
        molecule.set("molID" if marvin is not None else "id", f"m{number}")
        # Each backend starts its atom and bond IDs over for each frame.
        for element in molecule.iter():
            if element is not molecule and "id" in element.attrib:
                element.set("id", f"m{number}_{element.attrib['id']}")
            for key, value in element.attrib.items():
                if key.startswith(("atomRef", "bondRef")):
                    element.set(key, " ".join(f"m{number}_{ref}" for ref in value.split()))
        if marvin is not container:
            container.append(root if marvin is not None and not all_marvin else molecule)

    return xml_document(document)
