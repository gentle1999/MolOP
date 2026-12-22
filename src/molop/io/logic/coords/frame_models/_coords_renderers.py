import warnings
from typing import Any, Literal, cast

import numpy as np

from molop.io.codec_exceptions import MissingExportData
from molop.io.logic.coords._xyz_comment import CHARGE_MULTIPLICITY
from molop.structure.serialization import read_sdf_graph, sdf_block
from molop.structure.topology import coupled_multiplicity, get_formal_num_radicals
from molop.utils.types import RdMol


def render_xyz_frame(target: Any, *, comment: str | None = None, stored_comment: str = "") -> str:
    if not target.atoms:
        raise MissingExportData(
            "XYZ output requires at least one atom with coordinates",
            "atoms",
            "coords",
            hint="Use a geometry-bearing input or supply the corresponding geometry with sidecars.",
        )
    state = f"charge {target.charge} multiplicity {target.multiplicity}"
    comment_to_use = (comment or stored_comment or state).strip()
    if not comment:
        if matched := CHARGE_MULTIPLICITY.match(comment_to_use):
            comment_to_use = state + comment_to_use[matched.end() :]
        elif (target.charge, target.multiplicity) != (0, 1):
            comment_to_use = f"{state} {comment_to_use.removeprefix('comment ')}"
    if "\n" in comment_to_use or "\r" in comment_to_use:
        raise ValueError("An XYZ comment must fit on one line")
    if not comment_to_use.startswith("comment "):
        comment_to_use = f"comment {comment_to_use}"
    coords = target.coords.m_as("angstrom")
    if not np.isfinite(coords).all():
        raise ValueError("XYZ coordinates must be finite")
    return (
        f"{len(target.atoms)}\n"
        + f"{comment_to_use}\n"
        + "\n".join(
            [
                f"{atom:10s} {x:17.10f} {y:17.10f} {z:17.10f}"
                for atom, (x, y, z) in zip(target.atom_symbols, coords, strict=True)
            ]
        )
    )


def _sdf_matches_graph(block: str, graph: RdMol) -> bool:
    """Detect broken CTAB output, including valid-looking empty V3000 records."""
    if not block.rstrip().endswith("$$$$") or block.splitlines().count("$$$$") != 1:
        return False
    restored = read_sdf_graph(block)
    if (
        restored is None
        or restored.GetNumAtoms() != graph.GetNumAtoms()
        or restored.GetNumBonds() != graph.GetNumBonds()
    ):
        return False
    for src, dst in zip(graph.GetAtoms(), restored.GetAtoms(), strict=True):
        if (src.GetAtomicNum(), src.GetIsotope(), src.GetFormalCharge()) != (
            dst.GetAtomicNum(),
            dst.GetIsotope(),
            dst.GetFormalCharge(),
        ):
            return False
    for bond in graph.GetBonds():
        other = restored.GetBondBetweenAtoms(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
        # The two writers can choose different Kekulé forms.
        if other is None or (
            not bond.GetIsAromatic() and bond.GetBondType() != other.GetBondType()
        ):
            return False
    radicals = get_formal_num_radicals(graph)
    return get_formal_num_radicals(restored) == radicals and coupled_multiplicity(
        restored, sum(radicals)
    ) == coupled_multiplicity(graph, sum(radicals))


def render_sdf_frame(target: Any, *, engine: Literal["rdkit", "openbabel"] = "rdkit") -> str:
    if engine == "rdkit":
        factory = getattr(target, "qm_embedded_rdmol", None)
        rdmol = factory() if callable(factory) else target.rdmol
        if rdmol is None:
            return ""
        return sdf_block(
            cast(RdMol, rdmol), reconstructed=target.topology_reconstruction_status == "succeeded"
        )
    if engine == "openbabel":
        from openbabel import openbabel as ob
        from openbabel import pybel

        omol = target.omol
        if not omol:
            return ""
        # The graph converter keeps RDKit's drawing for file export only.
        # Open Babel needs a 2D flag to write wedge bonds from that drawing.
        if not omol.dim and omol.OBMol.Has2D():
            omol = pybel.Molecule(ob.OBMol(omol.OBMol))
            omol.OBMol.SetDimension(2)
        # Open Babel adds MDL's dative bond code 9 to the donor's V2000
        # valence, so an ammonia ligand can be read back as NH12.
        if any(b.GetBondOrder() == 9 for b in ob.OBMolBondIter(omol.OBMol)):
            block = omol.write("sdf", opt={"3": None})
        else:
            block = omol.write("sdf")
        # Some Open Babel builds return zero bond indices or omit charges
        # without raising. Never publish such a record as a successful export.
        graph = target.rdmol
        if graph is None or not isinstance(block, str) or not block.strip():
            raise ValueError("Open Babel did not produce a usable SDF record.")
        if _sdf_matches_graph(block, graph):
            return block
        warnings.warn(
            "Open Babel returned an inconsistent SDF record. Using RDKit for this molecule.",
            stacklevel=2,
        )
        return sdf_block(graph, reconstructed=target.topology_reconstruction_status == "succeeded")
    raise ValueError(f"Unsupported engine: {engine}")


def render_smi_frame(target: Any) -> str:
    return target.to_canonical_SMILES()
