from typing import Any, Literal, cast

import numpy as np

from molop.io.logic.coords._xyz_comment import CHARGE_MULTIPLICITY
from molop.structure.serialization import sdf_block
from molop.utils.types import RdMol


def render_xyz_frame(target: Any, *, comment: str | None = None, stored_comment: str = "") -> str:
    if not target.atoms:
        raise ValueError("XYZ output requires at least one atom with coordinates")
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
            return str(omol.write("sdf", opt={"3": None}))
        return str(omol.write("sdf"))
    raise ValueError(f"Unsupported engine: {engine}")


def render_smi_frame(target: Any) -> str:
    return target.to_canonical_SMILES()
