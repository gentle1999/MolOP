"""Data-loss checks for geometry, molecular graphs and embedded annotations."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from typing import Any

import numpy as np
from openbabel import openbabel as ob
from openbabel import pybel
from rdkit import Chem

from molop.io.base_models.data_classes.periodic_cell import PeriodicCell
from molop.io.base_models.Molecule import Molecule
from molop.io.codec_exceptions import FormatMismatchError, MissingExportData
from molop.io.codec_types import ConversionWarning
from molop.io.codecs._shared.export_diagnostics import (
    GRAPH_PROFILE,
    MOLECULE_CHECKS,
    STRUCTURE_CHECKS,
    DiagnosticInputs,
    ExportAnalysis,
    ExportProfile,
    StoredFields,
    diagnostic_inputs,
    discarded_bonds,
    discarded_cell,
    has_items,
    loss_flags,
)
from molop.io.codecs._shared.graph_input import GraphFields
from molop.io.export_report import warn_on_export
from molop.io.logic.coords._smiles import checked_smiles_graph
from molop.io.logic.coords._xyz_comment import (
    xyz_boundary_keys,
    xyz_boundary_losses,
    xyz_cell_and_axes,
    xyz_state_losses,
)
from molop.structure.topology import (
    COUPLED_SPIN_FIELD,
    coupled_multiplicity,
    get_total_multiplicity,
    get_total_num_radical,
)
from molop.structure.utils import bond_list
from molop.utils.types import RdMol


def _xyz_loss_inputs(result: DiagnosticInputs, source: StoredFields) -> None:
    blank = result.options.get("blank_comment")
    if isinstance(blank, (bool, np.bool_)) and blank:
        discarded_cell(result, source)
        return
    # A nonblank XYZ comment uses the cell's own axes in preference to
    # top-level flags. Only declarations require comparing the actual values.
    vectors, axes = xyz_cell_and_axes(source)
    if vectors is not None:
        result.omitted.add("cell")
    if axes is not None:
        result.omitted.add("pbc")
    comment = result.options.get("comment")
    if isinstance(comment, str) and comment:
        stored = getattr(source, "comment", None)
        cell = getattr(source, "cell", None)
        # A complete live cell supersedes both stored declarations. A slab
        # with a zero vector can still carry its original cell only in text.
        if (
            isinstance(stored, str)
            and xyz_boundary_keys(stored)
            and (
                cell is None or (not isinstance(cell, PeriodicCell) and not hasattr(source, "pbc"))
            )
        ):
            result.paths.add("comment")
            # Absent fields inherit the stored declaration. Explicit None
            # records its removal, even when a replacement has no lattice.
            if cell is None:
                result.paths.add("cell")
            if axes is None:
                result.paths.add("pbc")
        keys = xyz_boundary_keys(comment)
        if "Lattice" in keys:
            result.paths.add("cell")
        if keys:
            result.paths.add("cell.pbc" if isinstance(cell, PeriodicCell) else "pbc")


@diagnostic_inputs(_xyz_loss_inputs)
def _xyz_losses(result: ExportAnalysis, frame: StoredFields) -> None:
    if result.options.get("blank_comment"):
        discarded_cell(result, frame)
        for name, default in (("charge", 0), ("multiplicity", 1)):
            if getattr(frame, name, None) not in (None, default):
                result.omitted.add(name)
        return
    comment = result.options.get("comment")
    result.omitted.update(xyz_boundary_losses(frame, comment))
    result.omitted.update(xyz_state_losses(frame, comment))


@loss_flags
def _discarded_coords(result: ExportAnalysis, frame: StoredFields) -> None:
    if has_items(getattr(frame, "coords", None)):
        result.omitted.add("coords")


XYZ_PROFILE = ExportProfile((*STRUCTURE_CHECKS, discarded_bonds, _xyz_losses))
SMI_PROFILE = ExportProfile((*MOLECULE_CHECKS, _discarded_coords))
SDF_PROFILE = GRAPH_PROFILE
CML_PROFILE = GRAPH_PROFILE


def smi_spin_warning(graph: RdMol, smiles: str) -> ConversionWarning | None:
    """Check how SMILES represents dative bonds and lower spin couplings."""
    # SMILES dative arrows preserve the bond but not MolGR's local spin
    # assignments. RDKit can even assign seven unpaired electrons to Na+.
    label = "SMILES with dative bonds" if "->" in smiles or "<-" in smiles else "SMILES"
    try:
        restored = checked_smiles_graph(smiles)
    except FormatMismatchError as exc:
        raise ValueError(f"Cannot read back this {label}. {exc} Use SDF instead.") from exc
    before = get_total_multiplicity(graph)
    after = 1 + get_total_num_radical(restored)
    if before == after:
        return None
    return _smi_spin_loss(before, after, label)


def _smi_spin_loss(before: int, after: int, label: str = "SMILES") -> ConversionWarning:
    return ConversionWarning(
        "smi_spin",
        f"Reading back {label} changes spin multiplicity from {before} "
        f"to {after}. Use SDF to retain the original spin state.",
        ("multiplicity",),
    )


_UNSPECIFIED_IN_SMILES = frozenset(
    (
        Chem.BondType.ZERO,
        Chem.BondType.IONIC,
        Chem.BondType.HYDROGEN,
        Chem.BondType.QUINTUPLE,
        Chem.BondType.HEXTUPLE,
        Chem.BondType.ONEANDAHALF,
        Chem.BondType.TWOANDAHALF,
        Chem.BondType.THREEANDAHALF,
        Chem.BondType.FOURANDAHALF,
        Chem.BondType.FIVEANDAHALF,
    )
)


def check_smi_bonds(kinds: set[Chem.BondType]) -> None:
    """Distinguish a supplied unspecified bond from a lossy RDKit '~'."""
    if Chem.BondType.DATIVEONE in kinds:
        raise ValueError("SMILES cannot preserve a one-electron dative bond.")
    if lost := _UNSPECIFIED_IN_SMILES.intersection(kinds):
        names = ", ".join(sorted(map(str, lost)))
        warn_on_export(
            ConversionWarning(
                "smi_bond_type",
                f"SMILES writes bond types {names} as unspecified bonds (~).",
                ("bonds",),
            )
        )


def check_smi_input(frame: Any) -> None:
    if isinstance(frame, Chem.Mol):
        kinds = {bond.GetBondType() for bond in frame.GetBonds()}
    else:
        kinds = {bond_list[kind] for _, _, kind, _ in frame.bonds}
    check_smi_bonds(kinds)
    # A lower coupling cannot be specified in the SMILES syntax.
    # Dative bonds require an actual readback to determine local spins.
    if kinds.intersection((Chem.BondType.DATIVE, Chem.BondType.DATIVEL, Chem.BondType.DATIVER)):
        return
    if isinstance(frame, Chem.Mol):
        if not frame.HasProp(COUPLED_SPIN_FIELD):
            return
        unpaired = get_total_num_radical(frame)
        spin = coupled_multiplicity(frame, unpaired)
    else:
        unpaired = sum(map(int, frame.formal_num_radicals))
        spin = frame.multiplicity
    if spin is not None and unpaired + 1 > spin:
        warn_on_export(_smi_spin_loss(spin, unpaired + 1))


def missing_cml_graph(engine: str) -> MissingExportData:
    backend = "RDKit" if engine == "rdkit" else "Openbabel"
    return MissingExportData(
        f"CML building failed. No {backend} molecule recovered.",
        "graph",
        hint="Inspect topology_reconstruction_diagnostics or supply a structure with bonds.",
    )


_COORDINATION_STEREO = {
    Chem.ChiralType.CHI_SQUAREPLANAR,
    Chem.ChiralType.CHI_TRIGONALBIPYRAMIDAL,
    Chem.ChiralType.CHI_OCTAHEDRAL,
}
_DATIVE_BONDS = {
    Chem.BondType.DATIVE,
    Chem.BondType.DATIVEONE,
    Chem.BondType.DATIVEL,
    Chem.BondType.DATIVER,
}
_CML_LOSSES = {
    "coordination_stereochemistry": "coordination stereochemistry",
    "dative_bonds": "dative bonds and hydrogen counts on coordinated atoms",
}


@dataclass(frozen=True, slots=True)
class CMLLosses:
    fields: tuple[str, ...]
    coupled: bool

    @classmethod
    def inspect(cls, graph: object) -> CMLLosses:
        return cls(tuple(_coordination_fields(graph)), _coupled_spin(graph))


def _coordination_fields(frame: object) -> Iterable[str]:
    if isinstance(frame, CMLLosses):
        yield from frame.fields
        return
    if isinstance(frame, pybel.Molecule):
        if ob.OBStereoFacade(frame.OBMol, False).NumSquarePlanarStereo():
            yield "coordination_stereochemistry"
        if any(b.GetBondOrder() == 9 for b in ob.OBMolBondIter(frame.OBMol)):
            yield "dative_bonds"
        return
    graph = frame if isinstance(frame, Chem.Mol) else getattr(frame, "_rdmol", None)
    if graph is None:
        graph = getattr(frame, "__dict__", {}).get("rdmol")
    if not isinstance(graph, Chem.Mol):
        if isinstance(frame, (Molecule, GraphFields)) and any(
            bond_list[kind] in _DATIVE_BONDS for _, _, kind, _ in frame.bonds
        ):
            yield "dative_bonds"
        return
    if any(a.GetChiralTag() in _COORDINATION_STEREO for a in graph.GetAtoms()):
        yield "coordination_stereochemistry"
    if any(b.GetBondType() in _DATIVE_BONDS for b in graph.GetBonds()):
        yield "dative_bonds"


def cml_export_warning(frames: Iterable[object]) -> ConversionWarning | None:
    """Inspect graphs already materialized for export, without requesting a new graph."""
    fields: dict[str, str] = {}
    for frame in frames:
        fields.update((key, _CML_LOSSES[key]) for key in _coordination_fields(frame))
        if len(fields) == len(_CML_LOSSES):
            break
    if not fields:
        return None
    return ConversionWarning(
        "cml_coordination",
        "Other CML readers may not preserve "
        + " or ".join(fields.values())
        + ". Use SDF for these features.",
        tuple(fields),
    )


def _coupled_spin(frame: object) -> bool:
    if isinstance(frame, CMLLosses):
        return frame.coupled
    if isinstance(frame, Chem.Mol):
        return bool(frame.HasProp(COUPLED_SPIN_FIELD)) and (
            coupled_multiplicity(frame, get_total_num_radical(frame)) is not None
        )
    if isinstance(frame, pybel.Molecule):
        return bool(frame.OBMol.HasData(COUPLED_SPIN_FIELD))
    if isinstance(frame, (Molecule, GraphFields)):
        difference = 1 + sum(map(int, frame.formal_num_radicals)) - frame.multiplicity
        return difference > 0 and difference % 2 == 0
    return False


def warn_cml_losses(frames: Iterable[object]) -> None:
    frames = tuple(frames)
    if note := cml_export_warning(frames):
        warn_on_export(note)
    if any(_coupled_spin(frame) for frame in frames):
        warn_on_export(
            ConversionWarning(
                "cml_spin",
                "Other CML readers may lose the declared coupling of local spins. "
                "Use SDF to retain the original spin multiplicity.",
                ("multiplicity",),
            )
        )
