"""Loss diagnostics for Gaussian input export."""

from numbers import Integral

from rdkit import Chem

from molop.io.codec_types import ConversionWarning
from molop.io.codecs._shared.export_diagnostics import (
    ExportAnalysis,
    ExportProfile,
    StoredFields,
    discarded_bonds,
    has_items,
    loss_flags,
)
from molop.io.codecs._shared.graph_input import rejected_graph
from molop.io.logic.qm._input_diagnostics import molecular_input_profile
from molop.structure.FormatConverter import (
    _GJF_DATIVE,
    _gjf_omits_bond_stereo,
    _gjf_omits_hydrogens,
)


DIRECTION_LOSS = ConversionWarning(
    "gjf_bond_direction",
    "Gaussian connectivity writes dative bonds as order 1.0 without their direction.",
    ("bond_direction",),
)


@loss_flags
def discarded_gaussian_connectivity(result: ExportAnalysis, frame: StoredFields) -> None:
    # Fractional orders and unlocalized states have no faithful graph equivalent.
    # For complete graphs the target's graph policy already reports any losses.
    if (
        getattr(frame, "gaussian_connectivity", None) is not None
        and getattr(frame, "topology_reconstruction_status", None) != "provided"
    ):
        result.omitted.add("gaussian_connectivity")


@loss_flags
def _graph_losses(result: ExportAnalysis, frame: StoredFields) -> None:
    keep = (
        "bonds" in result.selection.fields
        if result.selection is not None
        else result.options.get("add_gjf_connectivity") is True
        and result.options.get("molecule_specifications") is None
    )
    if not keep:
        discarded_bonds(result, frame)
        discarded_gaussian_connectivity(result, frame)
    if rejected_graph(frame):
        return

    for name in ("formal_charges", "formal_num_radicals"):
        values = getattr(frame, name, None)
        if (
            isinstance(values, (tuple, list))
            and len(values) > 1
            and any(isinstance(value, Integral) and value != 0 for value in values)
        ):
            result.omitted.add(name)
    # Never ask for a calculated topology to diagnose omissions. A supplied
    # graph may encode stereo and hydrogens not present in flat bond tuples.
    private = getattr(frame, "__pydantic_private__", None)
    graph = private.get("_rdmol") if isinstance(private, dict) else None
    if graph is None:
        graph = getattr(frame, "rdmol", None)
    if not isinstance(graph, Chem.Mol):
        bonds = getattr(frame, "bonds", None)
        if not keep and has_items(bonds):
            result.omitted.add("bonds")
        if isinstance(bonds, (tuple, list)):
            for row in bonds:
                if not isinstance(row, (tuple, list)) or len(row) != 4:
                    continue
                if keep and isinstance(row[2], Integral) and row[2] in _GJF_DATIVE:
                    result.note(DIRECTION_LOSS.code, DIRECTION_LOSS.message, DIRECTION_LOSS.fields)
                if isinstance(row[3], Integral) and row[3] != 0:
                    result.omitted.add("stereochemistry")
        return
    if not keep and graph.GetNumBonds():
        result.omitted.add("bonds")
    for atom in graph.GetAtoms():
        if _gjf_omits_hydrogens(atom):
            result.omitted.add("hydrogen_count")
        if atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
            result.omitted.add("stereochemistry")
        if graph.GetNumAtoms() > 1 and atom.GetFormalCharge():
            result.omitted.add("formal_charges")
        if graph.GetNumAtoms() > 1 and atom.GetNumRadicalElectrons():
            result.omitted.add("formal_num_radicals")
    for bond in graph.GetBonds():
        if keep and bond.GetBondType() in _GJF_DATIVE:
            result.note(DIRECTION_LOSS.code, DIRECTION_LOSS.message, DIRECTION_LOSS.fields)
        if _gjf_omits_bond_stereo(bond):
            result.omitted.add("stereochemistry")


_BASE = molecular_input_profile(variant_hint="Use B3LYP/G for the Gaussian variant in ORCA.")
GJF_PROFILE = ExportProfile(
    (*_BASE.checks, _graph_losses), native_metadata=discarded_gaussian_connectivity
)
