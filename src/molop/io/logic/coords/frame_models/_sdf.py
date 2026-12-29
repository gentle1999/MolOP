"""SD property lists and single-record writing shared by frame and file APIs."""

from __future__ import annotations

import os
from collections.abc import Callable, Collection
from pathlib import Path
from types import SimpleNamespace
from typing import TYPE_CHECKING

import numpy as np
from rdkit import Chem

from molop.io._output_paths import check_model_output_paths, write_rendered_files
from molop.io.base_models.data_classes.properties import BondOrders
from molop.io.codec_exceptions import MissingExportData
from molop.io.codecs._export.prepared import note_array_view
from molop.structure.serialization import (
    _check_sdf_bond,
    create_bond_double_property_list,
    sdf_block,
    validate_sdf_fields,
)
from molop.structure.utils import bond_list
from molop.utils.types import RdMol


if TYPE_CHECKING:
    from molop.io.base_models.ChemFileFrame import BaseCalcFrame
    from molop.io.base_models.DataClasses import NMR
    from molop.io.base_models.Molecule import Molecule
    from molop.io.codecs._shared.graph_input import GraphFields


def check_stored_sdf_fields(frame: Molecule | GraphFields | RdMol | None) -> bool:
    """Validate available fields now. Return whether the complete graph was present."""
    if frame is not None:
        graph = frame if isinstance(frame, Chem.Mol) else frame._rdmol
        if graph is not None:
            validate_sdf_fields(graph)
            return True
        for i, (_, _, kind, _) in enumerate(frame.bonds):
            _check_sdf_bond(bond_list[kind], i)
    return False


def prepare_qm_properties(
    source: object,
    *,
    embed_populations: bool,
    embed_bond_orders: bool,
    embed_nmr: bool,
) -> Callable[[Molecule, RdMol], RdMol] | None:
    """Capture only selected properties. An inferred graph certifies order at execution."""
    from molop.io.base_models.Molecule import Molecule

    populations = getattr(source, "charge_spin_populations", None) if embed_populations else None
    orders = getattr(source, "bond_orders", None) if embed_bond_orders else None
    nmr = getattr(source, "nmr", None) if embed_nmr else None
    tensors = getattr(nmr, "shielding_tensors", None)
    if not populations and not orders and not tensors:
        return None
    if isinstance(orders, BondOrders):
        for record in orders.bond_orders.values():
            note_array_view(record.values)
    order = getattr(source, "source_to_topology_atom_permutation", None)
    if order is None and not isinstance(source, Molecule):
        raise _missing_atom_order()
    properties = SimpleNamespace(
        charge_spin_populations=populations,
        bond_orders=orders,
        nmr=(
            SimpleNamespace(gauge=getattr(nmr, "gauge", None), shielding_tensors=tensors)
            if tensors
            else None
        ),
        qm_software=getattr(source, "qm_software", "UNKNOWN"),
    )
    # A one-shot iterator cannot be checked and then reused. Ordinary lists
    # and arrays remain borrowed, just like the atom-aligned matrices.
    if order is not None and not isinstance(order, Collection):
        order = tuple(order)
    if order is not None and any(index != value for index, value in enumerate(order)):
        raise ValueError("Embedding QM properties requires verified source atom order")

    def annotate(frame: Molecule, graph: RdMol) -> RdMol:
        resolved = order if order is not None else frame.source_to_topology_atom_permutation
        return embed_qm_properties(
            SimpleNamespace(**vars(properties), source_to_topology_atom_permutation=resolved),
            graph,
            embed_populations=embed_populations,
            embed_bond_orders=embed_bond_orders,
            embed_nmr=embed_nmr,
        )

    return annotate


def _missing_atom_order() -> MissingExportData:
    return MissingExportData(
        "Embedding QM properties requires verified source atom order",
        "source_to_topology_atom_permutation",
        hint="Verify the graph and source atom order before attaching per-site values.",
    )


def embed_qm_properties(
    source: object,
    graph: RdMol,
    *,
    embed_populations: bool,
    embed_bond_orders: bool,
    embed_nmr: bool,
) -> RdMol:
    """Annotate a copy of an atom-aligned graph, retaining only existing bonds."""
    populations = getattr(source, "charge_spin_populations", None) if embed_populations else None
    bond_orders = getattr(source, "bond_orders", None) if embed_bond_orders else None
    nmr = getattr(source, "nmr", None) if embed_nmr else None
    if not populations and not bond_orders and not getattr(nmr, "shielding_tensors", None):
        return Chem.Mol(graph)
    count = graph.GetNumAtoms()
    order = getattr(source, "source_to_topology_atom_permutation", None)
    if order is None:
        raise _missing_atom_order()
    if not isinstance(order, Collection):
        order = tuple(order)
    if len(order) != count or any(index != value for index, value in enumerate(order)):
        raise ValueError("Embedding QM properties requires verified source atom order")
    software = getattr(source, "qm_software", "UNKNOWN")
    rwmol = Chem.RWMol(graph)
    if populations is not None:
        for population, series in populations.population_items():
            if len(series.values) != count:
                raise ValueError(f"Population {population!r} must match the graph atom count")
            name = f"{population}_by_{software}".upper()
            for atom_idx, pop in enumerate(series.values):
                rwmol.GetAtomWithIdx(atom_idx).SetDoubleProp(name, pop)
            Chem.CreateAtomDoublePropertyList(rwmol, name)
    if bond_orders is not None:
        for bond_order, record in bond_orders.bond_order_items():
            if record.values.shape != (count, count):
                raise ValueError(
                    f"Bond-order matrix {bond_order!r} must match the graph atom count"
                )
            name = f"{bond_order}_by_{software}".upper()
            for bond in rwmol.GetBonds():
                val = float(record.values[bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()])
                if np.isfinite(val):
                    bond.SetDoubleProp(name, val)
                elif bond.HasProp(name):
                    bond.ClearProp(name)
            create_bond_double_property_list(rwmol, name)
    if nmr is not None and getattr(nmr, "shielding_tensors", None):
        _embed_shielding(rwmol, nmr, software)
    return rwmol.GetMol()


def _embed_shielding(rwmol: RdMol, nmr: NMR, software: str) -> None:
    """Export site-resolved shielding values in ppm and their conventions."""
    software_label = software or "UNKNOWN"
    property_suffix = f"BY_{software_label}".upper()
    numeric_property_names: set[str] = set()
    string_property_names: set[str] = set()
    tensor_labels = (
        ("XX", "XY", "XZ"),
        ("YX", "YY", "YZ"),
        ("ZX", "ZY", "ZZ"),
    )

    if gauge := getattr(nmr, "gauge", None):
        rwmol.SetProp(f"NMR_GAUGE_{property_suffix}", gauge)

    for shielding in nmr.shielding_tensors:
        if not 0 <= shielding.atom_index < rwmol.GetNumAtoms():
            raise ValueError("NMR shielding atom index is outside the molecular graph")
        atom = rwmol.GetAtomWithIdx(shielding.atom_index)
        if atom.GetSymbol() != shielding.atom_symbol:
            raise ValueError("NMR shielding atom symbol does not match the graph atom order")
        numeric_properties: dict[str, float] = {}
        if shielding.isotropic is not None:
            numeric_properties["NMR_SHIELDING_ISOTROPIC_PPM"] = float(
                shielding.isotropic.m_as("ppm")
            )
        if shielding.anisotropy is not None:
            numeric_properties["NMR_SHIELDING_ANISOTROPY_PPM"] = float(
                shielding.anisotropy.m_as("ppm")
            )
        if shielding.principal_values is not None:
            for principal_index, value in enumerate(
                shielding.principal_values.m_as("ppm"), start=1
            ):
                numeric_properties[f"NMR_SHIELDING_PRINCIPAL_VALUE_{principal_index}_PPM"] = float(
                    value
                )
        tensor = np.asarray(shielding.shielding_tensor.m_as("ppm"), dtype=float)
        for row_index, row_labels in enumerate(tensor_labels):
            for column_index, component_label in enumerate(row_labels):
                numeric_properties[f"NMR_SHIELDING_TENSOR_{component_label}_PPM"] = float(
                    tensor[row_index, column_index]
                )

        for property_name, value in numeric_properties.items():
            full_name = f"{property_name}_{property_suffix}"
            atom.SetDoubleProp(full_name, value)
            numeric_property_names.add(full_name)

        string_properties = {
            "NMR_SHIELDING_ANISOTROPY_CONVENTION": shielding.anisotropy_convention,
            "NMR_SHIELDING_ORIENTATION": shielding.orientation,
        }
        for property_name, value in string_properties.items():
            if value is None:
                continue
            full_name = f"{property_name}_{property_suffix}"
            atom.SetProp(full_name, value)
            string_property_names.add(full_name)

    for property_name in sorted(numeric_property_names):
        Chem.CreateAtomDoublePropertyList(rwmol, property_name)
    for property_name in sorted(string_property_names):
        Chem.CreateAtomStringPropertyList(rwmol, property_name)


def render_sdf_graph(source: Molecule, graph: RdMol | None) -> str:
    """Preserve the source topology convention for an ordinary or annotated graph."""
    if graph is None:
        return ""
    return sdf_block(graph, reconstructed=source.topology_reconstruction_status == "succeeded")


def render_population_sdf(
    source: BaseCalcFrame,
    embed_populations: bool,
    embed_bond_orders: bool,
    embed_nmr: bool,
) -> str:
    """Preserve the historical block defaults on top of the registered writer."""
    from molop.io.codec_registry import write_frame

    try:
        result = write_frame(
            "sdf",
            source,
            embed_populations=embed_populations,
            embed_bond_orders=embed_bond_orders,
            embed_nmr=embed_nmr,
        )
    except MissingExportData as exc:
        # The legacy block API signals an unavailable finite graph with "".
        # Propagate problems with the properties of an otherwise usable graph.
        if exc.fields == ("graph",):
            return ""
        raise
    if not isinstance(result, str):
        raise TypeError("An SDF frame writer must return a text block")
    return result


def write_population_sdf(
    source: BaseCalcFrame,
    filepath: os.PathLike | str,
    embed_populations: bool,
    embed_bond_orders: bool,
    embed_nmr: bool,
) -> None:
    """Validate the destination before requesting any graph reconstruction."""
    check_model_output_paths(source, [filepath])
    block = render_population_sdf(source, embed_populations, embed_bond_orders, embed_nmr)
    if not block:
        raise ValueError("Cannot write an SDF without a molecular graph.")
    write_rendered_files([(Path(filepath), block.encode("utf-8"))])
