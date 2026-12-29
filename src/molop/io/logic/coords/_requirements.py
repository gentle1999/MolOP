"""Field selections and option parsing for the structure writers."""

from __future__ import annotations

import sys
from collections.abc import Mapping
from dataclasses import replace
from typing import Any, Literal, TypeAlias, get_args

import numpy as np

from molop.io.base_models.data_classes.comments import CommentContainer
from molop.io.base_models.data_classes.periodic_cell import PeriodicCell
from molop.io.base_models.data_classes.populations import ChargeSpinPopulations
from molop.io.base_models.data_classes.properties import BondOrders
from molop.io.base_models.data_classes.spectroscopy import ShieldingTensor
from molop.io.base_models.Molecule import Molecule
from molop.io.codec_types import boolean_option
from molop.io.codecs._shared.export_diagnostics import StoredFields, has_items
from molop.io.codecs._shared.frame_data import atom_paths, first_comment_paths
from molop.io.codecs._shared.graph_input import GRAPH_MODES, graph_dependencies, rejected_graph
from molop.io.codecs.writer_requirements import (
    ATOMS,
    CELL,
    COORDS,
    GRAPH,
    PBC,
    STATE,
    WriterField,
    WriterMode,
)
from molop.io.logic.coords._xyz_comment import xyz_boundary_keys


_COMMENT = WriterField(
    "metadata",
    ("comments",),
    (("comment",),),
    extra_paths=("comments.items.kind", "comments.items.text"),
).accepting("comment")


def _xyz_dependencies(
    source: StoredFields, options: Mapping[str, Any], paths: frozenset[str]
) -> frozenset[str]:
    paths = atom_paths(source, paths)
    # The empty-string option still falls back to the stored comment.
    replacement = options.get("comment")
    blank = options.get("blank_comment")
    if (isinstance(replacement, str) and replacement) or (
        isinstance(blank, (bool, np.bool_)) and blank
    ):
        return paths - _COMMENT.paths - CELL.paths - PBC.paths
    comment = getattr(source, "comment", None)
    if isinstance(comment, str) and comment:
        paths -= _COMMENT.paths - {"comment"}
    elif isinstance(comments := getattr(source, "comments", None), CommentContainer):
        selected, comment = first_comment_paths(comments, "comment")
        paths = paths - (_COMMENT.paths - {"comment"}) | selected
    elif type(comments) in (list, tuple):
        # Bare sequences have no first_text method for a common comment.
        paths -= _COMMENT.paths - {"comment"}
        comment = ""
    elif comments is not None or source.static("comments") is not None:
        comment = None
    elif source.static("comment") is None:
        comment = ""
    # A third-party comment getter may supply an extended XYZ declaration.
    # Only rule out the lattice when the actual stored text is available.
    if (
        not source.is_dynamic("comment")
        and isinstance(comment, str)
        and not xyz_boundary_keys(comment)
    ):
        return paths - CELL.paths - PBC.paths
    if isinstance(getattr(source, "cell", None), PeriodicCell):
        return paths - {"pbc"}
    return paths


XYZ_MODES = (
    WriterMode(
        "geometry",
        (ATOMS, COORDS),
        (STATE, CELL, PBC, _COMMENT),
        extra_args=("blank_comment",),
        dependencies=_xyz_dependencies,
    ),
)


def smi_keep_hydrogens(options: Mapping[str, Any]) -> bool:
    return boolean_option(options.get("keep_hydrogens", True), "keep_hydrogens")


def _smiles_dependencies(
    source: StoredFields, options: Mapping[str, Any], paths: frozenset[str]
) -> frozenset[str]:
    try:
        smi_keep_hydrogens(options)
    except TypeError:
        return frozenset()
    return graph_dependencies(source, include_positions=False, paths=paths)


SMI_MODES = (
    WriterMode(
        "graph",
        (GRAPH,),
        (STATE,),
        extra_args=("keep_hydrogens",),
        dependencies=_smiles_dependencies,
    ),
    WriterMode(
        "infer",
        (ATOMS, COORDS, STATE),
        extra_args=("keep_hydrogens",),
        dependencies=_smiles_dependencies,
    ),
)


_ORDER = "source_to_topology_atom_permutation"
_POPULATIONS = "charge_spin_populations.populations.*.values"
_ORDERS = "bond_orders.bond_orders.*.values"
_SHIELDINGS = tuple(f"nmr.shielding_tensors.{name}" for name in ShieldingTensor.model_fields)
QM_PROPERTIES = WriterField(
    "properties",
    ("charge_spin_populations", _ORDER),
    (("bond_orders", _ORDER), ("nmr", _ORDER)),
    extra_paths=(_POPULATIONS, _ORDERS, *_SHIELDINGS, "nmr.gauge"),
)
QM_METADATA = WriterField("metadata", ("qm_software",))
QM_PATHS = QM_PROPERTIES.paths | QM_METADATA.paths


def graph_engine(value: object) -> Literal["rdkit", "openbabel"]:
    """Make the dependency selector and writer agree on scalar engine options."""
    if value == "rdkit":
        return "rdkit"
    if value == "openbabel":
        return "openbabel"
    raise ValueError(f"Unsupported engine: {value}")


def qm_dependencies(
    source: StoredFields, *, embed_populations: bool, embed_bond_orders: bool, embed_nmr: bool
) -> set[str]:
    """Follow prepare_qm_properties, including the first addition of a result."""
    paths = set()
    present = False
    # Native property lists use only the dictionary keys and numeric values.
    # A custom provider can implement its iterator using other stored fields.
    if embed_populations:
        populations = getattr(source, "charge_spin_populations", None)
        paths.add(
            _POPULATIONS
            if type(populations) is ChargeSpinPopulations
            else "charge_spin_populations"
        )
        present = has_items(populations) or source.is_dynamic("charge_spin_populations")
    if embed_bond_orders:
        orders = getattr(source, "bond_orders", None)
        paths.add(_ORDERS if type(orders) is BondOrders else "bond_orders")
        present = present or has_items(orders) or source.is_dynamic("bond_orders")
    if embed_nmr:
        # Only per-atom shielding data is written. Pairwise coupling matrices
        # can be large and are independent of the annotated graph.
        paths.update(_SHIELDINGS)
        nmr = StoredFields(getattr(source, "nmr", None))
        if (
            has_items(getattr(nmr, "shielding_tensors", None))
            or source.is_dynamic("nmr")
            or nmr.is_dynamic("shielding_tensors")
        ):
            paths.add("nmr.gauge")
            present = True
    if present:
        paths.update((_ORDER, "qm_software"))
    return paths


_EMBED_ARGS = ("embed_populations", "embed_bond_orders", "embed_nmr")


def sdf_options(
    options: Mapping[str, Any],
) -> tuple[Literal["rdkit", "openbabel"], dict[str, bool]]:
    engine = graph_engine(options.get("engine", "rdkit"))
    flags = {key: boolean_option(options.get(key, False), key) for key in _EMBED_ARGS}
    if engine != "rdkit" and any(flags.values()):
        raise ValueError("Embedding QM properties requires engine='rdkit'")
    return engine, flags


def _sdf_dependencies(
    source: StoredFields, options: Mapping[str, Any], paths: frozenset[str]
) -> frozenset[str]:
    try:
        engine, flags = sdf_options(options)
    except (TypeError, ValueError):
        # Invalid options stop the writer before it reads the source.
        return frozenset()
    # Even the Open Babel backend validates the supplied graph via RDKit.
    graph = graph_dependencies(source, include_positions=True, paths=paths - QM_PATHS)
    if engine != "rdkit" or not any(flags.values()) or rejected_graph(source):
        return graph
    return graph | (paths & qm_dependencies(source, **flags))


SDF_MODES = tuple(
    replace(
        mode,
        optional=(*mode.optional, QM_PROPERTIES, QM_METADATA),
        extra_args=(*mode.extra_args, *_EMBED_ARGS),
        dependencies=_sdf_dependencies,
    )
    for mode in GRAPH_MODES
)


# The Windows wheels omit Open Babel's XML plugins. The render signature,
# option discovery and preflight must advertise the same choices.
if sys.platform == "win32":
    CMLEngine: TypeAlias = Literal["rdkit"]
else:
    CMLEngine: TypeAlias = Literal["rdkit", "openbabel"]


def cml_engine(value: object) -> Literal["rdkit", "openbabel"]:
    engine = graph_engine(value)
    if engine not in get_args(CMLEngine):
        raise ValueError("CML output on Windows supports only engine='rdkit'")
    return engine


def cml_embeds_qm(source: StoredFields, engine: str) -> bool:
    return engine == "rdkit" and callable(source.static("qm_embedded_rdmol"))


def _cml_dependencies(
    source: StoredFields, options: Mapping[str, Any], paths: frozenset[str]
) -> frozenset[str]:
    try:
        engine = cml_engine(options.get("engine", "rdkit"))
    except (TypeError, ValueError):
        return frozenset()
    embedded = cml_embeds_qm(source, engine)
    graph = graph_dependencies(
        source,
        include_positions=True,
        prefer_openbabel=engine == "openbabel",
        external_provider=embedded,
        paths=paths - QM_PATHS - {"qm_embedded_rdmol"},
    )
    rejected = rejected_graph(source)
    if rejected and not source.is_instance(Molecule):
        # A supplied but untrusted native object has a backend-specific error.
        graph |= paths & {"rdmol" if engine == "rdkit" else "omol"}
    if engine != "rdkit":
        return graph
    selected = {"qm_embedded_rdmol"}
    if embedded and not rejected:
        selected.update(
            qm_dependencies(source, embed_populations=True, embed_bond_orders=True, embed_nmr=True)
        )
    return graph | (paths & selected)


CML_MODES = tuple(
    replace(
        mode,
        extra_paths=(*sorted(QM_PATHS), "qm_embedded_rdmol"),
        dependencies=_cml_dependencies,
    )
    for mode in GRAPH_MODES
)
