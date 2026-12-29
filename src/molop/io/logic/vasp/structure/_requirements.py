"""Input selection and required fields for VASP structure documents."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

import numpy as np

from molop.io.base_models.data_classes.comments import CommentContainer
from molop.io.base_models.data_classes.periodic_cell import PeriodicCell
from molop.io.codecs._shared.export_diagnostics import StoredFields
from molop.io.codecs._shared.frame_data import atom_paths, first_comment_paths
from molop.io.codecs.writer_requirements import ATOMS, CELL, COORDS, WriterField, WriterMode
from molop.io.logic.qm.periodic_writer import missing_site_paths


def use_xdatcar_flags(native: bool, include_selective_dynamics: bool | None) -> bool:
    """Only retain the optional XDATCAR flags by default on a trajectory that had them."""
    if include_selective_dynamics is None:
        return native
    return isinstance(include_selective_dynamics, (bool, np.bool_)) and bool(
        include_selective_dynamics
    )


_FLAGS = WriterField("selective_dynamics", ("selective_dynamics",))
_METADATA = ("comments", "coordinate_mode")


def structure_paths(
    source: StoredFields, options: Mapping[str, Any], paths: frozenset[str]
) -> frozenset[str]:
    """Watch the title, image number and flags actually preserved by this document."""
    return structure_inputs(source, options, paths)[1]


def structure_inputs(
    source: StoredFields, options: Mapping[str, Any], paths: frozenset[str]
) -> tuple[bool, frozenset[str]]:
    """A bundle cannot reach its control files until the geometry is present."""
    trajectory = "configuration_index" in paths
    mode = XDATCAR if trajectory else POSCAR
    if missing := missing_site_paths(source, mode, cell=options.get("cell")):
        return False, missing
    paths = atom_paths(source, paths)
    native_image = getattr(source, "configuration_index", None) is not None if trajectory else False
    possible_image = native_image or (trajectory and source.is_dynamic("configuration_index"))
    if native_image:
        paths -= {"frame_id"}
    keep = options.get("include_selective_dynamics")
    if trajectory and not use_xdatcar_flags(possible_image, keep):
        paths -= _FLAGS.paths
    if options.get("cell") is not None:
        paths -= CELL.paths
    elif isinstance(getattr(source, "cell", None), PeriodicCell):
        # POSCAR and XDATCAR use the vectors alone. Axes affect loss reporting.
        paths = (paths - CELL.paths) | {"cell.vectors"}
    use_mode = options.get("coordinate_mode") is None and (not trajectory or possible_image)
    if not use_mode:
        paths -= {"coordinate_mode"}
    if options.get("title") is not None:
        return True, paths - {"comments"}
    comments = getattr(source, "comments", None)
    if isinstance(comments, CommentContainer):
        selected, title = first_comment_paths(comments, "title")
        paths = (paths - {"comments"}) | selected
    else:
        title = comments if isinstance(comments, str) else None
        # Plain collections supply neither text nor a first_text() method.
        if type(comments) in (tuple, list, dict):
            paths -= {"comments"}
    # The fallback title distinguishes native blank titles from a new frame.
    if not title and not use_mode and getattr(source, "coordinate_mode", None) is None:
        paths |= {"coordinate_mode"}
    return True, paths


POSCAR = WriterMode(
    "cell",
    (ATOMS, COORDS, CELL.accepting("cell")),
    (_FLAGS, WriterField("metadata", _METADATA).accepting("coordinate_mode").accepting("title")),
    dependencies=structure_paths,
)
XDATCAR = WriterMode(
    "cell",
    POSCAR.required,
    (
        _FLAGS,
        WriterField("metadata", (*_METADATA, "configuration_index", "frame_id"))
        .accepting("coordinate_mode")
        .accepting("title"),
    ),
    extra_args=("include_selective_dynamics",),
    dependencies=structure_paths,
)


POSCAR_MODES = (POSCAR,)
XDATCAR_MODES = (XDATCAR,)
