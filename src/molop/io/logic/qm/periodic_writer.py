"""Resolve Cartesian site data and an optional cell override for periodic writers."""

from __future__ import annotations

from collections.abc import Mapping, Sequence, Set
from dataclasses import dataclass
from typing import Any, TypeAlias

import numpy as np
from pint.facets.plain import PlainQuantity

from molop.io.base_models.data_classes.periodic_cell import PeriodicCell, _triples, _validate_pbc
from molop.io.codec_exceptions import MissingExportData
from molop.io.codecs._export.prepared import note_array_view
from molop.io.codecs._shared.export_diagnostics import (
    DiagnosticInputs,
    ExportAnalysis,
    ExportCheck,
    StoredFields,
    has_items,
    loss_flags,
)
from molop.io.codecs._shared.frame_data import (
    atom_paths,
    borrowed_cartesian_positions,
    frame_atom_sequence,
)
from molop.io.codecs.writer_requirements import ATOMS, WriterMode
from molop.utils.types import PintArrayNx3


CellInput: TypeAlias = PeriodicCell | PlainQuantity | np.ndarray | Sequence[Sequence[float]]


@dataclass(frozen=True, slots=True)
class PeriodicSites:
    """Borrow only the columns required for a geometry export."""

    cell: PeriodicCell
    atoms: Sequence[int]
    coords: PintArrayNx3
    selective_dynamics: Sequence[Sequence[bool]] | None


def positions_agree(original: np.ndarray, restored: np.ndarray) -> bool:
    """Check Cartesian round-trip error in Å, including underflow near the origin."""
    # An ill-conditioned cell can hide a lost Cartesian component in the
    # difference between two large fractional terms. A fixed absolute
    # tolerance can also hide the loss of an entire very small position.
    for start in range(0, len(original), 16_384):
        rows = slice(start, start + 16_384)
        row_scale = np.max(np.abs(original[rows]), axis=1, keepdims=True)
        if not np.allclose(
            restored[rows], original[rows], rtol=1e-12, atol=1e-10 * np.minimum(row_scale, 1.0)
        ):
            return False
    return True


def source_axes(source: Any, cell: Any) -> tuple[bool, bool, bool] | None:
    """Read axes from a cell, falling back to a separately supplied frame field."""
    if isinstance(cell, PeriodicCell) and cell.pbc is not None:
        return cell.pbc
    return _validate_pbc(getattr(source, "pbc", None))


def check_cell_replacement(result: ExportAnalysis, source: Any) -> tuple[bool, bool, bool] | None:
    """Report discarded vectors or invalid axes and return the original boundaries."""
    omitted = result.omitted
    options = result.options
    original = getattr(source, "cell", None)
    replacement = options.get("cell")
    if original is not None and replacement is not None:
        after = _triples(getattr(replacement, "vectors", replacement))
        try:
            before = _triples(getattr(original, "vectors", original))
        except (TypeError, ValueError, OverflowError):
            # The renderer already validated the replacement. A discarded
            # value can be invalid without making the new cell unusable.
            omitted.add("cell")
        else:
            if before.shape != after.shape or not np.allclose(
                before, after, rtol=1e-13, atol=1e-14
            ):
                omitted.add("cell")

    try:
        axes = source_axes(source, original)
    except (TypeError, ValueError):
        omitted.add("pbc")
        axes = None
    return axes


def _small_matrix(value: Any) -> bool:
    if isinstance(value, PeriodicCell):
        value = value.vectors
    if isinstance(value, PlainQuantity):
        value = value.magnitude
    if isinstance(value, np.ndarray):
        return value.shape == (3, 3)
    return (
        isinstance(value, (tuple, list))
        and len(value) == 3
        and all(
            isinstance(row, (tuple, list))
            and len(row) == 3
            and all(isinstance(n, (int, float, np.number)) for n in row)
            for row in value
        )
    )


def _stored_axes(value: Any) -> bool:
    if isinstance(value, np.ndarray):
        return value.shape == (3,)
    return value is None or (
        isinstance(value, (list, tuple))
        and len(value) == 3
        and all(isinstance(flag, (bool, np.bool_)) for flag in value)
    )


def observe_cell_losses(
    result: DiagnosticInputs,
    source: StoredFields,
    compare: ExportCheck,
    *,
    inherited: bool = False,
) -> None:
    """Compare the loss flags for ordinary cells without resolving custom providers.

    Only nine vector components and three boundary flags may participate in
    a diagnostic probe. Saved controls and other representations retain the
    normal field revision instead of loading or converting them on reuse.
    """
    original = getattr(source, "cell", None)
    nested = original.pbc if isinstance(original, PeriodicCell) else None
    axes = nested if nested is not None else getattr(source, "pbc", None)
    replacement = result.options.get("cell")
    if (
        not inherited
        and _stored_axes(axes)
        and (
            original is None
            or replacement is None
            or (_small_matrix(original) and _small_matrix(replacement))
        )
    ):
        compare(result, source)
        return
    result.paths.add("cell")
    if nested is None:
        result.paths.add("pbc")


@loss_flags
def discarded_site_bonds(result: ExportAnalysis, source: StoredFields) -> None:
    if has_items(getattr(source, "bonds", None)):
        result.omitted.add("bonds")


def _site_coordinates(source: Any) -> Any:
    coords = getattr(source, "coords", None)
    if getattr(coords, "size", None) == 0 or (isinstance(coords, Sequence) and not len(coords)):
        return None
    return coords


def missing_site_paths(
    source: StoredFields, mode: WriterMode, *, cell: object
) -> frozenset[str] | None:
    """Before the shape checks, only the element sequence and missing columns matter."""
    atoms = getattr(source, "atoms", None)
    if source.is_dynamic("atoms") or source.is_dynamic("coords"):
        return None
    if atoms is None:
        if source.is_dynamic("atom_symbols"):
            return None
        atoms = getattr(source, "atom_symbols", None)
    if cell is None:
        if source.is_dynamic("cell"):
            return None
        cell = getattr(source, "cell", None)
    if isinstance(atoms, (list, tuple, np.ndarray)) and not len(atoms):
        atoms = None
    coords = getattr(source, "coords", None)
    if coords is not None and not isinstance(coords, (list, tuple, np.ndarray, PlainQuantity)):
        # A custom provider can compute its size on first access.
        return None
    missing = mode.missing_fields(
        {"atoms": atoms, "coords": _site_coordinates(source), "cell": cell},
        groups=("atoms", "coords", "cell"),
    )
    if not missing:
        return None
    return atom_paths(source, ATOMS.paths).union(missing)


def periodic_sites(
    source: Any, mode: WriterMode, *, cell: CellInput | None = None
) -> tuple[Sequence[int], Any]:
    """Require the same ordered sites for periodic and unboxed CP2K geometries."""
    atoms = frame_atom_sequence(source)
    coords = _site_coordinates(source)
    missing = mode.missing_fields(
        {"atoms": atoms or None, "coords": coords, "cell": cell},
        groups=("atoms", "coords", "cell"),
    )
    if missing:
        raise MissingExportData(
            "Missing geometry data: " + ", ".join(missing),
            *missing,
            hint="Select a frame with positions and supply cell=PeriodicCell(...) if needed.",
        )
    return atoms, coords


def periodic_export_structure(
    source: Any,
    mode: WriterMode,
    *,
    cell: CellInput | None = None,
    pbc: tuple[bool, bool, bool] | None = None,
    selective_dynamics: Sequence[Sequence[bool]] | None = None,
) -> PeriodicSites:
    """Validate only sites and columns selected by the target renderer."""
    vectors = getattr(source, "cell", None) if cell is None else cell
    atoms, coords = periodic_sites(source, mode, cell=vectors)
    if not all(atoms):
        raise ValueError("Periodic structures require real atoms")
    positions = borrowed_cartesian_positions(coords)
    if positions.shape != (len(atoms), 3):
        raise ValueError("Expected one coordinate row per atom")
    flags = selective_dynamics
    if flags is not None:
        note_array_view(flags)
        if isinstance(flags, (Mapping, Set, str, bytes)) or len(flags) != len(atoms):
            raise ValueError("Expected one selective dynamics mask per atom")
        if isinstance(flags, np.ndarray) and flags.dtype.kind == "b":
            valid = flags.shape == positions.shape and not np.ma.is_masked(flags)
        else:
            valid = all(
                not isinstance(row, (Mapping, Set))
                and len(row) == 3
                and all(isinstance(flag, (bool, np.bool_)) for flag in row)
                for row in flags
            )
        if not valid:
            raise ValueError("Expected three booleans per selective dynamics mask")
    # The public PeriodicStructure owns its coordinates and builds a topology.
    # A writer needs only a checked cell and borrowed rows in source order.
    box = PeriodicCell.model_validate({"vectors": getattr(vectors, "vectors", vectors), "pbc": pbc})
    return PeriodicSites(box, atoms, positions, flags)
