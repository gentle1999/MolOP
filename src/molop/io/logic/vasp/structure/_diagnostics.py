"""Boundary and site metadata losses in VASP structure documents."""

from __future__ import annotations

from molop.io.base_models.data_classes.periodic_cell import PeriodicCell
from molop.io.base_models.DataClasses import QMModelChemistry
from molop.io.codecs._shared.export_diagnostics import (
    STRUCTURE_CHECKS,
    DiagnosticInputs,
    ExportAnalysis,
    ExportProfile,
    StoredFields,
    diagnostic_inputs,
    has_items,
    loss_flags,
)
from molop.io.logic.qm.periodic_writer import (
    check_cell_replacement,
    discarded_site_bonds,
    observe_cell_losses,
)
from molop.io.logic.vasp.structure._requirements import use_xdatcar_flags


@loss_flags
def discarded_vasp_fields(result: ExportAnalysis, frame: StoredFields) -> None:
    if getattr(frame, "selective_dynamics", None) is not None:
        result.omitted.add("selective_dynamics")
    if result.periodic:
        _discarded_index(result, frame)


@loss_flags
def _discarded_index(result: ExportAnalysis, frame: StoredFields) -> None:
    if getattr(frame, "configuration_index", None) is not None:
        result.omitted.add("configuration_index")


@loss_flags
def _discarded_flags(result: ExportAnalysis, frame: StoredFields) -> None:
    if result.selection is not None:
        keep = "selective_dynamics" in result.selection.fields
    else:
        keep = use_xdatcar_flags(
            getattr(frame, "configuration_index", None) is not None,
            result.options.get("include_selective_dynamics"),
        )
    if not keep and getattr(frame, "selective_dynamics", None) is not None:
        result.omitted.add("selective_dynamics")


def _structure_inputs(result: DiagnosticInputs, source: StoredFields) -> None:
    observe_cell_losses(result, source, _boundary_losses)
    _omitted_settings(result, source)


@diagnostic_inputs(_structure_inputs)
def _structure_losses(result: ExportAnalysis, source: StoredFields) -> None:
    _boundary_losses(result, source)
    _omitted_settings(result, source)


def _boundary_losses(result: ExportAnalysis, source: StoredFields) -> None:
    original = getattr(source, "cell", None)
    replacement = result.options.get("cell")
    axes = check_cell_replacement(result, source)
    supplied_axes = getattr(replacement, "pbc", axes)
    omitted = result.omitted
    # These formats have no representation for partial or unknown PBC.
    has_boundaries = original is not None or axes is not None
    if (has_boundaries and axes != (True, True, True)) or (
        isinstance(replacement, PeriodicCell) and supplied_axes != (True, True, True)
    ):
        omitted.add("pbc")


def has_chemistry(value: object) -> bool:
    """An empty chemistry container is a default, not a discarded calculation."""
    if isinstance(value, QMModelChemistry):
        return any(has_items(getattr(value, name, None)) for name in type(value).model_fields)
    return has_items(value)


def _omitted_settings(result: ExportAnalysis, source: StoredFields) -> None:
    omitted = result.omitted
    if getattr(source, "charge", None) not in (None, 0):
        omitted.add("charge")
    if getattr(source, "multiplicity", None) not in (None, 1):
        omitted.add("multiplicity")
    if has_chemistry(getattr(source, "model_chemistry", None)):
        omitted.add("model_chemistry")
    if has_items(getattr(source, "task_requests", None)):
        omitted.add("task_requests")


_CHECKS = (*STRUCTURE_CHECKS, discarded_site_bonds, _structure_losses)
POSCAR_PROFILE = ExportProfile(
    (*_CHECKS, _discarded_index), periodic=True, native_metadata=discarded_vasp_fields
)
XDATCAR_PROFILE = ExportProfile(
    (*_CHECKS, _discarded_flags), periodic=True, native_metadata=discarded_vasp_fields
)
