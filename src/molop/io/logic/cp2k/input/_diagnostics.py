"""CP2K input controls, site metadata and template warnings."""

from __future__ import annotations

from typing import Any

from molop.io.base_models.data_classes.periodic_cell import PeriodicCell
from molop.io.codecs._shared.export_diagnostics import (
    STRUCTURE_CHECKS,
    DiagnosticInputs,
    ExportAnalysis,
    ExportProfile,
    StoredFields,
    diagnostic_inputs,
    has_items,
)
from molop.io.logic.qm.periodic_writer import (
    check_cell_replacement,
    discarded_site_bonds,
    observe_cell_losses,
    source_axes,
)


def _discarded_controls(result: ExportAnalysis, frame: StoredFields) -> None:
    if has_items(getattr(frame, "cp2k_sections", None)):
        result.omitted.add("cp2k_sections")
    if result.periodic:
        for name in ("project_name", "run_type"):
            if getattr(frame, name, None):
                result.omitted.add(name)
    suffixes = getattr(frame, "coordinate_suffixes", None)
    if suffixes is not None and has_items(suffixes):
        try:
            if any(has_items(row) for row in suffixes):
                result.omitted.add("coordinate_suffixes")
        except TypeError:
            result.omitted.add("coordinate_suffixes")


def _discarded_inputs(result: DiagnosticInputs, frame: StoredFields) -> None:
    _discarded_controls(result, frame)
    # The loss report compares labels with element symbols, but never
    # interprets the contents of a discarded COORD suffix.
    if has_items(getattr(frame, "kind_labels", None)):
        result.paths.add("kind_labels")
        result.paths.add("atoms" if getattr(frame, "atoms", None) is not None else "atom_symbols")


@diagnostic_inputs(_discarded_inputs)
def discarded_cp2k_fields(result: ExportAnalysis, frame: StoredFields) -> None:
    _discarded_controls(result, frame)
    labels = getattr(frame, "kind_labels", None)
    if labels is not None and has_items(labels):
        from molop.io.codecs._shared.frame_data import frame_atom_sequence
        from molop.structure.utils import pt

        try:
            numbers = frame_atom_sequence(frame)
            match = len(labels) == len(numbers) and all(
                isinstance(label, str) and label == pt.GetElementSymbol(number)
                for label, number in zip(labels, numbers, strict=True)
            )
        except (TypeError, ValueError):
            match = False
        if not match:
            result.omitted.add("kind_labels")


def cp2k_template_defaults_pbc(source: Any, options: dict[str, Any]) -> bool:
    """Only a template may omit PERIODIC for a cell whose axes are unknown."""
    if not options.get("structure_only") or options.get("pbc") is not None:
        return False
    cell = options.get("cell")
    if isinstance(cell, PeriodicCell):
        return cell.pbc is None
    if getattr(source, "cp2k_sections", None):
        from molop.io.logic.cp2k.input.renderer import cp2k_source

        source = cp2k_source(source)
    original = getattr(source, "cell", None)
    return original is not None and source_axes(source, original) is None


def _control_losses(result: ExportAnalysis, source: Any) -> None:
    options = result.options
    omitted = result.omitted
    saved = (
        "cp2k_sections" in result.selection.fields
        if result.selection is not None
        else has_items(getattr(source, "cp2k_sections", None))
    )
    reuse = saved and not options.get("structure_only")
    for name in ("charge", "multiplicity", "project_name"):
        value = getattr(source, name, None)
        if value is not None and options.get(name) is not None and options[name] != value:
            omitted.add(name)
    if run_type := getattr(source, "run_type", None):
        output_run = options.get("run_type") or (run_type if reuse else "ENERGY_FORCE")
        if not isinstance(run_type, str) or output_run.upper() != run_type.upper():
            omitted.add("run_type")

    if not reuse:
        if saved:
            omitted.add("cp2k_sections")
        for name in ("model_chemistry", "task_requests"):
            if getattr(source, name, None):
                omitted.add(name)


def _input_loss_inputs(result: DiagnosticInputs, frame: StoredFields) -> None:
    # An override hides the original value from rendering. Compare the same
    # omission conditions as the report, without parsing a saved job again.
    _control_losses(result, frame)
    saved = has_items(getattr(frame, "cp2k_sections", None))
    if saved:
        # A missing top-level control may still be supplied by a saved section.
        for key in ("charge", "multiplicity", "project_name", "run_type"):
            if getattr(frame, key, None) is None:
                result.paths.add(key)
    observe_cell_losses(result, frame, _boundary_losses, inherited=saved)


@diagnostic_inputs(_input_loss_inputs)
def _input_losses(result: ExportAnalysis, frame: StoredFields) -> None:
    from molop.io.logic.cp2k.input.renderer import cp2k_source

    options = result.options
    if options.get("structure_only"):
        result.note(
            "structure_only",
            "CP2K geometry template. Supply electronic settings before running a calculation.",
            ("method", "basis_set", "potential"),
        )
    source = cp2k_source(frame) if getattr(frame, "cp2k_sections", None) else frame
    _boundary_losses(result, source)
    _control_losses(result, source)


def _boundary_losses(result: ExportAnalysis, source: Any) -> None:
    from molop.io.logic.cp2k.input.renderer import CP2K_TEMPLATE_PBC_NOTE

    options = result.options
    omitted = result.omitted
    axes = check_cell_replacement(result, source)
    supplied_axes = getattr(options.get("cell"), "pbc", axes)
    explicit = options.get("pbc")
    output_axes = tuple(explicit) if explicit is not None else supplied_axes
    if axes is not None and output_axes != axes:
        omitted.add("pbc")
    if cp2k_template_defaults_pbc(source, options):
        # A template without PERIODIC reads back as XYZ, even if the
        # original output only reported the three lattice vectors.
        result.note("default_periodicity", CP2K_TEMPLATE_PBC_NOTE, ("pbc",))
        omitted.add("pbc")


CP2KINP_PROFILE = ExportProfile(
    (*STRUCTURE_CHECKS, discarded_site_bonds, _input_losses),
    periodic=True,
    native_metadata=discarded_cp2k_fields,
)

# Original import path for the CP2K profile.
INPUT_PROFILE = CP2KINP_PROFILE
