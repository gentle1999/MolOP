"""Information loss, placeholders and conversion notes for wavefunction formats."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

import numpy as np

from molop.io.codecs._shared.export_diagnostics import (
    DiagnosticInputs,
    ExportAnalysis,
    ExportProfile,
    StoredFields,
    diagnostic_inputs,
    discarded_bonds,
    discarded_cell,
    discarded_energies,
    discarded_grid,
    discarded_orbitals,
    discarded_results,
    discarded_site_data,
    has_items,
)
from molop.io.codecs.writer_requirements import VIBRATIONS
from molop.io.logic.wavefunction._requirements import (
    MOLDEN_GEOMETRY,
    MOLDEN_VIBRATIONS,
    option_flag,
    stored_grid_selected,
)


def orbital_losses(result: ExportAnalysis, frame: StoredFields) -> StoredFields | None:
    """Inspect omitted orbital columns without re-evaluating the basis."""
    wf = getattr(frame, "wavefunction", None)
    if wf is None:
        return None
    wf = StoredFields(wf)
    if getattr(wf, "spin_resolved", False) and (
        (spins := getattr(wf, "spins", None)) is None or not len(spins)
    ):
        result.omitted.add("wavefunction.spin_resolved")
    if getattr(wf, "energies", None) is None:
        result.placeholders.add("wavefunction.energies")
    omitted_orbital_columns(result, wf)
    if (
        result.options.get("occupied_only")
        and (occ := getattr(wf, "occupations", None)) is not None
        and np.size(occ)
        and np.min(occ) <= 0
    ):
        result.omitted.add("virtual_orbitals")
    return wf


def omitted_orbital_columns(result: ExportAnalysis, wf: StoredFields) -> None:
    """Presence alone determines whether unrepresented arrays were discarded."""
    if has_items(getattr(wf, "density_matrices", None)):
        result.omitted.add("wavefunction.density_matrices")
    for field_name in ("overlap_matrix", "orthonormal_basis", "post_scf_norm"):
        if getattr(wf, field_name, None) is not None:
            result.omitted.add("wavefunction." + field_name)


def _cube_loss_inputs(result: ExportAnalysis, frame: StoredFields) -> None:
    grid = getattr(frame, "grid", None)
    replacement = result.options.get("grid")
    if grid is not None and (
        result.options.get("field") is not None or not stored_grid_selected(frame, replacement)
    ):
        result.omitted.add("grid")


@diagnostic_inputs(_cube_loss_inputs)
def _cube_losses(result: ExportAnalysis, frame: StoredFields) -> None:
    field = result.options.get("field")
    if field is not None:
        result.note(
            "sampled_grid",
            f"Samples {field} from molecular Gaussian orbitals on a finite grid.",
            ("wavefunction", "grid"),
        )
    _cube_loss_inputs(result, frame)


CUBE_PROFILE = ExportProfile(
    (
        discarded_site_data,
        discarded_cell,
        discarded_results,
        discarded_orbitals,
        discarded_energies,
        _cube_losses,
    )
)


def _omitted_mode_columns(vibrations: Any) -> list[str]:
    return [
        "vibrations." + name
        for name in (
            "reduced_masses",
            "force_constants",
            "raman_scattering_cross_sections",
            "raman_depolarization_ratios",
            "raman_depolarization_ratios_polarized",
            "raman_depolarization_ratios_unpolarized",
            "reported_imaginary",
            "source_program",
            "frequency_method",
            "raman_activity_method",
        )
        if has_items(getattr(vibrations, name, None))
    ]


def molden_vibration_losses(frame: Any) -> tuple[str, ...]:
    """Return ancillary properties outside Molden's frequency and intensity tables."""
    vibrations = frame.vibrations
    fields = _omitted_mode_columns(vibrations)
    mode_indices = getattr(vibrations, "mode_indices", None)
    if (
        mode_indices is not None
        and len(mode_indices)
        and (
            len(mode_indices) != len(vibrations.frequencies)
            or any(index != i for i, index in enumerate(mode_indices))
        )
    ):
        fields.append("vibrations.mode_indices")
    indices = getattr(vibrations, "source_mode_indices", None)
    if indices is not None and None in indices and any(index is not None for index in indices):
        fields.append("vibrations.source_mode_indices")
    return tuple(fields)


def _molden_loss_inputs(result: DiagnosticInputs, frame: StoredFields) -> None:
    geometry = option_flag(result.options, "structure_only")
    modes = VIBRATIONS.paths <= result.selected_paths
    # A property can supply either an orbital expansion or a missing value
    # allowing fallback. Observe both possible losses without invoking it.
    discarded_results(result, frame, vibrations=not modes or frame.is_dynamic("wavefunction"))
    if geometry or modes:
        discarded_orbitals(result, frame)
        if modes:
            vibrations = StoredFields(getattr(frame, "vibrations", None))
            result.omitted.update(_omitted_mode_columns(vibrations))
            result.paths.add("vibrations.mode_indices")
    elif (wf := getattr(frame, "wavefunction", None)) is not None:
        fields = StoredFields(wf)
        omitted_orbital_columns(result, fields)
        if getattr(fields, "virial_ratio", None) is not None:
            result.omitted.add("wavefunction.virial_ratio")


@diagnostic_inputs(_molden_loss_inputs)
def _molden_losses(result: ExportAnalysis, frame: StoredFields) -> None:
    # Use the writer's actual choice even when a property provided the data.
    geometry = result.mode == MOLDEN_GEOMETRY.name
    modes = result.mode == MOLDEN_VIBRATIONS.name
    if geometry:
        result.note(
            "structure_only",
            "Molden geometry only. No orbital or normal mode data are written.",
            ("wavefunction", "vibrations"),
        )
    discarded_results(result, frame, vibrations=not modes)
    if modes:
        if getattr(frame, "vibrations", None) is not None:
            result.omitted.update(molden_vibration_losses(frame))
        result.note(
            "vibrations_only",
            "Molden normal modes and geometry. No orbital data for the vibrational records.",
            ("wavefunction",),
        )
    if geometry or modes:
        discarded_orbitals(result, frame)
    elif (wf := orbital_losses(result, frame)) is not None and getattr(
        wf, "virial_ratio", None
    ) is not None:
        result.omitted.add("wavefunction.virial_ratio")


MOLDEN_PROFILE = ExportProfile(
    (
        discarded_site_data,
        discarded_cell,
        discarded_bonds,
        discarded_energies,
        discarded_grid,
        _molden_losses,
    )
)


def _symmetry_loss(result: ExportAnalysis, wf: StoredFields) -> None:
    symmetries = getattr(wf, "symmetries", None)
    if symmetries is None:
        return
    # A probe cannot consume a one-shot iterable or ask a malformed label
    # for its truth value. Leave those inputs to the ordinary validator.
    if isinstance(result, DiagnosticInputs) and not isinstance(symmetries, (list, tuple)):
        result.paths.add("wavefunction.symmetries")
        return
    for label in symmetries:
        if (
            isinstance(result, DiagnosticInputs)
            and label is not None
            and not isinstance(label, str)
        ):
            result.paths.add("wavefunction.symmetries")
            return
        if label:
            result.omitted.add("wavefunction.symmetries")
            return


def _wfn_loss_inputs(result: DiagnosticInputs, frame: StoredFields) -> None:
    if "wavefunction.orientation" not in result.selected_paths:
        # No complete orbital expansion has reached the metadata checks.
        return
    wf = StoredFields(getattr(frame, "wavefunction", None))
    omitted_orbital_columns(result, wf)
    _symmetry_loss(result, wf)


def _basis_field(record: Any, key: str, default: Any) -> Any:
    # Both the basis and its individual components accept model_dump() records.
    if isinstance(record, Mapping):
        return record.get(key, default)
    return getattr(record, key, default)


@diagnostic_inputs(_wfn_loss_inputs)
def _wfn_losses(result: ExportAnalysis, frame: StoredFields) -> None:
    wf = orbital_losses(result, frame)
    if wf is None:
        return
    _symmetry_loss(result, wf)
    functions = _basis_field(getattr(wf, "basis", None), "functions", ())
    if any(_basis_field(fn, "primitive_count", 0) > 1 for fn in functions):
        result.omitted.add("wavefunction.basis.contractions")
    if getattr(wf, "virial_ratio", None) is None:
        result.placeholders.add("wavefunction.virial_ratio")
    if getattr(getattr(frame, "energies", None), "total_energy", None) is None:
        result.placeholders.add("energies.total_energy")


WFN_PROFILE = ExportProfile(
    (
        discarded_site_data,
        discarded_cell,
        discarded_results,
        discarded_grid,
        _wfn_losses,
    )
)
