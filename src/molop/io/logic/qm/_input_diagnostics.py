"""Information lost when a molecular input writer starts a new job."""

from __future__ import annotations

from molop.io.codecs._shared.export_diagnostics import (
    MOLECULE_CHECKS,
    ExportAnalysis,
    ExportProfile,
    StoredFields,
    diagnostic_inputs,
    has_items,
    loss_flags,
)


@loss_flags
def _new_job_losses(result: ExportAnalysis, frame: StoredFields) -> None:
    if result.options.get("method") is None:
        return
    from molop.io.codecs.input_sources import NEW_JOB_FIELDS, NEW_JOB_NON_NULL_FIELDS

    for name in ("keywords", "resources_raw", *NEW_JOB_FIELDS):
        if has_items(getattr(frame, name, None)):
            result.omitted.add(name)
    for name in NEW_JOB_NON_NULL_FIELDS:
        if getattr(frame, name, None) is not None:
            result.omitted.add(name)
    model = getattr(frame, "model_chemistry", None)
    chemistry = StoredFields(model)
    for name in (
        "dispersion_correction",
        "solvation_model",
        "solvent",
        "relativistic",
        "auxiliary_basis_set",
    ):
        value = dict.get(model, name) if isinstance(model, dict) else getattr(chemistry, name, None)
        if value:
            result.omitted.add("model_chemistry." + name)
    for name in ("excited_state_requests", "multireference_requests"):
        if getattr(frame, name, None):
            result.omitted.add(name)


def molecular_input_profile(*, variant_hint: str = "") -> ExportProfile:
    @diagnostic_inputs()
    def method_variant(result: ExportAnalysis, frame: StoredFields) -> None:
        if str(result.options.get("method", "")).strip().upper() == "B3LYP":
            detail = "B3LYP defaults can vary between programs."
            if variant_hint:
                detail += " " + variant_hint
            result.note("method_variant", detail, ("method",))

    return ExportProfile((*MOLECULE_CHECKS, _new_job_losses, method_variant))
