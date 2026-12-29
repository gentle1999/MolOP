"""Loss diagnostics for Gaussian log export."""

from collections.abc import Iterable, Mapping

from molop.io.codecs._shared.export_diagnostics import (
    DiagnosticInputs,
    ExportAnalysis,
    ExportProfile,
    StoredFields,
    discarded_cell,
    discarded_grid,
    discarded_site_data,
    has_items,
    loss_flags,
)


@loss_flags
def _fakeg_losses(result: ExportAnalysis, frame: StoredFields) -> None:
    from molop.io.base_models.data_classes.thermochemistry import ENERGY_FIELDS, Energies

    if getattr(frame, "wavefunction", None) is not None:
        result.omitted.add("wavefunction")
    # The synthetic SCF Done line represents the reference only. The other
    # energy fields matter to the report by presence, never by value.
    energies = getattr(frame, "energies", None)
    if energies is None:
        return
    keys: Iterable[str]
    if isinstance(energies, Mapping):
        # The whole mapping is tracked for validation. Only read its keys
        # during reporting, since a third-party mapping may load its values.
        if isinstance(result, DiagnosticInputs):
            return
        keys = (key for key in ENERGY_FIELDS if energies.get(key) is not None)
        observations = energies.get("observations")
    elif isinstance(result, DiagnosticInputs):
        stored = StoredFields(energies)
        if isinstance(energies, Energies):
            keys = (key for key in ENERGY_FIELDS if getattr(stored, key, None) is not None)
        else:
            result.paths.add("energies.energy")
            keys = ()
        observations = getattr(stored, "observations", None)
    else:
        keys = getattr(energies, "energy", None) or ()
        observations = getattr(energies, "observations", None)
    result.omitted.update("energies." + key for key in keys if key != "reference_energy")
    if has_items(observations):
        result.omitted.add("energies.observations")


FAKEG_PROFILE = ExportProfile((discarded_site_data, discarded_cell, discarded_grid, _fakeg_losses))
