"""Information omitted by standalone VASP control files and calculation directories."""

from __future__ import annotations

from molop.io.codecs._shared.export_diagnostics import (
    MOLECULE_CHECKS,
    ExportAnalysis,
    ExportProfile,
    StoredFields,
    discarded_bonds,
    has_items,
    loss_flags,
)
from molop.io.logic.vasp.structure._diagnostics import POSCAR_PROFILE, has_chemistry


@loss_flags
def _discarded_geometry(result: ExportAnalysis, frame: StoredFields) -> None:
    """Neither control file stores the structure of the calculation."""
    molecular_data = has_items(getattr(frame, "atoms", None)) or has_items(
        getattr(frame, "atom_symbols", None)
    )
    if molecular_data:
        result.omitted.add("atoms")
    for name in ("coords", "standard_coords", "task_requests"):
        if has_items(getattr(frame, name, None)):
            molecular_data = True
            result.omitted.add(name)
    if has_chemistry(getattr(frame, "model_chemistry", None)):
        molecular_data = True
        result.omitted.add("model_chemistry")
    # Standalone controls inherit neutral singlet defaults. Calculation
    # records can carry real electronic state even without atomic positions.
    for name, default in (("charge", 0), ("multiplicity", 1)):
        value = getattr(frame, name, None)
        if value is not None and (molecular_data or value != default):
            result.omitted.add(name)


INCAR_PROFILE = KPOINTS_PROFILE = ExportProfile(
    (*MOLECULE_CHECKS, discarded_bonds, _discarded_geometry)
)


VASPINP_PROFILE = POSCAR_PROFILE
