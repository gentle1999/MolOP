from molop.io.codecs._shared.export_diagnostics import (
    MOLECULE_CHECKS,
    ExportProfile,
    discarded_bonds,
    loss_flags,
)


@loss_flags
def discarded_state(result, frame):
    if getattr(frame, "charge", None) not in (None, 0):
        result.omitted.add("charge")
    if getattr(frame, "multiplicity", None) not in (None, 1):
        result.omitted.add("multiplicity")


MYFMT_PROFILE = ExportProfile((*MOLECULE_CHECKS, discarded_bonds, discarded_state))
