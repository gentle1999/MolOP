"""Loss diagnostics for ORCA input export."""

from molop.io.logic.qm._input_diagnostics import molecular_input_profile


ORCAINP_PROFILE = molecular_input_profile(
    variant_hint="Use B3LYP/G for the Gaussian variant in ORCA."
)
