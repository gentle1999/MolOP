"""Shared electronic-state prefix for XYZ comments."""

from molop.io.base_models.SearchPattern import MolOPPattern


CHARGE_MULTIPLICITY = MolOPPattern(
    content_pattern=r"(?i)^\s*(?:comment\s+)*charge\s+(?P<charge>[+-]?\d+)"
    r"\s+multiplicity\s+(?P<multiplicity>[+-]?\d+)(?!\S)",
    description="Charge and multiplicity at the start of an XYZ comment.",
)

STATE_PREFIX = MolOPPattern(
    content_pattern=r"(?i)^\s*(?:comment\s+)*charge\s+(?:\S+\s+)?multiplicity(?!\S)",
    description="An attempted charge/multiplicity declaration, including malformed values.",
)
