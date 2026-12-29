"""Sign and primitive normalization conventions of ORCA real solid harmonics."""

from typing import Literal


ORCA_SPHERICAL_PHASE: Literal["orca"] = "orca"
# In 0, +1, -1, ... order ORCA reverses real harmonics with |m| = 3 or 4.
REVERSED_HARMONICS = slice(5, 9)
# Primitive normalization factors used in the pure d, f and g shell coefficients.
PURE_NORMALIZATION_POWERS = {2: (1, 1, 0), 3: (1, 1, 1), 4: (2, 1, 1)}

PHASE_CONVENTIONS = {ORCA_SPHERICAL_PHASE: (REVERSED_HARMONICS, PURE_NORMALIZATION_POWERS)}
