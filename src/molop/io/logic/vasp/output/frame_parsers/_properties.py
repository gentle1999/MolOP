"""Ionic totals, stress and convergence printed around a VASP force table."""

from __future__ import annotations

from typing import Any

import numpy as np

from molop.io.base_models.DataClasses import GeometryOptimizationStatus
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.qm.derivatives import finite_number
from molop.io.logic.vasp.common import validate_vasp_unit, vasp_energies
from molop.io.logic.vasp.output._shared import row_values
from molop.unit import atom_ureg


_ENERGY = MolOPPattern(
    content_pattern=r"(?i)^[ \t]*(?:free[ \t]+energy[ \t]+TOTEN[ \t]*=[ \t]*(?P<free>\S+)"
    r"|energy[ \t]+without[ \t]+entropy[ \t]*=?[ \t]*(?P<without>\S+))"
    r"|(?<!\w)energy[ \t]*\([ \t]*sigma[ \t]*->[ \t]*0[ \t]*\)[ \t]*=[ \t]*(?P<zero>\S+)",
    content_repeat=0,
)
_FERMI = MolOPPattern(
    content_pattern=r"(?i)^[ \t]*E-fermi[ \t]*:[ \t]*(?P<value>\S+)", content_repeat=0
)
_STRESS = MolOPPattern(
    content_pattern=r"^[ \t]*in[ \t]+kB[ \t]+(?P<values>[^\n]+)", content_repeat=0
)
_OPTIMIZED = MolOPPattern(content_pattern=r"(?i)reached required accuracy\b")
_UNIT = MolOPPattern(
    content_pattern=r"(?i)[ \t]+(?P<unit>\([^\r\n)]*\)|\[[^\r\n\]]*\]|"
    r"[\[(]\S*|[a-z][a-zÅ./-]*[)\]]?)(?=\s|$)"
)


def _energy_value(text: str, token: str, end: int) -> float:
    # An energy can be followed by a unit, the next named column or EOL.
    # In particular, XC(G=0) on an E-fermi line is a separate column.
    if (match := _UNIT.match(text, end)) and match["unit"].lower() != "energy":
        validate_vasp_unit("energy", match["unit"])
    return finite_number(token)


def ionic_energies(text: str, offset: int, *, evidence: bool) -> dict[str, Any]:
    # Electronic iterations before the force table also print a TOTEN.
    free = without = zero = None
    while match := _ENERGY.search(text, offset):
        offset = match.end()
        if match["free"] is not None:
            free = _energy_value(text, match["free"], offset)
            without = zero = None
        elif match["without"] is not None:
            without = _energy_value(text, match["without"], offset)
        else:
            zero = _energy_value(text, match["zero"], offset)
    return vasp_energies(free=free, without_entropy=without, sigma_zero=zero, evidence=evidence)


def response(text: str, *, isif: int | None) -> dict[str, Any]:
    fields: dict[str, Any] = {}
    for item in _FERMI.find_iter(text) or ():
        fields["fermi_energy"] = _energy_value(text, item["value"], item.end()) * atom_ureg.eV
    # ISIF=1 computes just the trace. Other stress components are unreliable.
    if isif not in (0, 1):
        for item in _STRESS.find_iter(text) or ():
            xx, yy, zz, xy, yz, zx = row_values(item["values"], count=6, label="stress")
            fields["stress"] = (
                np.asarray([[xx, xy, zx], [xy, yy, yz], [zx, yz, zz]]) * atom_ureg.kbar
            )
    return fields


def optimization(text: str, forces: Any, ediffg: float | None) -> GeometryOptimizationStatus:
    # Force norms alone cannot establish convergence, e.g. during cell
    # relaxation or with selective dynamics constraints.
    fields: dict[str, Any] = {"geometry_optimized": True if _OPTIMIZED.search(text) else None}
    if ediffg and ediffg < 0:
        fields["max_force_threshold"] = -ediffg * atom_ureg.eV / atom_ureg.angstrom
    elif ediffg and ediffg > 0:
        fields["energy_change_threshold"] = ediffg * atom_ureg.eV
    if forces is not None:
        # Squaring the components first can overflow or underflow even
        # when the norm and all three components are representable.
        with np.errstate(over="ignore"):
            maximum = np.hypot.reduce(forces.magnitude, axis=1).max()
        if not np.isfinite(maximum):
            raise ValueError("Non-finite VASP maximum force")
        fields["max_force"] = maximum * forces.units
    return GeometryOptimizationStatus(convergence_multiplier=1.0, **fields)
