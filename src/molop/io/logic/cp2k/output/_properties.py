"""Printed CP2K optimization criteria and cell stress."""

from __future__ import annotations

from typing import Any

import numpy as np
from pint.facets.plain import PlainQuantity

from molop.io.base_models.DataClasses import GeometryOptimizationStatus
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import ParseError
from molop.io.logic.qm.derivatives import finite_number
from molop.unit import atom_ureg


_STRESS = MolOPPattern(
    content_pattern=r"(?i)^[ \t]*STRESS\|[ \t]+(?:analytical|numerical|total) +stress +tensor"
    r"[ \t]+\[(?P<unit>[^\]\n]+)\][ \t]*$",
    content_repeat=0,
)
_STRESS_UNITS = {
    "gpa": "GPa",
    "mpa": "MPa",
    "kbar": "kbar",
    "bar": "bar",
    "pa": "Pa",
    "au": "hartree/bohr**3",
    "hartree/bohr^3": "hartree/bohr**3",
}
_CHECK = MolOPPattern(
    content_pattern=r"^[ \t]*(?:OPT\|[ \t]*)?(?P<label>Real energy change|Max\. step size|RMS step size|"
    r"Max\. gradient|RMS gradient|Conv\. limit for (?:step size|RMS step|gradients|RMS grad\.))"
    r"[ \t]*=[ \t]*(?P<value>\S+)[ \t]*$",
    content_repeat=0,
)
_METRICS = {
    "Real energy change": "energy_change",
    "Max. step size": "max_displacement",
    "RMS step size": "rms_displacement",
    "Max. gradient": "max_force",
    "RMS gradient": "rms_force",
    "Conv. limit for step size": "max_displacement_threshold",
    "Conv. limit for RMS step": "rms_displacement_threshold",
    "Conv. limit for gradients": "max_force_threshold",
    "Conv. limit for RMS grad.": "rms_force_threshold",
}


def stress(text: str) -> PlainQuantity | None:
    """Stop after the Cartesian rows, before the eigenvector table."""
    matches = _STRESS.find_matches(text)
    if not matches:
        return None
    header = matches[-1]
    unit = _STRESS_UNITS.get(header["unit"].strip().lower().replace(".", ""))
    if unit is None:
        raise ParseError(f"Unsupported CP2K stress unit {header['unit']!r}")
    lines = text[header.end() :].lstrip().split("\n", 4)
    if len(lines) < 4 or lines[0].split() != ["STRESS|", "x", "y", "z"]:
        raise ParseError("Incomplete CP2K stress tensor")
    rows = []
    for axis, line in zip("xyz", lines[1:4], strict=True):
        row = line.split()
        if len(row) != 5 or row[:2] != ["STRESS|", axis]:
            raise ParseError(f"Invalid CP2K stress row for {axis}")
        rows.append([finite_number(v) for v in row[2:]])
    tensor = atom_ureg.Quantity(np.asarray(rows), unit).to("kbar")
    if not np.isfinite(tensor.magnitude).all():
        raise ParseError("Non-finite CP2K stress tensor")
    return tensor


def optimization(text: str, *, evidence: bool) -> GeometryOptimizationStatus | None:
    completed = "OPTIMIZATION COMPLETED" in text
    stopped = "MAXIMUM NUMBER OF OPTIMIZATION STEPS REACHED" in text
    if not completed and not stopped and "Convergence check" not in text:
        return None
    fields: dict[str, Any] = {}
    labels = {}
    for row in _CHECK.find_iter(text) or ():
        key = _METRICS[row["label"]]
        value = finite_number(row["value"])
        if key != "energy_change" and value < 0:
            raise ParseError(f"Negative CP2K {row['label']}")
        fields[key] = atom_ureg.Quantity(value, GeometryOptimizationStatus.default_units[key])
        if evidence and not key.endswith("_threshold"):
            labels[key] = row["label"]
    return GeometryOptimizationStatus(
        geometry_optimized=True if completed else False if stopped else None,
        convergence_multiplier=1.0,
        source_labels=labels or None,
        **fields,
    )
