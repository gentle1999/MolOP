"""Geometry, Cartesian derivatives and reported optimization decisions."""

from __future__ import annotations

from math import isfinite
from typing import Any

import numpy as np

from molop.io.base_models.DataClasses import GeometryOptimizationStatus
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import ParseError
from molop.io.logic.qchem.output._shared import NUMBER, number
from molop.io.logic.qchem.output.frame_parsers._sections import QChemSections
from molop.io.logic.qchem.output.locators import OPT_COORDS, ORIENTATION
from molop.io.logic.qm.numeric import blocked_matrix, matrix_rows
from molop.structure.utils import ATOMIC_NUMBERS
from molop.unit import atom_ureg


_METRIC = MolOPPattern(
    content_pattern=(
        rf"(?i)^[ \t]*(?P<label>Gradient|Displacement|Energy change)[ \t]+(?P<value>{NUMBER}|\*+)"
        rf"[ \t]+(?P<limit>{NUMBER})[ \t]+(?P<decision>YES|NO|true|false)\b"
    ),
    content_repeat=0,
)
_METRICS = {
    "gradient": "max_force",
    "displacement": "max_displacement",
    "energy change": "energy_change",
}


def geometry(text: str, *, evidence: bool) -> tuple[dict[str, Any], str]:
    marker = ORIENTATION.search(text)
    standard = marker is not None
    if marker is not None:
        # The first LIBOPT3 frame includes the input geometry and the evaluated one.
        setup = text.find("STARTING GEOMETRY OPTIMIZER USING LIBOPT3", marker.end())
        if setup >= 0:
            marker = ORIENTATION.search(text, setup) or marker
    else:
        marker = OPT_COORDS.search(text)
    if marker is None:
        raise ParseError("Missing Q-Chem Standard Nuclear Orientation")
    cursor = marker.end()
    atoms: list[int] = []
    points = []
    while cursor < len(text):
        end = text.find("\n", cursor)
        if end < 0:
            end = len(text)
        line = text[cursor:end].strip()
        cursor = end + 1
        row = line.split()
        if not standard and atoms and line.startswith("Point Group:"):
            break
        if not row or line.startswith("---"):
            # A blank inside Standard Nuclear Orientation can precede another
            # atom. The closing rule distinguishes it from a truncated table.
            if atoms and (not standard or line.startswith("---")):
                break
            continue
        if not atoms and row[0].lower() in {"i", "atom"}:
            continue
        if len(row) != 5 or row[0] != str(len(atoms) + 1):
            raise ParseError("Invalid Q-Chem coordinate table or atom order")
        atom = ATOMIC_NUMBERS.get(row[1].capitalize())
        if not atom:
            raise ParseError(f"Unknown Q-Chem atom {row[1]!r}")
        atoms.append(atom)
        try:
            points.append([number(value) for value in row[2:]])
        except ValueError as exc:
            raise ParseError("Invalid Q-Chem coordinates") from exc
    else:
        raise ParseError("Incomplete Q-Chem coordinate table")
    if not np.isfinite(points).all():
        raise ParseError("Non-finite Q-Chem coordinates")
    unit = atom_ureg.angstrom if marker.group("units").lower().startswith("ang") else atom_ureg.bohr
    fields: dict[str, Any] = {"atoms": atoms, "coords": (np.asarray(points) * unit).to("angstrom")}
    if evidence:
        fields["coordinate_source"] = "observed"
        fields["coordinate_provenance"] = marker.group().strip()
    # For the optimizer-only table the SCF and gradient precede the coordinates.
    return fields, text[marker.end() :] if standard else text


def derivatives(sections: QChemSections, n: int, *, evidence: bool) -> dict[str, Any]:
    fields: dict[str, Any] = {}
    gradient = None
    label = ""
    for lines in sections.tables("derivative"):
        line = lines[0]
        if line.startswith("--"):
            # The solvent-corrected total is atom-major. A truncated total
            # must not fall back to the earlier gas-phase contribution.
            gradient = matrix_rows(lines, 4, n, 3)
            label = line
        elif line.lower().startswith(("hessian", "final hessian")):
            hessian = blocked_matrix(lines, 1, 3 * n, 3 * n)
            if hessian is not None and np.allclose(hessian, hessian.T, rtol=0, atol=1e-6):
                fields.update(
                    hessian=hessian * atom_ureg.hartree / atom_ureg.bohr**2,
                    hessian_axis_order=("atom_cartesian", "atom_cartesian"),
                    hessian_atom_order="source",
                    hessian_orientation="source",
                )
        else:
            components = blocked_matrix(lines, 1, 3, n)
            gradient = components.T if components is not None else None
            label = line
    if gradient is not None:
        fields.update(
            forces=-gradient * atom_ureg.hartree / atom_ureg.bohr,
            forces_axis_order=("atom", "cartesian"),
            forces_atom_order="source",
            forces_orientation="source",
        )
        if evidence:
            fields.update(
                force_source_field=label, force_transformation="Negated Cartesian gradient"
            )
    return fields


def optimization(sections: QChemSections) -> GeometryOptimizationStatus | None:
    metrics: dict[str, Any] = {}
    decisions, labels = {}, {}
    for match in sections.matches("metric", _METRIC):
        label = match.group("label")
        key = _METRICS[label.lower()]
        unit = GeometryOptimizationStatus.default_units[key]
        labels[key] = label
        decisions[key] = match.group("decision").lower() in {"yes", "true"}
        if isfinite(limit := number(match.group("limit"))):
            metrics[key + "_threshold"] = atom_ureg.Quantity(limit, unit)
        if "*" not in match.group("value") and isfinite(value := number(match.group("value"))):
            metrics[key] = atom_ureg.Quantity(value, unit)
    if decisions_at := sections.spans.get("decision"):
        start, end = decisions_at[-1]
        metrics["geometry_optimized"] = "OPTIMIZATION CONVERGED" in sections.text[start:end].upper()
    if not metrics:
        return None
    return GeometryOptimizationStatus(source_labels=labels, source_converged=decisions, **metrics)
