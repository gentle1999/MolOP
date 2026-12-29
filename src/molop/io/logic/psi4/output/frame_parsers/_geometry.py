"""Psi4 evaluates energies at the SCF geometry, before OptKing takes a step."""

from __future__ import annotations

from math import isfinite
from typing import Any

import numpy as np

from molop.io.base_models.DataClasses import GeometryOptimizationStatus
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import ParseError
from molop.io.logic.psi4.output._shared import LINE
from molop.io.logic.psi4.output.locators import geometry_table
from molop.io.logic.qm.numeric import (
    NUMBER,
    blocked_matrix,
    integer_token,
    matrix_rows,
    number,
    parse_rotational_constant,
)
from molop.io.logic.qm.sections import QMSections
from molop.structure.utils import ATOMIC_NUMBERS
from molop.unit import atom_ureg


_COUNT = MolOPPattern(content_pattern=r"Number of atoms:[ \t]*(?P<n>\S*)")
_CONSTANT = rf"(?:{NUMBER}|\*+)"
_ROTATION = MolOPPattern(
    content_pattern=rf"Rotational constants: +A *= *(?P<a>{_CONSTANT}) +B *= *(?P<b>{_CONSTANT})"
    rf" +C *= *(?P<c>{_CONSTANT}) +\[MHz\]"
)
_DIMENSION = MolOPPattern(content_pattern=r"Irrep: +1 +Size: +(?P<r>\d+) +x +(?P<c>\d+)[ \t]*$")


def geometry(text: str, *, structure_only: bool, evidence: bool) -> dict[str, Any]:
    if not (table := geometry_table(text)):
        raise ParseError("Missing or incomplete Psi4 geometry table")
    marker, header, stop = table
    rows = text[header.end() : stop.start()].splitlines()
    count = _COUNT.search(text, stop.end())
    if not rows or (count and integer_token(count["n"], "Psi4 atom count") != len(rows)):
        raise ParseError("Inconsistent Psi4 geometry atom count")
    atoms: list[int] = []
    points = []
    masses = []
    width = 5 if header["mass"] else 4
    for line in rows:
        row = line.split()
        if len(row) != width:
            raise ParseError("Invalid Psi4 geometry row")
        # A counterpoise calculation includes basis-only ghost centers.
        if row[0].endswith("(Gh)"):
            continue
        atom = ATOMIC_NUMBERS.get(row[0].capitalize())
        if not atom:
            raise ParseError(f"Unknown Psi4 atom {row[0]!r}")
        atoms.append(atom)
        try:
            points.append([number(value) for value in row[1:4]])
            if header["mass"]:
                masses.append(number(row[4]))
        except ValueError as exc:
            raise ParseError("Invalid Psi4 coordinate or mass") from exc
    if not atoms or not np.isfinite(points).all() or not np.isfinite(masses).all():
        raise ParseError("Missing or non-finite Psi4 geometry")
    if any(mass <= 0 for mass in masses):
        raise ParseError("Expected positive Psi4 atomic masses")
    unit = atom_ureg.bohr if marker["unit"].startswith("Bohr") else atom_ureg.angstrom
    fields: dict[str, Any] = {"atoms": atoms, "coords": (np.asarray(points) * unit).to("angstrom")}
    if evidence:
        fields.update(coordinate_source="observed", coordinate_provenance=marker.group())
    if not structure_only:
        if masses:
            fields.update(
                atomic_masses=np.asarray(masses) * atom_ureg.amu,
                atomic_masses_source="Psi4 Geometry Mass",
            )
        if rotation := _ROTATION.search(text, stop.end()):
            constants = [parse_rotational_constant(rotation[key]) for key in "abc"]
            if all(
                isfinite(v) or rotation[key].startswith("*")
                for key, v in zip("abc", constants, strict=True)
            ):
                fields["rotation_constants"] = np.asarray(constants) * atom_ureg.megahertz
    return fields


def _matrix(lines: list[str], rows: int, columns: int) -> np.ndarray | None:
    if not lines or not (dimensions := _DIMENSION.match(lines[0])):
        return None
    if int(dimensions["r"]) != rows or int(dimensions["c"]) != columns:
        return None
    return blocked_matrix(lines, 1, rows, columns)


def square_matrix(lines: list[str], size: int) -> np.ndarray | None:
    result = _matrix(lines, size, size)
    if result is not None and np.allclose(result, result.T, rtol=0, atol=1e-6):
        return result
    return None


def _gradient(lines: list[str], n: int) -> np.ndarray | None:
    if not lines:
        return None
    if lines[0].startswith("Gradient written."):
        # Legacy FINDIF follows the symmetry-adapted forces with the
        # Cartesian gradient as a numbered matrix.
        return _matrix([line for line in lines if line][2:], n, 3)
    if (
        len(lines) < 3 + n
        or lines[0] != "-Total Gradient:"
        or lines[1].split() != ["Atom", "X", "Y", "Z"]
    ):
        return None
    # Ghost centers counted in the derivative matrix must not be silently
    # reassigned to the remaining real atoms.
    extra = lines[3 + n].split() if len(lines) > 3 + n else []
    return None if extra and extra[0].isdecimal() else matrix_rows(lines, 3, n, 3)


def derivatives(sections: QMSections, n: int, *, evidence: bool) -> dict[str, Any]:
    fields: dict[str, Any] = {}
    lines = sections.last_table("gradient")
    if (gradient := _gradient(lines, n)) is not None:
        fields.update(
            forces=-gradient * atom_ureg.hartree / atom_ureg.bohr,
            forces_axis_order=("atom", "cartesian"),
            forces_atom_order="source",
            forces_orientation="source",
        )
        if evidence:
            fields.update(
                force_source_field=lines[0], force_transformation="Negated Cartesian gradient"
            )
    lines = [line for line in sections.last_table("hessian") if line]
    if (hessian := square_matrix(lines[1:], 3 * n)) is not None:
        fields.update(
            hessian=hessian * atom_ureg.hartree / atom_ureg.bohr**2,
            hessian_axis_order=("atom_cartesian", "atom_cartesian"),
            hessian_atom_order="source",
            hessian_orientation="source",
        )
    return fields


_METRICS = {
    "energy_change": "Delta E",
    "max_force": "MAX Force",
    "rms_force": "RMS Force",
    "max_displacement": "MAX Disp",
    "rms_displacement": "RMS Disp",
}
_CRITERIA = MolOPPattern(content_pattern=LINE + r"Convergence Criteria(?P<limits>[^\n]+)")
_STEP = MolOPPattern(
    content_pattern=LINE + rf"\d+[ \t]+(?:\d+[ \t]+)?{NUMBER}[ \t]+(?P<values>[^\n]+)"
)
_CELL = MolOPPattern(
    content_pattern=rf"(?P<value>{NUMBER})[ \t]*(?P<flag>[*o]?)|(?P<inactive>o)", content_repeat=0
)


def optimization(sections: QMSections) -> GeometryOptimizationStatus | None:
    fields: dict[str, Any] = {}
    text = sections.last_block("convergence")
    if (criteria := _CRITERIA.search(text)) and (row := _STEP.search(text, criteria.end())):
        limits = _CELL.find_matches(criteria["limits"])
        values = _CELL.find_matches(row["values"])
        if len(limits) == len(values) == len(_METRICS) and all(cell["value"] for cell in values):
            flags: dict[str, bool | None] = {}
            for key, limit, value in zip(_METRICS, limits, values, strict=True):
                if isfinite(metric := number(value["value"])):
                    fields[key] = metric
                if limit["value"] and isfinite(threshold := number(limit["value"])):
                    fields[key + "_threshold"] = threshold
                flags[key] = None if value["flag"] == "o" else value["flag"] == "*"
            fields.update(source_labels=_METRICS, source_converged=flags)
    decision = sections.last_block("decision")
    if decision:
        fields["geometry_optimized"] = (
            "Optimization is complete" in decision or "Final optimized geometry" in decision
        )
    return GeometryOptimizationStatus(**fields) if fields else None
