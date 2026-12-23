"""Canonical Cartesian and internal-coordinate output for molecular inputs."""

from typing import Any

import numpy as np

from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import MissingExportData
from molop.io.logic.qm.input_geometry import Dialect, InputCenter, InputFragment, InputGeometry
from molop.structure.utils import atomic_number, pt
from molop.utils.functions import integer_index


_TOKEN = MolOPPattern(content_pattern=r"[\w@+().-]+\Z")
_DIRECTIVE = MolOPPattern(content_pattern=r"(?i)(?:no_?(?:com|reorient)|symmetry +\w+)\Z")


def integer(value: object, field: str, *, positive: bool = False) -> int:
    result = integer_index(value, message=f"{field} must be an integer")
    if positive and result < 1:
        raise ValueError(f"{field} must be positive")
    return result


def render_geometry(
    frame: Any,
    dialect: Dialect,
    *,
    charge: int | None,
    multiplicity: int | None,
    coordinate_decimal_places: int,
    bohr: bool = False,
) -> str:
    places = integer(coordinate_decimal_places, "coordinate_decimal_places")
    if not 0 <= places <= 18:
        raise ValueError("coordinate_decimal_places must be between 0 and 18")
    q = integer(frame.charge if charge is None else charge, "charge")
    mult = integer(
        frame.multiplicity if multiplicity is None else multiplicity, "multiplicity", positive=True
    )
    psi = dialect == "psi4inp"
    native: InputGeometry | None = frame.input_geometry
    if native is None or native.dialect != dialect:
        native = InputGeometry(dialect=dialect)
    if native.read is not None:
        if any(c in native.read for c in ("\n", "\r", "$")):
            raise ValueError("Invalid Q-Chem READ path")
        override = charge is not None or multiplicity is not None or native.state is not None
        return (f"{q} {mult}\n" if override else "") + ("READ " + native.read).rstrip()
    if not frame.atoms:
        raise MissingExportData("Molecular input requires coordinates", "coords")
    unit = native.unit if psi else "bohr" if bohr else "angstrom"
    points = frame.coords.m_as(unit)
    if points.shape != (len(frame.atoms), 3) or not np.isfinite(points).all():
        raise ValueError("Molecular coordinates must be a finite N by 3 array")
    fragments = native.fragments or [
        InputFragment(
            centers=[
                InputCenter(label=pt.GetElementSymbol(atomic_number(n)), atomic_number=n)
                for n in frame.atoms
            ]
        )
    ]
    grouped = len(fragments) > 1 or fragments[0].state is not None
    if (
        grouped
        and all(p.state is not None for p in fragments)
        and sum(p.state[0] for p in fragments if p.state) != q
    ):
        raise ValueError("Total charge disagrees with molecular fragments")
    # A Psithon complex need not have an overall spin line. Keep that omission
    # unless the caller explicitly changes the charge or multiplicity.
    explicit = not (
        psi and grouped and native.state is None and charge is None and multiplicity is None
    )
    lines = [f"{q} {mult}"] if explicit else []
    row = 0
    preserve = bool(native.variables) or any(
        len(c.coordinates) not in {0, 3} for p in native.fragments for c in p.centers
    )
    if preserve and unit != native.unit and native.requires_native_geometry:
        raise ValueError("Cannot rescale a mixed or internal geometry with special centers")
    preserve = preserve and unit == native.unit
    for part in fragments:
        if grouped and lines:
            lines.append("--")
        if part.state:
            lines.append(f"{part.state[0]} {part.state[1]}")
        for center in part.centers:
            if not _TOKEN.match(center.label):
                raise ValueError("Invalid atom label")
            if center.real:
                if row >= len(frame.atoms) or frame.atoms[row] != center.atomic_number:
                    raise ValueError("Common and native atom order disagree")
                point = points[row]
                row += 1
                if not preserve:
                    lines.append(center.label + " " + " ".join(f"{v:.{places}f}" for v in point))
                    continue
            if not all(_TOKEN.match(x) for x in center.coordinates):
                raise ValueError("Invalid coordinate token")
            if not center.real and unit != native.unit:
                raise ValueError("Cannot rescale a ghost or dummy center")
            lines.append(" ".join((center.label, *center.coordinates)))
    if row != len(frame.atoms):
        raise ValueError("Incomplete native molecule")
    if preserve and native.variables:
        lines.append("")
        for key, value in native.variables.items():
            if not key.isidentifier() or not np.isfinite(value):
                raise ValueError("Invalid coordinate variable")
            lines.append(f"{key} = {value:.15g}")
    if psi:
        if unit == "bohr":
            lines.append("units bohr")
        if not all(_DIRECTIVE.match(d) for d in native.directives):
            raise ValueError("Invalid molecule directive")
        lines.extend(native.directives)
    return "\n".join(lines)
