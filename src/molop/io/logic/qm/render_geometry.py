"""Canonical Cartesian and internal-coordinate output for molecular inputs."""

from collections.abc import Iterator, Sequence
from math import isfinite
from typing import Any

import numpy as np

from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_types import WriterPlan
from molop.io.logic.qm.input_geometry import (
    Dialect,
    InputGeometry,
    geometry_syntax,
)
from molop.structure.utils import pt
from molop.unit import atom_ureg
from molop.utils.functions import integer_index
from molop.utils.types import PintArrayNx3


_TOKEN = MolOPPattern(content_pattern=r"[\w@+().-]+\Z")


def integer(value: object, field: str, *, positive: bool = False) -> int:
    result = integer_index(value, message=f"{field} must be an integer")
    if positive and result < 1:
        raise ValueError(f"{field} must be positive")
    return result


def position_values(positions: PintArrayNx3, unit: str = "angstrom") -> np.ndarray:
    """Reproduce the original conversion through float64 Å at execution."""
    values = np.asarray(positions.m_as("angstrom"), dtype=float)
    if unit == "angstrom":
        return values
    return atom_ureg.Quantity(values, "angstrom").m_as(unit)


def _coordinate_row(point: np.ndarray, places: int) -> str:
    if not all(map(isfinite, point)):
        raise ValueError("Molecular coordinates must be finite")
    return " ".join(f"{v:.{places}f}" for v in point)


def cartesian_rows(atoms: Sequence[int], points: np.ndarray, places: int) -> Iterator[str]:
    """Format the sites in a worker without capturing RDKit's periodic table in its plan."""
    for atom, point in zip(atoms, points, strict=True):
        yield pt.GetElementSymbol(atom) + " " + _coordinate_row(point, places)


def render_geometry(
    frame: Any,
    dialect: Dialect,
    *,
    charge: int | None,
    multiplicity: int | None,
    coordinate_decimal_places: int,
    bohr: bool = False,
) -> str:
    return prepare_geometry(
        frame,
        dialect,
        charge=charge,
        multiplicity=multiplicity,
        coordinate_decimal_places=coordinate_decimal_places,
        bohr=bohr,
    ).render()


def prepare_geometry(
    frame: Any,
    dialect: Dialect,
    *,
    charge: int | None,
    multiplicity: int | None,
    coordinate_decimal_places: int,
    bohr: bool = False,
) -> WriterPlan[str]:
    places = integer(coordinate_decimal_places, "coordinate_decimal_places")
    if not 0 <= places <= 18:
        raise ValueError("coordinate_decimal_places must be between 0 and 18")
    q = integer(frame.charge if charge is None else charge, "charge")
    mult = integer(
        frame.multiplicity if multiplicity is None else multiplicity, "multiplicity", positive=True
    )
    syntax = geometry_syntax(dialect)
    source: InputGeometry | None = frame.input_geometry
    native = source
    if native is None or native.dialect != dialect:
        native = InputGeometry(dialect=dialect)
    explicit_state = charge is not None or multiplicity is not None or native.state is not None
    if native.read is not None:
        reference = syntax.render_reference(native.read, (q, mult) if explicit_state else None)
        return WriterPlan(lambda: reference)
    if not frame.atoms:
        raise MissingExportData("Molecular input requires coordinates", "coords")
    unit = syntax.output_unit(native, bohr)
    if frame.coords is not None and frame.coords.size:
        points = frame.coords
        if points.shape != (len(frame.atoms), 3):
            raise ValueError("Molecular coordinates must be a finite N by 3 array")

        def get_points() -> np.ndarray:
            return position_values(points, unit)

    elif source is not None and source.fragments:
        from molop.io.logic.qm.molecular_input import prepare_positions

        centers = (
            source.fragments[0].centers
            if len(source.fragments) == 1
            else [atom for part in source.fragments for atom in part.centers]
        )
        resolve = prepare_positions(
            centers, source, geometry_syntax(source.dialect), validate_rows=True
        )

        def get_points() -> np.ndarray:
            return resolve().m_as(unit)

    else:
        raise MissingExportData("Molecular input requires coordinates", "coords")
    fragments = native.fragments
    if not fragments:
        atoms = frame.atoms
        directives = syntax.trailing_directives(native)

        def render_cartesian() -> str:
            lines = [f"{q} {mult}"]
            lines.extend(cartesian_rows(atoms, get_points(), places))
            lines.extend(directives)
            return "\n".join(lines)

        return WriterPlan(render_cartesian)

    grouped = len(fragments) > 1 or fragments[0].state is not None
    if (
        grouped
        and all(p.state is not None for p in fragments)
        and sum(p.state[0] for p in fragments if p.state) != q
    ):
        raise ValueError("Total charge disagrees with molecular fragments")
    explicit = explicit_state or not (syntax.implicit_fragment_state and grouped)
    row = 0
    preserve = not native._use_edited_positions and (
        bool(native.variables)
        or any(len(c.coordinates) not in {0, 3} for p in native.fragments for c in p.centers)
    )
    if preserve and unit != native.unit and native.requires_native_geometry:
        raise ValueError("Cannot rescale a mixed or internal geometry with special centers")
    preserve = preserve and unit == native.unit
    for part in fragments:
        for center in part.centers:
            if not _TOKEN.match(center.label):
                raise ValueError("Invalid atom label")
            if center.real:
                if row >= len(frame.atoms) or frame.atoms[row] != center.atomic_number:
                    raise ValueError("Common and native atom order disagree")
                row += 1
                if not preserve:
                    continue
            if not all(_TOKEN.match(x) for x in center.coordinates):
                raise ValueError("Invalid coordinate token")
            if not center.real and unit != native.unit:
                raise ValueError("Cannot rescale a ghost or dummy center")
    if row != len(frame.atoms):
        raise ValueError("Incomplete native molecule")
    if preserve and native.variables:
        for key, value in native.variables.items():
            if not key.isidentifier() or not np.isfinite(value):
                raise ValueError("Invalid coordinate variable")
    trailing = syntax.trailing_directives(native)

    def render_native() -> str:
        lines = [f"{q} {mult}"] if explicit else []
        positions = None if preserve else iter(get_points())
        for part in fragments:
            if grouped and lines:
                lines.append("--")
            if part.state:
                lines.append(f"{part.state[0]} {part.state[1]}")
            for center in part.centers:
                if center.real and positions is not None:
                    values = _coordinate_row(next(positions), places)
                    lines.append(f"{center.label} {values}")
                else:
                    lines.append(" ".join((center.label, *center.coordinates)))
        if preserve and native.variables:
            lines.append("")
            lines.extend(f"{key} = {value:.15g}" for key, value in native.variables.items())
        lines.extend(trailing)
        return "\n".join(lines)

    return WriterPlan(render_native)
