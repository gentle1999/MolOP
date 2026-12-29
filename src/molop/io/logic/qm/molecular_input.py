"""Decode molecular coordinates, fragments and symbolic internal coordinates."""

from __future__ import annotations

from collections.abc import Callable, Iterator
from math import isfinite
from typing import Any

import numpy as np

from molop.io.base_models.data_classes.coordinates import AtomInInternalCoords, InternalCoords
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import ParseError
from molop.io.logic.qm.input_geometry import (
    ChargeSpin,
    Dialect,
    GeometrySyntax,
    InputCenter,
    InputFragment,
    InputGeometry,
    geometry_syntax,
)
from molop.io.logic.qm.numeric import NUMBER, number
from molop.structure.utils import ATOMIC_NUMBERS
from molop.unit import atom_ureg


_STATE = MolOPPattern(
    content_pattern=r"(?P<charge>[-+]?[0-9]+)(?:[ \t]*,[ \t]*|[ \t]+)(?P<mult>\+?[0-9]+)\Z"
)
_PARAMETER = MolOPPattern(
    content_pattern=rf"(?P<key>[A-Za-z]\w*)\s*(?:=|\s)\s*(?P<value>{NUMBER})\Z"
)
_LABEL = MolOPPattern(
    content_pattern=r"(?P<symbol>[a-zA-Z]{1,2})(?:\d+|_\w+)?(?:@\d+(?:\.\d*)?)?\Z"
)
_SCALAR = MolOPPattern(content_pattern=rf"{NUMBER}\Z")


def charge_spin(line: str) -> ChargeSpin | None:
    if state := _STATE.match(line):
        spin = int(state["mult"])
        if spin < 1:
            raise ParseError("Multiplicity must be positive")
        return int(state["charge"]), spin
    return None


def center_number(label: str) -> tuple[int, bool]:
    ghost = label.startswith("@") or (label.lower().startswith("gh(") and label.endswith(")"))
    name = label.removeprefix("@") if label.startswith("@") else label[3:-1] if ghost else label
    if name.isdecimal() and 0 < int(name) <= 118:
        return int(name), ghost
    if match := _LABEL.match(name):
        symbol = match["symbol"].capitalize()
        if symbol == "X":
            return 0, False
        if symbol in ATOMIC_NUMBERS:
            return ATOMIC_NUMBERS[symbol], ghost
    raise ParseError(f"Unknown molecular center {label!r}")


def read_geometry(body: str, dialect: Dialect, *, bohr: bool = False) -> InputGeometry:
    """Keep references unresolved, including references to external files."""
    geometry = InputGeometry(dialect=dialect, unit="bohr" if bohr else "angstrom")
    part = InputFragment()
    syntax = geometry_syntax(dialect)
    ambiguous: set[str] = set()
    for raw in body.splitlines():
        line = raw.partition("#")[0].partition("!")[0].strip()
        if not line:
            continue
        if geometry.read is not None:
            raise ParseError(f"Unexpected records after {syntax.reference_label}")
        if line == "--":
            if part.centers:
                geometry.fragments.append(part)
            elif not geometry.fragments and not geometry.state and part.state:
                geometry.state = part.state
            else:
                raise ParseError("Empty molecular fragment")
            part = InputFragment()
            continue
        if state := charge_spin(line):
            if part.centers:
                raise ParseError("Charge and multiplicity must precede molecular coordinates")
            if part.state is not None:
                raise ParseError("Duplicate molecular charge and multiplicity")
            part.state = state
            continue
        if syntax.directive(geometry, part, line):
            continue
        if parameter := _PARAMETER.match(line):
            key = syntax.parameter_name(parameter["key"])
            value = number(parameter["value"])
            if not isfinite(value) or key in geometry.variables:
                raise ParseError(f"Invalid or duplicate coordinate parameter {key!r}")
            if "=" not in line and (label_match := _LABEL.match(key)):
                symbol = label_match["symbol"].capitalize()
                if symbol == "X" or symbol in ATOMIC_NUMBERS:
                    # A truncated Cartesian record, e.g. "H 0", also matches
                    # the variable grammar. Require evidence it is a parameter.
                    ambiguous.add(key)
            geometry.variables[key] = value
            continue
        label, *tokens = line.replace(",", " ").split()
        atomic_number, ghost = center_number(label)
        if len(tokens) not in (0, 2, 3, 4, 6):
            raise ParseError(f"Invalid coordinate row {line!r}")
        part.centers.append(
            InputCenter(
                label=label, atomic_number=atomic_number, is_ghost=ghost, coordinates=tuple(tokens)
            )
        )
    if geometry.read is not None:
        return geometry
    if not part.centers:
        raise ParseError("Missing molecular coordinates")
    geometry.fragments.append(part)
    if ambiguous:
        for fragment in geometry.fragments:
            for center in fragment.centers:
                for token in center.coordinates:
                    name = token.lstrip("+-")
                    ambiguous.discard(syntax.parameter_name(name))
        if ambiguous:
            raise ParseError(f"Incomplete coordinate row for {sorted(ambiguous)[0]!r}")
    if len(geometry.fragments) == 1 and not geometry.state:
        geometry.state, part.state = part.state, None
    if (
        geometry.state
        and all(p.state for p in geometry.fragments)
        and sum(p.state[0] for p in geometry.fragments if p.state) != geometry.state[0]
    ):
        raise ParseError("Total charge disagrees with molecular fragments")
    syntax.validate_inline(geometry)
    return geometry


def _scalar(token: str, geometry: InputGeometry, syntax: GeometrySyntax) -> float:
    if _SCALAR.match(token):
        result = number(token)
    else:
        key = syntax.parameter_name(token[1:] if token.startswith(("-", "+")) else token)
        value = syntax.builtin_value(key)
        if value is None:
            if key not in geometry.variables:
                raise ParseError(f"Unresolved molecular coordinate {token!r}")
            value = geometry.variables[key]
        result = -value if token.startswith("-") else value
    if not isfinite(result):
        raise ParseError("Non-finite molecular coordinate")
    return result


def prepare_positions(
    centers: list[InputCenter],
    geometry: InputGeometry,
    syntax: GeometrySyntax,
    *,
    validate_rows: bool = False,
) -> Callable[[], Any]:
    """Validate native rows without retaining a second table of coordinates."""
    unit = atom_ureg.Unit(geometry.unit)
    widths = {len(c.coordinates) for c in centers}
    if widths == {3}:
        if validate_rows:
            for center in centers:
                for token in center.coordinates:
                    _scalar(token, geometry, syntax)

        def cartesian() -> Any:
            rows = np.empty((sum(center.real for center in centers), 3))
            index = 0
            for center in centers:
                xyz = tuple(_scalar(x, geometry, syntax) for x in center.coordinates)
                if center.real:
                    rows[index] = xyz
                    index += 1
            return atom_ureg.Quantity(rows, unit).to("angstrom")

        return cartesian
    if 3 in widths and (not syntax.mixed_coordinates or not widths <= {3, 6}):
        raise ParseError("Mixed coordinates require three Cartesian centers before a Z-matrix row")

    if validate_rows:
        for index, (atom, fixed_row) in enumerate(_internal_rows(centers, geometry, syntax)):
            if fixed_row is None:
                atom._validate_row(index)

    def internal_positions() -> Any:
        fixed: dict[int, np.ndarray] = {}
        atoms = []
        for index, (atom, xyz) in enumerate(_internal_rows(centers, geometry, syntax)):
            if xyz is not None:
                fixed[index] = atom_ureg.Quantity(xyz, unit).m_as("angstrom")
            atoms.append(atom)
        internal = InternalCoords.from_atoms(atoms)
        return internal._cartesian_coords(fixed) if fixed else internal.to_cartesian_coords()

    return internal_positions


def _internal_rows(
    centers: list[InputCenter], geometry: InputGeometry, syntax: GeometrySyntax
) -> Iterator[tuple[AtomInInternalCoords, tuple[float, ...] | None]]:
    unit = atom_ureg.Unit(geometry.unit)
    labels: dict[str, int] = {}
    for i, center in enumerate(centers):
        parts = center.coordinates
        values: dict[str, Any] = {}
        fixed_row = None
        if len(parts) == 3:
            fixed_row = tuple(_scalar(x, geometry, syntax) for x in parts)
        elif len(parts) != 2 * min(i, 3):
            raise ParseError(f"Invalid Z-matrix row for center {i + 1}")
        else:
            for k, key in enumerate(("distance", "angle", "dihedral")[: min(i, 3)]):
                target, token = parts[2 * k : 2 * k + 2]
                index = int(target) - 1 if target.isdecimal() else labels.get(target.lower(), -1)
                if not 0 <= index < i:
                    raise ParseError(f"Invalid Z-matrix reference {target!r}")
                values[key + "_to_index"] = index
                values[key] = _scalar(token, geometry, syntax) * (
                    unit if k == 0 else atom_ureg.degree
                )
        label = center.label.lower()
        labels[label] = -1 if label in labels else i
        yield (
            AtomInInternalCoords(
                symbol=center.label,
                is_dummy=not center.atomic_number,
                is_ghost=center.is_ghost,
                **values,
            ),
            fixed_row,
        )


def geometry_fields(
    geometry: InputGeometry,
    *,
    inherited: ChargeSpin | None = None,
    evidence: bool = False,
    include_positions: bool = True,
) -> dict[str, Any]:
    centers = (
        geometry.fragments[0].centers
        if len(geometry.fragments) == 1
        else [atom for part in geometry.fragments for atom in part.centers]
    )
    atoms = [atom.atomic_number for atom in centers if atom.real]
    syntax = geometry_syntax(geometry.dialect)
    state = syntax.effective_state(geometry, inherited)
    fields: dict[str, Any] = {}
    if geometry.read is None:
        if not atoms:
            raise ParseError("Missing real atoms in molecular geometry")
        fields["atoms"] = atoms
        if include_positions:
            fields["coords"] = prepare_positions(centers, geometry, syntax)()
    if state is not None:
        fields.update(charge=state[0], multiplicity=state[1])
    fields["input_geometry"] = geometry
    if evidence and atoms:
        internal = any(len(c.coordinates) != 3 for c in centers)
        fields.update(
            coordinate_source="derived" if internal else "observed",
            coordinate_provenance=f"{geometry.dialect} {'Z-matrix' if internal else geometry.unit}",
        )
    return fields
