"""Decode the molecular coordinate grammar shared by Q-Chem and Psithon."""

from __future__ import annotations

from math import acos, degrees, isfinite
from typing import Any

import numpy as np

from molop.io.base_models.data_classes.coordinates import AtomInInternalCoords, InternalCoords
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import ParseError
from molop.io.logic.qm.input_geometry import (
    ChargeSpin,
    Dialect,
    InputCenter,
    InputFragment,
    InputGeometry,
)
from molop.io.logic.qm.numeric import NUMBER, number
from molop.structure.utils import ATOMIC_NUMBERS
from molop.unit import atom_ureg


_STATE = MolOPPattern(content_pattern=r"(?P<charge>[-+]?\d+)[,\s]+(?P<mult>\+?\d+)\Z")
_PARAMETER = MolOPPattern(
    content_pattern=rf"(?P<key>[A-Za-z]\w*)\s*(?:=|\s)\s*(?P<value>{NUMBER})\Z"
)
_LABEL = MolOPPattern(
    content_pattern=r"(?P<symbol>[a-zA-Z]{1,2})(?:\d+|_\w+)?(?:@\d+(?:\.\d*)?)?\Z"
)
_SCALAR = MolOPPattern(content_pattern=rf"{NUMBER}\Z")
_SYMMETRY = MolOPPattern(content_pattern=r"(?i)symmetry\s+[a-z0-9_]+\Z")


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


def _directive(geometry: InputGeometry, line: str) -> bool:
    key = line.lower()
    if key.startswith(("units ", "units\t")):
        value = key.split(maxsplit=1)[1]
        if value in {"ang", "angstrom", "angstroms"}:
            geometry.unit = "angstrom"
        elif value in {"au", "a.u.", "bohr"}:
            geometry.unit = "bohr"
        else:
            raise ParseError(f"Unrecognized coordinate unit {value!r}")
    elif _SYMMETRY.match(key) or key in {"no_reorient", "no_com", "noreorient", "nocom"}:
        geometry.directives.append(key)
    else:
        return False
    return True


def read_geometry(body: str, dialect: Dialect, *, bohr: bool = False) -> InputGeometry:
    """Keep READ references unresolved, including references to external files."""
    geometry = InputGeometry(dialect=dialect, unit="bohr" if bohr else "angstrom")
    part = InputFragment()
    psi = dialect == "psi4inp"
    for raw in body.splitlines():
        line = raw.partition("#")[0].partition("!")[0].strip()
        if not line:
            continue
        if geometry.read is not None:
            raise ParseError("Unexpected records after $molecule READ")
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
            if part.state is not None:
                raise ParseError("Duplicate molecular charge and multiplicity")
            part.state = state
            continue
        if psi and _directive(geometry, line):
            continue
        if not psi and line.split(maxsplit=1)[0].lower() == "read":
            if part.centers or geometry.fragments or geometry.state is not None:
                raise ParseError("Cannot mix an inline molecule and READ")
            geometry.read = line[4:].strip()
            geometry.state = part.state
            continue
        if parameter := _PARAMETER.match(line):
            key = parameter["key"] if psi else parameter["key"].lower()
            value = number(parameter["value"])
            if not isfinite(value) or key in geometry.variables:
                raise ParseError(f"Invalid or duplicate coordinate parameter {key!r}")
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
    if len(geometry.fragments) == 1 and not geometry.state:
        geometry.state, part.state = part.state, None
    if (
        geometry.state
        and all(p.state for p in geometry.fragments)
        and sum(p.state[0] for p in geometry.fragments if p.state) != geometry.state[0]
    ):
        raise ParseError("Total charge disagrees with molecular fragments")
    if not psi and (
        geometry.state is None
        or (len(geometry.fragments) > 1 and any(p.state is None for p in geometry.fragments))
    ):
        raise ParseError("Q-Chem requires molecular and fragment charge and multiplicity")
    return geometry


def _scalar(token: str, geometry: InputGeometry) -> float:
    if _SCALAR.match(token):
        result = number(token)
    else:
        key = token[1:] if token.startswith(("-", "+")) else token
        if geometry.dialect == "qcheminp":
            key = key.lower()
        if geometry.dialect == "psi4inp" and key == "TDA":
            angle = degrees(acos(-1 / 3))
            return -angle if token.startswith("-") else angle
        if key not in geometry.variables:
            raise ParseError(f"Unresolved molecular coordinate {token!r}")
        result = geometry.variables[key] * (-1 if token.startswith("-") else 1)
    if not isfinite(result):
        raise ParseError("Non-finite molecular coordinate")
    return result


def _positions(centers: list[InputCenter], geometry: InputGeometry) -> Any:
    unit = atom_ureg.Unit(geometry.unit)
    widths = {len(c.coordinates) for c in centers}
    if widths == {3}:
        positions = np.asarray([[_scalar(x, geometry) for x in c.coordinates] for c in centers])
        return (positions[[c.real for c in centers]] * unit).to("angstrom")
    if 3 in widths and (geometry.dialect != "psi4inp" or not widths <= {3, 6}):
        raise ParseError(
            "Mixed Psi4 coordinates require three Cartesian centers before a Z-matrix row"
        )

    labels: dict[str, int] = {}
    atoms = []
    fixed: dict[int, np.ndarray] = {}
    for i, center in enumerate(centers):
        parts = center.coordinates
        values: dict[str, Any] = {}
        if len(parts) == 3:
            xyz = np.array([_scalar(x, geometry) for x in parts]) * unit
            fixed[i] = xyz.m_as("angstrom")
        elif len(parts) != 2 * min(i, 3):
            raise ParseError(f"Invalid Z-matrix row for center {i + 1}")
        else:
            for k, key in enumerate(("distance", "angle", "dihedral")[: min(i, 3)]):
                target, token = parts[2 * k : 2 * k + 2]
                index = int(target) - 1 if target.isdecimal() else labels.get(target.lower(), -1)
                if not 0 <= index < i:
                    raise ParseError(f"Invalid Z-matrix reference {target!r}")
                values[key + "_to_index"] = index
                values[key] = _scalar(token, geometry) * (unit if k == 0 else atom_ureg.degree)
        label = center.label.lower()
        labels[label] = -1 if label in labels else i
        atoms.append(
            AtomInInternalCoords(
                symbol=center.label,
                is_dummy=not center.atomic_number,
                is_ghost=center.is_ghost,
                **values,
            )
        )
    internal = InternalCoords.from_atoms(atoms)
    return internal._cartesian_coords(fixed) if fixed else internal.to_cartesian_coords()


def geometry_fields(
    geometry: InputGeometry, *, inherited: ChargeSpin | None = None, evidence: bool = False
) -> dict[str, Any]:
    centers = [atom for part in geometry.fragments for atom in part.centers]
    atoms = [atom.atomic_number for atom in centers if atom.real]
    state = geometry.state
    if geometry.read is not None:
        if not geometry.read:
            state = state or inherited
        fields: dict[str, Any] = {}
    else:
        if not atoms:
            raise ParseError("Missing real atoms in molecular geometry")
        if state is None:
            charge = sum(p.state[0] for p in geometry.fragments if p.state)
            # Psi4 first fills missing fragment spins by parity, then couples
            # the fragments at maximum spin unless the input gives a total.
            spin = sum(
                p.state[1] - 1 if p.state else sum(c.atomic_number for c in p.centers if c.real) % 2
                for p in geometry.fragments
            )
            state = charge, 1 + spin
        fields = {"atoms": atoms, "coords": _positions(centers, geometry)}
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
