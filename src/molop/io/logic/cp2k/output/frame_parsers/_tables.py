"""Atomic tables printed by CP2K Quickstep."""

from __future__ import annotations

from collections.abc import Iterator
from typing import Any

import numpy as np

from molop.io.base_models.DataClasses import AtomicPopulationSeries, ChargeSpinPopulations
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import ParseError
from molop.io.logic.cp2k.output._shared import length_unit
from molop.io.logic.cp2k.output.locators import COORDINATES
from molop.io.logic.qm.derivatives import finite_number
from molop.structure.utils import ATOMIC_NUMBERS
from molop.unit import atom_ureg


_COORDS = MolOPPattern(
    content_pattern=rf"(?i)^[ \t]*{COORDINATES}[ \t]*(?P<unit>\S*)", content_repeat=0
)
_FORCES = MolOPPattern(
    content_pattern=r"(?i)^[ \t]*ATOMIC[ \t]+FORCES[ \t]+in\b[ \t]*(?P<unit>[^\r\n]*)",
    content_repeat=0,
)
_POPULATIONS = {
    "mulliken": "Mulliken Population Analysis",
    "hirshfeld": "Hirshfeld Charges",
}
_POPULATION_HEADER = MolOPPattern(content_pattern=r"^[ \t]*#[ \t]*Atom +Element +Kind[^\r\n]*")


def _rows(text: str, offset: int) -> Iterator[list[str]]:
    """Stop at the first footer. Never skip over a bad row to find the next atom."""
    started = False
    for line in text[offset:].splitlines():
        row = line.split()
        if not started and (not row or row[0].startswith("#") or row[0] == "Atom"):
            continue
        if not row or row[0] in {"SUM", "#", "Total", "!"}:
            return
        started = True
        yield row


def geometry(
    text: str,
    count: int | None,
    *,
    structure_only: bool,
    evidence: bool,
    kinds: list[int] | None = None,
) -> dict[str, Any]:
    markers = _COORDS.find_matches(text)
    if not markers:
        return {}
    if len(markers) > 1:
        raise ParseError("Multiple CP2K coordinate tables for one evaluation")
    marker = markers[0]
    unit = length_unit(marker["unit"])
    atoms, points, masses = [], [], []
    for i, row in enumerate(_rows(text, marker.end()), 1):
        if (
            len(row) not in (7, 8, 9)
            or row[0] != str(i)
            or not row[1].isdecimal()
            or int(row[1]) < 1
        ):
            raise ParseError("Malformed CP2K coordinate row or center index")
        atom = ATOMIC_NUMBERS.get(row[2].capitalize())
        if not atom or row[3] != str(atom):
            raise ParseError("Inconsistent CP2K element and atomic number")
        atoms.append(atom)
        if kinds is not None:
            kinds.append(int(row[1]))
        points.append([finite_number(token) for token in row[4:7]])
        if not structure_only and len(row) >= 8:
            finite_number(row[7])  # Z(eff) must not shift a damaged row into the mass column.
        if not structure_only and len(row) == 9:
            mass = finite_number(row[8])
            if mass <= 0:
                raise ParseError("Nonpositive CP2K atomic mass")
            masses.append(mass)
    if not atoms or (count is not None and len(atoms) != count):
        raise ParseError("Incomplete CP2K coordinate table")
    fields: dict[str, Any] = {"atoms": atoms, "coords": (np.asarray(points) * unit).to("angstrom")}
    if masses and len(masses) != len(atoms):
        raise ParseError("Incomplete CP2K atomic mass column")
    if masses:
        fields.update(
            atomic_masses=np.asarray(masses) * atom_ureg.amu,
            atomic_masses_source="CP2K atomic coordinates",
        )
    if evidence:
        fields.update(coordinate_source="observed", coordinate_provenance=marker.group().strip())
    return fields


def forces(
    text: str, atoms: list[int], *, evidence: bool, kinds: list[int] | None = None
) -> dict[str, Any]:
    markers = _FORCES.find_matches(text)
    if not markers or not atoms:
        return {}
    if len(markers) > 1:
        raise ParseError("Multiple CP2K force tables for one evaluation")
    marker = markers[0]
    label = marker["unit"].strip()
    if not (label.startswith("[") and label.endswith("]")):
        raise ParseError(f"Invalid CP2K force unit {label!r}")
    unit = label[1:-1].strip().lower().replace(".", "")
    if unit in {"au", "hartree/bohr", "ha/bohr"}:
        units = atom_ureg.Unit("hartree/bohr")
    elif unit in {"ev/angstrom", "ev/ang"}:
        units = atom_ureg.Unit("eV/angstrom")
    else:
        raise ParseError(f"Unsupported CP2K force unit {unit!r}")
    values = []
    for i, row in enumerate(_rows(text, marker.end())):
        if (
            len(row) != 6
            or row[0] != str(i + 1)
            or not row[1].isdecimal()
            or int(row[1]) < 1
            or i >= len(atoms)
            or (kinds and int(row[1]) != kinds[i])
            or ATOMIC_NUMBERS.get(row[2].capitalize()) != atoms[i]
        ):
            raise ParseError("Invalid CP2K force table or atom order")
        values.append([finite_number(token) for token in row[3:]])
    if len(values) != len(atoms):
        raise ParseError("Incomplete CP2K force table")
    fields = {"forces": np.asarray(values) * units, "forces_orientation": "source"}
    if evidence:
        fields["force_source_field"] = marker.group().strip()
    return fields


def populations(text: str, atoms: list[int]) -> ChargeSpinPopulations | None:
    series = {}
    for scheme, label in _POPULATIONS.items():
        pos = text.rfind(label)
        if pos < 0:
            continue
        start = pos + len(label)
        header = _POPULATION_HEADER.match(text[start:].lstrip())
        if header is None:
            continue
        # CP2K prints spin after charge for Mulliken and before it for Hirshfeld.
        labels = " ".join(header.group().lower().split())
        if labels.endswith("net charge spin moment"):
            charge, spin = -2, -1
        elif labels.endswith("spin moment net charge"):
            charge, spin = -1, -2
        elif labels.endswith("net charge"):
            charge, spin = -1, None
        else:
            continue
        width = (5 if scheme == "mulliken" else 6) + (2 if spin is not None else 0)
        table = list(_rows(text, start))
        if (
            len(table) != len(atoms)
            or not table
            or any(
                len(row) != width
                or row[0] != str(i + 1)
                or not row[2].isdecimal()
                or ATOMIC_NUMBERS.get(row[1].capitalize()) != atoms[i]
                for i, row in enumerate(table)
            )
        ):
            continue
        for name, quantity, index in (
            ("charges", "charge", charge),
            ("spins", "spin_density", spin),
        ):
            if index is None:
                continue
            try:
                values = [finite_number(row[index]) for row in table]
            except ValueError:
                continue
            series[f"{scheme}_{name}"] = AtomicPopulationSeries(
                scheme=scheme,
                quantity=quantity,
                spin_channel="total" if name == "spins" else None,
                values=values,
                source_label=label,
            )
    return ChargeSpinPopulations(populations=series) if series else None
