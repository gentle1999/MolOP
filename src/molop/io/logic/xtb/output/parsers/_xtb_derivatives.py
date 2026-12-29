"""Turbomole-style xTB data groups and Cartesian derivatives."""

from __future__ import annotations

from math import isqrt
from typing import Any

import numpy as np

from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.coords._xyz_comment import xyz_state
from molop.io.logic.coords.frame_parsers._coords_extractors import extract_xyz_frame_payload
from molop.io.logic.qm.frame_parsers._engrad import read_engrad
from molop.io.logic.xtb.output.parsers._xtb_output_extractors import (
    _atoms_and_coords,
    _finite_number,
    _read_coord_block,
    xtb_energy,
)
from molop.unit import atom_ureg


_CYCLE = MolOPPattern(
    content_pattern=(
        r"(?i)^cycle\s*=\s*[0-9]+\s+SCF energy\s*=\s*(?P<energy>\S+)"
        r"\s+\|dE/dxyz\|\s*=\s*(?P<norm>\S+)\s*$"
    )
)
_XYZ_COMMENT = MolOPPattern(
    content_pattern=(
        r"(?i)^[ \t]*(?:energy:\s*(?P<energy>\S+)\s+gnorm:\s*(?P<norm>\S+)\s+)?"
        r"xtb:\s*(?P<version>\S+)"
    )
)


def number(token: str) -> float:
    value = _finite_number(token) if token.isascii() else None
    if value is None:
        raise ValueError(f"Invalid xTB numeric field {token!r}")
    return value


def read_coord(text: str) -> tuple[list[int], Any]:
    """Read one standalone $coord group, including optional frozen-atom flags."""
    atoms, coords, _ = _read_coord_block(text.splitlines(), standalone=True)
    return atoms, coords


def _group(text: str, name: str, *, require_end: bool = True) -> list[str]:
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    if not lines or lines[0].lower() != name:
        raise ValueError(f"Missing xTB {name} header")
    if lines[-1].lower() == "$end":
        lines.pop()
    elif require_end:
        raise ValueError(f"Missing $end for xTB {name}")
    if len(lines) < 2:
        raise ValueError(f"Empty xTB {name}")
    return lines[1:]


def extract_hessian(text: str) -> dict[str, Any]:
    # The xTB writer uses five F15.10 fields per line, wrapping *each*
    # Cartesian row. It normally ends at EOF without a $end line.
    lines = _group(text, "$hessian", require_end=False)
    # Process each line once. Running a search pattern on every matrix
    # entry is costly for 9*N**2 values. Reject Python-only numeric forms
    # and check the complete array before interpreting its dimensions.
    if not text.isascii() or "_" in text:
        raise ValueError("Invalid xTB Hessian numeric field")
    flat = np.fromiter(
        (
            float(token)
            for line in lines
            for token in line.replace("D", "E").replace("d", "e").split()
        ),
        dtype=float,
    )
    if not np.isfinite(flat).all():
        raise ValueError("xTB Hessian must contain only finite values")
    dimension = isqrt(flat.size)
    if not dimension or dimension % 3 or dimension * dimension != flat.size:
        raise ValueError("xTB Hessian must contain a complete (3N, 3N) matrix")
    matrix = flat.reshape(dimension, dimension)
    if not np.allclose(matrix, matrix.T, rtol=1e-7, atol=1e-9):
        raise ValueError("xTB Cartesian Hessian is not symmetric")
    return {
        "source_atom_count": dimension // 3,
        "hessian": matrix * atom_ureg.Unit("hartree / bohr**2"),
        "hessian_orientation": "source",
    }


def _forces(rows: list[list[float]], source: str, evidence: bool) -> dict[str, Any]:
    fields = {
        "forces": -np.asarray(rows) * atom_ureg.Unit("hartree / bohr"),
        "forces_orientation": "source",
    }
    if evidence:
        fields.update(
            force_source_field=source,
            force_transformation=f"Elementwise negation of the {source} gradient",
        )
    return fields


def extract_gradient(
    text: str, *, structure_only: bool, evidence: bool, method: str | None
) -> dict[str, Any]:
    lines = _group(text, "$grad")
    header = _CYCLE.match(lines[0])
    if not header or len(lines) < 3 or len(lines) % 2 != 1:
        raise ValueError("Incomplete xTB gradient cycle")
    n = (len(lines) - 1) // 2
    if any(not row.isascii() for row in lines[1 : n + 1]):
        raise ValueError("Invalid coordinates in xTB gradient")
    atoms, coords, _ = _atoms_and_coords(
        [(symbol, x, y, z) for x, y, z, symbol in (line.split() for line in lines[1 : n + 1])],
        unit=atom_ureg.bohr,
    )
    fields: dict[str, Any] = {"atoms": atoms, "coords": coords}
    if not structure_only:
        rows = [[number(value) for value in line.split()] for line in lines[n + 1 :]]
        if any(len(row) != 3 for row in rows):
            raise ValueError("Expected one Cartesian gradient vector per xTB atom")
        fields.update(_forces(rows, "xTB $grad", evidence))
        fields["energies"] = xtb_energy(number(header.group("energy")), lines[0], method, evidence)
        fields["final_gradient_norm"] = number(header.group("norm")) * atom_ureg.Unit(
            "hartree/bohr"
        )
    return fields


def extract_engrad(
    text: str, *, structure_only: bool, evidence: bool, method: str | None
) -> dict[str, Any]:
    fields, energy = read_engrad(
        text, structure_only=structure_only, evidence=evidence, program="xTB"
    )
    if energy is not None:
        fields["energies"] = xtb_energy(energy, "The current total energy in Eh", method, evidence)
    return fields


def extract_energy(text: str, *, evidence: bool, method: str | None) -> dict[str, Any]:
    rows = _group(text, "$energy")
    values = []
    for row in rows:
        tokens = row.split()
        if len(tokens) < 2 or not tokens[0].isascii() or not tokens[0].isdecimal():
            raise ValueError("Malformed xTB energy record")
        # xTB and g-xTB emit different numbers of auxiliary energy columns.
        # Validate all of them before selecting the total energy.
        total, *_ = map(number, tokens[1:])
        values.append(total)
    return {"energies": xtb_energy(values[-1], "$energy " + rows[-1], method, evidence)}


def xyz_version(text: str) -> str | None:
    lines = text.lstrip().split("\n", 2)
    if len(lines) > 1 and lines[0].strip().isdecimal() and (row := _XYZ_COMMENT.match(lines[1])):
        return row.group("version")
    return None


def extract_xyz(
    text: str,
    *,
    structure_only: bool,
    evidence: bool,
    method: str | None,
) -> dict[str, Any]:
    payload = extract_xyz_frame_payload(text)
    if not all(payload["atoms"]):
        raise ValueError("Expected real elements in xTB XYZ geometry")
    fields = {"atoms": payload["atoms"], "coords": payload["coords"]}
    comment = payload["comment"]
    if xyz_state(comment):
        fields.update(charge=payload["charge"], multiplicity=payload["multiplicity"])
    if not structure_only and (row := _XYZ_COMMENT.match(comment)) and row.group("energy"):
        fields["energies"] = xtb_energy(number(row.group("energy")), comment, method, evidence)
        fields["gradient_norm"] = number(row.group("norm")) * atom_ureg.Unit("hartree/bohr")
    return fields
