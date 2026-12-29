"""Direct lattice vectors and the Cartesian POSITION/TOTAL-FORCE table."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

import numpy as np

from molop.io.base_models.data_classes.periodic_cell import PeriodicCell
from molop.io.base_models.ParseContainers import TextParseContext
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.vasp.common import validate_vasp_unit
from molop.io.logic.vasp.output._shared import row_values
from molop.io.logic.vasp.output.locators import INITIAL, LATTICE, POSITION
from molop.unit import atom_ureg


_DATA_ROW = MolOPPattern(content_pattern=r"^[ \t]*[+-]?(?:[0-9]|\.[0-9])")


def lattice(text: str, stop: int) -> PeriodicCell | None:
    latest = None
    cursor = 0
    while match := LATTICE.search(text, cursor, stop):
        latest = match
        cursor = match.end()
    if latest is None:
        return None
    if latest["unit"]:
        validate_vasp_unit("basis", latest["unit"])
    stream = TextParseContext(text)
    stream.cursor = latest.end()
    stream.readline()
    rows = [row_values(stream.readline(), count=3, label="lattice", prefix=True) for _ in range(3)]
    return PeriodicCell(vectors=rows)


def geometry(
    text: str,
    records: Mapping[str, Any],
    *,
    structure_only: bool,
    evidence: bool,
) -> tuple[dict[str, Any], int]:
    marker = POSITION.search(text)
    with_forces = marker is not None
    fractional = False
    label = "POSITION"
    if marker and not structure_only:
        validate_vasp_unit("forces", marker["label"])
    if marker is None:
        # VASP echoes the initial structure twice. Prefer the Cartesian
        # echo only if there are no evaluated ionic steps in this job.
        initial = {m["mode"].lower(): m for m in INITIAL.find_iter(text) or ()}
        marker = initial.get("cartesian") or initial.get("fractional")
        if marker is None:
            raise ValueError("Missing VASP OUTCAR ionic coordinates")
        label = f"initial {marker['mode']} coordinates"
        fractional = "cartesian" not in initial
        validate_vasp_unit("positions" if fractional else "basis", marker["label"])
    cell = lattice(text, marker.start())
    if cell is None:
        cell = records.get("inherited_cell")
    stream = TextParseContext(text)
    stream.cursor = marker.end()
    stream.readline()
    line = stream.readline()
    while stream.cursor < len(text) and not line.strip("- \t"):
        line = stream.readline()
    atoms = records["atoms"]
    read_forces = with_forces and not structure_only
    rows = []
    for _ in atoms:
        rows.append(
            row_values(
                line,
                count=6 if read_forces else 3,
                label=label,
                prefix=with_forces and structure_only,
            )
        )
        line = stream.readline()
    if _DATA_ROW.match(line):
        raise ValueError("More VASP coordinate rows than ions per type")
    data = np.asarray(rows)
    if fractional:
        if cell is None:
            raise ValueError("VASP fractional coordinates require direct lattice vectors")
        coords = cell.to_cartesian(data[:, :3])
    else:
        coords = data[:, :3] * atom_ureg.angstrom
    fields: dict[str, Any] = {"atoms": atoms, "coords": coords}
    if cell is None:
        fields.update(cell=None, pbc=(True, True, True))
    else:
        fields["periodic_cell"] = cell
    if evidence:
        fields.update(
            coordinate_source="observed",
            coordinate_provenance=f"VASP OUTCAR {label} in source atom order",
        )
    if (masses := records.get("masses")) is not None:
        fields.update(atomic_masses=masses.copy(), atomic_masses_source="vasp_outcar_pomass")
    if read_forces:
        fields.update(
            forces=data[:, 3:] * atom_ureg.eV / atom_ureg.angstrom,
            forces_orientation="source",
        )
        if evidence:
            fields["force_source_field"] = "VASP OUTCAR TOTAL-FORCE (eV/Angst)"
    return fields, marker.end()
