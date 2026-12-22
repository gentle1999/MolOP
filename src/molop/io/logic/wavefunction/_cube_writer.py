"""Write one Gaussian Cube, keeping the geometry in the grid's reference axes."""

from io import StringIO
from typing import Any

import numpy as np

from molop.io.base_models.DataClasses import ScalarGrid
from molop.io.codec_exceptions import MissingExportData
from molop.io.logic.wavefunction.parsers._cube import _LOOPS, _kind


_LABELS = {
    "orbital": "Molecular orbital",
    "electron_density": "Electron density",
    "spin_density": "Spin density",
    "electrostatic_potential": "Electrostatic potential",
    "unknown": "Scalar field",
}
_DEFAULT_LOOPS = "OUTER LOOP: X, MIDDLE LOOP: Y, INNER LOOP: Z"


def _header(frame: Any, grid: ScalarGrid) -> tuple[str, str]:
    source = [c.text for c in getattr(frame, "comments", ()) if c.source_format == "cube"]
    if len(source) == 2 and _kind(" ".join(source)) == grid.kind:
        if any("\r" in line or "\n" in line for line in source):
            raise ValueError("Cube comments must each fit on a single line")
        if loops := _LOOPS.search(source[1]):
            source[1] = source[1][: loops.start()] + _DEFAULT_LOOPS + source[1][loops.end() :]
        return source[0] or _LABELS[grid.kind], source[1] or _DEFAULT_LOOPS
    return f"{_LABELS[grid.kind]} from MolOP", _DEFAULT_LOOPS


def _vector(xyz: np.ndarray) -> str:
    return " ".join(str(float(v)) for v in xyz)


def render_cube(frame: Any, grid: ScalarGrid | None) -> str:
    source_grid = getattr(frame, "grid", None)
    if grid is None:
        grid = source_grid
    if grid is None:
        raise MissingExportData(
            "Cube output requires sampled grid values",
            "grid",
            hint="Read a Cube, use a matching sidecar or pass grid=ScalarGrid(...).",
        )
    # Arrays can be edited in place after construction.
    grid = ScalarGrid.model_validate(grid)
    field = "standard_coords" if grid.orientation == "standard" else "coords"
    coords = getattr(frame, field, None)
    atoms = frame.atoms
    # An atom-free Cube has an explicit empty center table. A log or external
    # geometry reference can have empty arrays simply because coordinates are absent.
    if coords is None or (not atoms and (source_grid is None or source_grid.nuclear_charges != ())):
        raise MissingExportData(
            f"Missing {field} for Cube export",
            field,
            hint="Provide a frame with coordinates or attach a matching geometry sidecar.",
        )
    xyz = coords.m_as("bohr")
    charges = grid.nuclear_charges
    if charges is None:
        charges = getattr(getattr(frame, "wavefunction", None), "nuclear_charges", atoms)
    if (
        np.shape(charges) != (len(atoms),)
        or not np.isfinite(charges).all()
        or xyz.shape != (len(atoms), 3)
        or not np.isfinite(xyz).all()
    ):
        raise ValueError("Cube centers and charges must match the frame coordinates")
    if grid.channel_ids and not atoms:
        raise ValueError("Cube dataset identifiers require a nonzero atom count")

    out = StringIO()
    title, description = _header(frame, grid)
    out.write(f"{title}\n{description}\n")
    count = -len(atoms) if grid.channel_ids else len(atoms)
    nval = f" {grid.n_channels}" if grid.n_channels > 1 and not grid.channel_ids else ""
    out.write(f"{count:5d} {_vector(grid.origin.magnitude)}{nval}\n")
    for n, step in zip(grid.shape, grid.axes.magnitude, strict=True):
        out.write(f"{n:5d} {_vector(step)}\n")
    for atom, charge, point in zip(atoms, charges, xyz, strict=True):
        out.write(f"{atom:5d} {float(charge)} {_vector(point)}\n")
    if grid.channel_ids:
        identifiers = (grid.n_channels, *grid.channel_ids)
        for start in range(0, len(identifiers), 10):
            out.write(" ".join(f"{i:5d}" for i in identifiers[start : start + 10]) + "\n")
    # Interleave channels inside the z loop. Restart records for each x/y pair.
    for row in grid.values.reshape(-1, grid.shape[2] * grid.n_channels):
        for start in range(0, len(row), 6):
            out.write(" ".join(f"{v: .16E}" for v in row[start : start + 6]) + "\n")
    return out.getvalue()
