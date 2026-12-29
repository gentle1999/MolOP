"""Write one Gaussian Cube, keeping the geometry in the grid's reference axes."""

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from functools import partial
from io import StringIO
from typing import Any

import numpy as np
from pint.facets.plain import PlainQuantity

from molop.io.base_models._export_tracking import RevisionArray
from molop.io.base_models.data_classes.grid import atomic_grid_values
from molop.io.base_models.DataClasses import ScalarGrid
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_types import WriterPlan
from molop.io.codecs._export.prepared import note_array_view
from molop.io.codecs._shared.export_diagnostics import StoredFields
from molop.io.codecs._shared.frame_data import (
    borrowed_cartesian_positions,
    frame_atom_sequence,
    frame_fields,
)
from molop.io.logic.wavefunction._numeric_records import write_records
from molop.io.logic.wavefunction._orbitals import missing_positions
from molop.io.logic.wavefunction._positions import bohr, bohr_bounds
from molop.io.logic.wavefunction._requirements import (
    CUBE_GRID,
    GRID_REQUIRED,
    stored_grid_selected,
)
from molop.io.logic.wavefunction.parsers._cube import _LOOPS, _kind, _order
from molop.io.logic.wavefunction.sampling import SamplingPlan
from molop.utils.arrays import all_finite
from molop.utils.types import PintArrayNx3


_LABELS = {
    "orbital": "Molecular orbital",
    "electron_density": "Electron density",
    "spin_density": "Spin density",
    "electrostatic_potential": "Electrostatic potential",
    "unknown": "Scalar field",
}
_DEFAULT_LOOPS = "OUTER LOOP: X, MIDDLE LOOP: Y, INNER LOOP: Z"


def _source_comments(frame: Any, kind: str) -> tuple[str, str] | None:
    source = [
        c.text
        for c in getattr(frame, "comments", None) or ()
        if getattr(c, "source_format", None) == "cube"
    ]
    if len(source) == 2 and _kind(" ".join(source)) == kind:
        if any("\r" in line or "\n" in line for line in source):
            raise ValueError("Cube comments must each fit on a single line")
        _order(source)
        return source[0], source[1]
    return None


def _header(kind: str, comments: tuple[str, str] | None) -> tuple[str, str]:
    if comments is not None:
        pattern = _LOOPS.content_pattern_compiled
        assert pattern is not None
        source = [pattern.sub(_DEFAULT_LOOPS, line) for line in comments]
        return source[0] or _LABELS[kind], source[1] or _DEFAULT_LOOPS
    return f"{_LABELS[kind]} from MolOP", _DEFAULT_LOOPS


def _vector(xyz: np.ndarray) -> str:
    return " ".join(str(float(v)) for v in xyz)


@dataclass(frozen=True, eq=False)
class _Cube:
    kind: str
    comments: tuple[str, str] | None
    atoms: Sequence[int]
    charges: Sequence[float] | np.ndarray
    coordinates: PintArrayNx3
    origin: np.ndarray
    axes: np.ndarray
    channel_ids: tuple[int, ...] | None
    values: np.ndarray | PlainQuantity | SamplingPlan

    def __getstate__(self) -> dict[str, Any]:
        """Let joblib map a shared volume once across read-only Cube tasks."""
        state = vars(self).copy()
        volume = self.values
        data = volume.magnitude if isinstance(volume, PlainQuantity) else volume
        # RevisionArray normally creates a fresh ndarray view on each pickle.
        # Joblib keys its mappings by identity. Only borrow an equivalent view,
        # leaving the live plan and the public model's pickle semantics intact.
        if type(data) is RevisionArray:
            base = data.base
            if (
                type(base) is np.ndarray
                and base.dtype == data.dtype
                and base.shape == data.shape
                and base.strides == data.strides
                and base.__array_interface__["data"] == data.__array_interface__["data"]
            ):
                state["values"] = (
                    type(volume)(base, volume.units) if isinstance(volume, PlainQuantity) else base
                )
        return state


def prepare_sampled_cube(sampling: SamplingPlan) -> WriterPlan[str]:
    # A computed field always has a new title. Its grid and centers share
    # reference axes but the atom table retains the frame's own precision.
    data = sampling.data
    cube = _Cube(
        sampling.field,
        None,
        data.atoms,
        data.nuclear_charges,
        data.centers.source,
        sampling.origin,
        sampling.axes,
        sampling.channel_ids,
        sampling,
    )
    return WriterPlan(render=partial(render_cube, cube))


def prepare_cube(frame: Any, grid: ScalarGrid | None) -> WriterPlan[str]:
    # Explicitly reusing the stored field preserves its title. Avoid loading
    # a lazy grid just to decide how to title a replacement.
    on_frame = stored_grid_selected(StoredFields(frame), grid)
    if grid is None:
        grid = getattr(frame, "grid", None)
    if missing_grid := CUBE_GRID.missing_fields({"grid": grid}, groups=("grid",)):
        raise MissingExportData(
            "Cube output requires sampled grid values",
            *missing_grid,
            hint="Pass grid=ScalarGrid(...) or sample a Gaussian wavefunction with "
            "field='electron_density', 'spin_density' or 'orbital'.",
        )
    # Attributes set to None are absent. Retain unrecognized mapping keys
    # for strict validation and recheck arrays edited after construction.
    if isinstance(grid, Mapping):
        values = {
            key: value
            for key, value in grid.items()
            if value is not None or key not in ScalarGrid.model_fields
        }
    else:
        values = frame_fields(grid, ScalarGrid.model_fields)
    missing_fields = tuple(f"grid.{name}" for name in GRID_REQUIRED if name not in values)
    if missing_fields:
        raise MissingExportData(
            "Cube requires a grid origin, axes and sampled values", *missing_fields
        )
    # Validate the layout and magnitude array independently of units so an
    # external quantity need not be converted into a second volume here.
    samples = values["values"]
    if isinstance(samples, PlainQuantity):
        values["values"] = samples.magnitude
    grid = ScalarGrid.model_validate(values)
    note_array_view(grid.values)
    note_array_view(grid.origin.magnitude)
    note_array_view(grid.axes.magnitude)
    volume: np.ndarray | PlainQuantity = grid.values
    if isinstance(samples, PlainQuantity) and str(samples.units) != str(grid.unit):
        # Scaling the two extrema suffices to check a linear conversion.
        limits = np.asarray([grid.values.min(), grid.values.max()])
        with np.errstate(over="ignore", invalid="ignore"):
            converted = atomic_grid_values(type(samples)(limits, samples.units), grid.kind)
        if not all_finite(converted):
            raise ValueError("Grid values must be finite and real in atomic units")
        volume = type(samples)(grid.values, samples.units)
    field = "standard_coords" if grid.orientation == "standard" else "coords"
    coords = getattr(frame, field, None)
    atoms = frame_atom_sequence(frame)
    # An atom-free Cube has an explicit empty center table. A log or external
    # geometry reference can have empty arrays simply because coordinates are absent.
    if atoms:
        missing = missing_positions(coords)
    else:
        if not missing_positions(coords):
            raise MissingExportData("Cube coordinates require atomic centers", "atoms")
        stored = grid if on_frame else getattr(frame, "grid", None)
        centers = (
            stored.get("nuclear_charges")
            if isinstance(stored, Mapping)
            else getattr(stored, "nuclear_charges", None)
        )
        missing = coords is None or centers is None or len(centers) != 0
        if isinstance(coords, (list, tuple)) and not coords:
            coords = np.empty((0, 3))
    if missing:
        raise MissingExportData(
            f"Missing {field} for Cube export",
            field,
            hint="Provide a frame with coordinates or attach a matching geometry sidecar.",
        )
    xyz = borrowed_cartesian_positions(coords)
    bohr_bounds(xyz)
    # Grid charges and element numbers were already validated. Only
    # charges supplied by a separate wavefunction need a numeric check.
    charges: Sequence[float] | np.ndarray
    if grid.nuclear_charges is not None:
        charges = grid.nuclear_charges
    elif (
        nuclei := getattr(getattr(frame, "wavefunction", None), "nuclear_charges", None)
    ) is not None:
        if isinstance(nuclei, PlainQuantity):
            nuclei = nuclei.m_as("dimensionless")
        charges = np.asarray(nuclei)
        if (
            charges.ndim != 1
            or charges.dtype.kind not in "iuf"
            or np.ma.is_masked(nuclei)
            or not all_finite(charges)
        ):
            raise ValueError("Cube centers and charges must match the frame coordinates")
    else:
        charges = atoms
    note_array_view(charges)
    if len(charges) != len(atoms) or xyz.shape != (len(atoms), 3):
        raise ValueError("Cube centers and charges must match the frame coordinates")
    if grid.channel_ids and not atoms:
        raise ValueError("Cube dataset identifiers require a nonzero atom count")

    cube = _Cube(
        grid.kind,
        _source_comments(frame, grid.kind) if on_frame else None,
        atoms,
        charges,
        xyz,
        grid.origin.magnitude,
        grid.axes.magnitude,
        grid.channel_ids,
        volume,
    )
    return WriterPlan(render=partial(render_cube, cube))


def render_cube(grid: _Cube) -> str:
    coordinates = bohr(grid.coordinates)
    if isinstance(grid.values, SamplingPlan):
        values = grid.values.sample(original=coordinates)
    elif isinstance(grid.values, PlainQuantity):
        values = atomic_grid_values(grid.values, grid.kind)
    else:
        values = grid.values
    channels = values.shape[3] if values.ndim == 4 else 1
    out = StringIO()
    title, description = _header(grid.kind, grid.comments)
    out.write(f"{title}\n{description}\n")
    count = -len(grid.atoms) if grid.channel_ids else len(grid.atoms)
    nval = f" {channels}" if channels > 1 and not grid.channel_ids else ""
    out.write(f"{count:5d} {_vector(grid.origin)}{nval}\n")
    for n, step in zip(values.shape[:3], grid.axes, strict=True):
        out.write(f"{n:5d} {_vector(step)}\n")
    for atom, charge, point in zip(grid.atoms, grid.charges, coordinates, strict=True):
        out.write(f"{atom:5d} {float(charge)} {_vector(point)}\n")
    if grid.channel_ids:
        identifiers = (channels, *grid.channel_ids)
        for start in range(0, len(identifiers), 10):
            out.write(" ".join(f"{i:5d}" for i in identifiers[start : start + 10]) + "\n")
    # Interleave channels inside the z loop. Restart records for each x/y pair.
    for plane in np.asarray(values):
        for line in plane:
            write_records(out, line, "% .16E", 6, separator=" ")
    return out.getvalue()
