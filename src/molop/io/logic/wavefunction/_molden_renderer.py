"""Write Molden geometry, normal modes or orbital tables."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from functools import partial
from io import StringIO
from typing import Any, Literal

import numpy as np

from molop.io.base_models.DataClasses import GaussianBasis, Vibrations
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_types import WriterPlan
from molop.io.codecs._export.prepared import note_array_view
from molop.io.codecs._export.records import prepare_record, render_records, reusing_records
from molop.io.codecs._shared.frame_data import (
    borrowed_cartesian_positions,
    frame_atom_sequence,
    frame_fields,
)
from molop.io.codecs.writer_requirements import WriterMode
from molop.io.export_report import record_writer_mode
from molop.io.logic.wavefunction._gaussian import (
    cartesian_order,
    normalized_cartesian_transform,
    primitive_norm,
)
from molop.io.logic.wavefunction._orbitals import (
    OrbitalData,
    StateTitle,
    missing_positions,
    prepare_wavefunction,
    state_title,
)
from molop.io.logic.wavefunction._positions import (
    ANGSTROM_TO_BOHR,
    angstrom,
    bohr,
    bohr_bounds,
    same_positions,
)
from molop.io.logic.wavefunction._requirements import (
    MOLDEN_GEOMETRY,
    MOLDEN_ORBITALS,
    MOLDEN_VIBRATIONS,
    has_coefficients,
    record_attributes,
)
from molop.io.logic.wavefunction._shells import (
    BasisLayout,
    Shell,
    contracted_shells,
    plan_basis,
    primitive_columns,
)
from molop.io.logic.wavefunction.parsers._basis import ANGULAR
from molop.io.logic.wavefunction.parsers._molden_constants import (
    MOLDEN_GEOMETRY_TITLE,
    MOLDEN_VIBRATIONS_TITLE,
)
from molop.structure.utils import pt
from molop.utils.arrays import all_finite
from molop.utils.types import PintArrayNx3


def molden_content(
    frame: Any, *, structure_only: bool = False, occupied_only: bool = False
) -> Literal["geometry", "vibrations", "orbitals"]:
    """Select the representation to validate, preserving partial orbital evidence."""
    if structure_only:
        if occupied_only:
            raise ValueError("Molden structure_only and occupied_only cannot both be true")
        return "geometry"
    # A partial wavefunction must be rejected by the orbital writer. A list
    # of energy levels without coefficient vectors is common in frequency logs.
    if occupied_only or getattr(frame, "wavefunction", None) is not None:
        return "orbitals"
    coefficients = getattr(getattr(frame, "molecular_orbitals", None), "coefficients", None)
    if has_coefficients(coefficients):
        return "orbitals"
    vibrations = getattr(frame, "vibrations", None)
    if vibrations is not None:
        standard = getattr(vibrations, "orientation", None) == "standard"
        coords = "standard_coords" if standard else "coords"
        modes = getattr(vibrations, "vibration_modes", None)
        frequencies = getattr(vibrations, "frequencies", None)
        if (modes is not None and len(modes)) or (
            frequencies is not None
            and len(frequencies)
            and frame_atom_sequence(frame)
            and not missing_positions(getattr(frame, coords, None))
        ):
            return "vibrations"
    return "orbitals"


def _values(values: np.ndarray, shape: tuple[int, ...], label: str) -> np.ndarray:
    """Check alignment and representation of already validated numeric fields."""
    note_array_view(values)
    if np.shape(values) != shape or np.iscomplexobj(values) or np.ma.is_masked(values):
        raise ValueError(f"Molden {label} must be finite real values with shape {shape}")
    return values


def _coordinates(
    frame: Any, unit: str, orientation: str = "source", mode: WriterMode = MOLDEN_GEOMETRY
) -> tuple[Sequence[int], PintArrayNx3]:
    field = "standard_coords" if orientation == "standard" else "coords"
    coords = getattr(frame, field, None)
    atoms = frame_atom_sequence(frame)
    missing = mode.missing_fields(
        {"atoms": atoms or None, field: None if missing_positions(coords) else coords},
        groups=("atoms", "coords"),
    )
    if missing:
        raise MissingExportData(
            f"Molden requires a non-empty geometry with {field}",
            *(field if name == "coords" else name for name in missing),
            hint="Select a frame with coordinates in the same orientation as the data.",
        )
    coords = borrowed_cartesian_positions(coords)
    if (
        orientation == "unknown"
        and (standard := getattr(frame, "standard_coords", None)) is not None
        and not missing_positions(standard)
        and not same_positions(borrowed_cartesian_positions(standard), coords)
    ):
        raise ValueError("Ambiguous orientation for Molden normal coordinates")
    if coords.shape != (len(atoms), 3):
        raise ValueError(
            f"Molden coordinates must be finite real values with shape {(len(atoms), 3)}"
        )
    if unit == "bohr":
        bohr_bounds(coords)
    return atoms, coords


def _row(values: np.ndarray) -> str:
    return " ".join(f"{value:.16e}" for value in values) + "\n"


@dataclass(frozen=True, eq=False)
class _Geometry:
    atoms: Sequence[int]
    xyz: PintArrayNx3
    title: StateTitle


def _geometry(frame: Any) -> _Geometry:
    record_writer_mode(MOLDEN_GEOMETRY, per_frame=True)
    atoms, xyz = _coordinates(frame, "angstrom")
    return _Geometry(atoms, xyz, state_title(frame, MOLDEN_GEOMETRY_TITLE))


def _atoms(geometry: _Geometry) -> str:
    out = StringIO()
    out.write(f"[Molden Format]\n[Title]\n{geometry.title.render()}\n[Atoms] Angs\n")
    for i, (number, point) in enumerate(
        zip(geometry.atoms, angstrom(geometry.xyz), strict=True), 1
    ):
        out.write(f"{pt.GetElementSymbol(number)} {i} {number} " + _row(point))
    return out.getvalue()


def _trajectory_title(charge: int, multiplicity: int, title: str) -> str:
    return f"charge {charge} multiplicity {multiplicity} {title}"


_TRAJECTORY_HEADER = "[Molden Format]\n[GEOMETRIES] XYZ\n"


def _write_trajectory_record(out: StringIO, geometry: _Geometry) -> None:
    out.write(f"{len(geometry.xyz)}\n{geometry.title.render(_trajectory_title)}\n")
    for atom, point in zip(geometry.atoms, angstrom(geometry.xyz), strict=True):
        out.write(pt.GetElementSymbol(atom) + " " + _row(point))


def prepare_molden_trajectory(
    frames: Sequence[Any], *, indices: Sequence[int] | None = None
) -> WriterPlan[str]:
    """Molden XYZ tables always use angstroms. Keep each state's own title."""
    selected = range(len(frames)) if indices is None else indices
    unique = dict.fromkeys(selected)
    if not reusing_records() and len(unique) == len(selected):
        geometries = tuple(_geometry(frames[i]) for i in selected)
        return WriterPlan(partial(render_molden_trajectory, geometries))

    def prepare_one(index: int) -> WriterPlan[str]:
        geometry = _geometry(frames[index])

        def render() -> str:
            out = StringIO()
            _write_trajectory_record(out, geometry)
            return out.getvalue()

        return WriterPlan(render)

    jobs = {i: prepare_record(i, prepare_one) for i in unique}

    def render() -> str:
        return "".join([_TRAJECTORY_HEADER, *render_records(selected, jobs)])

    return WriterPlan(render)


def render_molden_trajectory(geometries: Sequence[_Geometry]) -> str:
    out = StringIO()
    out.write(_TRAJECTORY_HEADER)
    for geometry in geometries:
        _write_trajectory_record(out, geometry)
    return out.getvalue()


@dataclass(frozen=True, eq=False)
class _NormalModes:
    geometry: _Geometry
    frequencies: np.ndarray
    indices: tuple[int, ...]
    displacements: tuple[np.ndarray, ...]
    intensities: tuple[np.ndarray, ...]


def _prepare_modes(frame: Any) -> _NormalModes:
    # Revalidate rows edited in place, including optional intensities and
    # mode labels. Preserve the source displacement amplitudes without scaling.
    fields = frame_fields(frame.vibrations, record_attributes(MOLDEN_VIBRATIONS, "vibrations"))
    missing = MOLDEN_VIBRATIONS.missing_fields(
        {
            f"vibrations.{name}": fields[name]
            for name in ("frequencies", "vibration_modes")
            if name in fields and len(fields[name])
        },
        groups=("vibrations",),
    )
    if missing:
        raise MissingExportData(
            "Molden [FR-NORM-COORD] requires one Cartesian displacement per atom and frequency",
            *missing,
            hint="Provide the matching normal modes, or use structure_only=True for coordinates alone.",
        )
    vib = Vibrations.model_validate(fields)
    size = len(vib.frequencies)
    atoms, xyz = _coordinates(frame, "bohr", vib.orientation, MOLDEN_VIBRATIONS)
    if not 0 < size <= 3 * len(xyz):
        raise ValueError("Molden normal modes must match Cartesian dimensions")
    # Vibrations validates all rows in its canonical cm^-1, angstrom,
    # km/mol and angstrom^4/amu units, including in-place edits.
    frequencies = _values(vib.frequencies.magnitude, (size,), "frequencies")
    if vib.mass_weighting == "mass_weighted":
        raise ValueError("Molden requires Cartesian displacements without mass weighting")
    flags = []
    if vib.normalization == "unknown":
        flags.append("normalization-unknown")
    if vib.mass_weighting == "not_mass_weighted":
        flags.append("not-mass-weighted")
    reserved = {index for index in vib.source_mode_indices if index is not None}
    if not reserved:
        flags.append("unnumbered")
    unused = iter(i for i in range(1, size + 1) if i not in reserved)
    indices = tuple(
        index if index is not None else next(unused) for index in vib.source_mode_indices
    )
    displacements = tuple(
        _values(mode.magnitude, xyz.shape, "normal displacements") for mode in vib.vibration_modes
    )
    # Test the endpoints of each mode for overflow in the output units.
    # Keep the full source arrays in angstrom until rendering.
    with np.errstate(over="ignore"):
        for mode in displacements:
            if mode.dtype.kind == "f" and not all_finite(
                np.asarray([mode.min(), mode.max()]) * ANGSTROM_TO_BOHR
            ):
                raise ValueError("Molden normal displacements must be finite in bohr")
    columns = []
    if len(vib.IR_intensities):
        columns.append(_values(vib.IR_intensities.magnitude, (size,), "IR intensities"))
        if len(vib.raman_activities):
            columns.append(_values(vib.raman_activities.magnitude, (size,), "Raman activities"))
    elif len(vib.raman_activities):
        raise MissingExportData(
            "Molden [INT] needs an IR column before the Raman column",
            "vibrations.IR_intensities",
        )
    title = state_title(frame, MOLDEN_VIBRATIONS_TITLE, *flags)
    return _NormalModes(
        _Geometry(atoms, xyz, title), frequencies, indices, displacements, tuple(columns)
    )


def _normal_modes(data: _NormalModes) -> str:
    out = StringIO()
    out.write(f"[Molden Format]\n[Title]\n{data.geometry.title.render()}\n[FREQ]\n")
    for frequency in data.frequencies:
        out.write(f"{frequency:.16e}\n")
    out.write("[FR-COORD]\n")
    for atom, point in zip(data.geometry.atoms, bohr(data.geometry.xyz), strict=True):
        out.write(pt.GetElementSymbol(atom) + " " + _row(point))
    out.write("[FR-NORM-COORD]\n")
    for index, mode in zip(data.indices, data.displacements, strict=True):
        out.write(f"vibration {index}\n")
        for displacement in mode * ANGSTROM_TO_BOHR:
            out.write(_row(displacement))
    if data.intensities:
        out.write("[INT]\n")
        for row in np.column_stack(data.intensities):
            out.write(_row(row))
    return out.getvalue()


def prepare_molden(frame: Any, *, structure_only: bool, occupied_only: bool) -> WriterPlan[str]:
    content = molden_content(frame, structure_only=structure_only, occupied_only=occupied_only)
    if content == "geometry":
        return WriterPlan(render=partial(_atoms, _geometry(frame)))
    if content == "vibrations":
        record_writer_mode(MOLDEN_VIBRATIONS, per_frame=True)
        return WriterPlan(render=partial(_normal_modes, _prepare_modes(frame)))
    record_writer_mode(MOLDEN_ORBITALS, per_frame=True)
    return prepare_wavefunction(
        frame,
        MOLDEN_ORBITALS,
        occupied_only,
        layout=_layout,
        validate=_validate_molden,
        writer=_molden,
        extra_hint="For coordinates alone, use structure_only=True without occupied_only.",
    )


def _layout(basis: GaussianBasis) -> BasisLayout:
    for fn in basis.functions:
        if fn.angular_momentum > 4:
            raise ValueError(f"Molden cannot represent angular momentum {fn.angular_momentum}")
    return plan_basis(basis)


def molden_shells(basis: BasisLayout, coefficients: np.ndarray) -> list[Shell]:
    if not basis.primitives:
        shells = list(contracted_shells(basis, coefficients))
        # Molden flags are global per degree. A Cartesian shell can span
        # the pure one of the same degree, so convert just those conflicts.
        cartesian = {s.degree for s in shells if not s.pure}
        for shell in shells:
            if shell.pure and shell.degree in cartesian:
                shell.coefficients = shell.coefficients @ normalized_cartesian_transform(
                    shell.degree
                )
                shell.pure = False
        return shells

    # Without the original contractions, form a complete, uncontracted
    # Cartesian shell at each center/exponent and sum repeated monomials.
    centers, _, alpha, matrix = primitive_columns(basis, coefficients)
    grouped: dict[tuple[int, int, float], Shell] = {}
    for i, (_, xyz, _) in enumerate(basis.primitives):
        degree = sum(xyz)
        order = cartesian_order(degree)
        key = (int(centers[i]), degree, float(alpha[i]))
        if key not in grouped:
            grouped[key] = Shell(
                key[0],
                degree,
                False,
                alpha[i : i + 1],
                np.ones(1),
                np.zeros((len(matrix), len(order))),
            )
        shell = grouped[key]
        shell.coefficients[:, order.index(xyz)] += matrix[:, i] / primitive_norm(
            shell.exponents, xyz
        )
    return sorted(grouped.values(), key=lambda shell: (shell.center, shell.degree))


def _validate_molden(data: OrbitalData) -> None:
    for charge, number in zip(data.charges, data.atoms, strict=True):
        if not float(charge).is_integer() or not 0 <= charge <= number:
            raise ValueError("Molden requires integer effective nuclear charges")
    if data.symmetries:
        for index in data.indices():
            symmetry = data.symmetries[index]
            if symmetry and any(c in symmetry for c in "\n\r[]="):
                raise ValueError("Invalid Molden orbital symmetry label")


def _molden(data: OrbitalData) -> str:
    shells = molden_shells(data.basis, data.coefficients)
    out = StringIO()
    title = data.title.render()
    if "alpha" in data.spins and "beta" not in data.spins:
        title += " alpha-only"
    out.write(f"[Molden Format]\n[Title]\n{title}\n[Atoms] AU\n")
    cores = []
    coordinates = data.centers.coordinates()
    for i, atom in enumerate(data.atoms):
        symbol = pt.GetElementSymbol(atom)
        charge = float(data.charges[i])
        xyz = " ".join(f"{v: .16e}" for v in coordinates[i])
        out.write(f"{symbol:<2} {i + 1:5d} {int(charge):3d} {xyz}\n")
        if charge != data.atoms[i]:
            cores.append(f"{i + 1} : {data.atoms[i] - int(charge)}\n")

    out.write("[GTO]\n")
    center = None
    for shell in shells:
        if shell.center != center:
            if center is not None:
                out.write("\n")
            center = shell.center
            out.write(f"{center + 1} 0\n")
        out.write(f" {ANGULAR[shell.degree]} {len(shell.exponents)} {shell.scale:.16g}\n")
        for alpha, weight in zip(shell.exponents, shell.weights, strict=True):
            out.write(f"  {alpha:.16e} {weight: .16e}\n")
    out.write("\n")
    pure = {s.degree for s in shells if s.pure}
    if 2 in pure and not any(s.degree == 3 for s in shells):
        out.write("[5D]\n")
    elif 2 in pure:
        out.write("[5D7F]\n" if 3 in pure else "[5D10F]\n")
    elif 3 in pure:
        out.write("[7F]\n")
    if 4 in pure:
        out.write("[9G]\n")
    if cores:
        out.write("[core]\n")
        out.writelines(cores)
    out.write("[MO]\n")
    matrix = np.hstack([shell.coefficients for shell in shells])
    # All orbitals share the same column numbers. Reuse those labels and
    # bound the temporary coefficient list even for very large bases.
    step = 512
    columns = matrix.shape[1]
    blocks = [
        (start, "".join(f" {j + 1:5d} % .16e\n" for j in range(start, min(start + step, columns))))
        for start in range(0, columns, step)
    ]
    # Spatial orbitals use Alpha and their full occupation. In a mixed
    # spin expansion a shared orbital contributes equally to both sets.
    resolved = any(spin != "alpha_beta" for spin in data.spins)
    for channel in ("alpha", "beta") if resolved else ("alpha",):
        for i in range(data.count):
            spin = data.spins[i] if data.spins else "alpha_beta"
            if spin not in (channel, "alpha_beta"):
                continue
            occ = data.occupations[i] / (2 if resolved and spin == "alpha_beta" else 1)
            symmetry = (data.symmetries[i] if data.symmetries else None) or "A"
            out.write(f" Sym= {symmetry}\n Ene= {data.energies[i]:.16e}\n")
            out.write(f" Spin= {channel.title()}\n Occup= {occ:.16g}\n")
            for start, pattern in blocks:
                out.write(pattern % tuple(matrix[i, start : start + step].tolist()))
    return out.getvalue()
