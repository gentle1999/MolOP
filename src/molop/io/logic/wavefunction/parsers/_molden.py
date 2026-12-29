"""Molden geometry, basis, orbital and normal-mode sections."""

from __future__ import annotations

from collections.abc import Iterable, Iterator
from enum import Enum, auto
from typing import Any

import numpy as np

from molop.io.base_models.DataClasses import GaussianBasis, Vibrations
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.base_models.source import LocatedSourceSegment, LocatedTextBlock
from molop.io.codec_exceptions import FormatMismatchError
from molop.io.logic.coords.parsers._coords_file_extractors import locate_xyz_frames
from molop.io.logic.wavefunction._gaussian import primitive_norm
from molop.io.logic.wavefunction.parsers._common import (
    EXPORT_TITLE,
    atomic_number,
    export_flags,
    export_state,
    integer,
    number,
    orbital_fields,
)
from molop.io.logic.wavefunction.parsers._molden_basis import extract_basis, extract_wavefunction
from molop.io.logic.wavefunction.parsers._molden_constants import (
    MOLDEN_GEOMETRY_TITLE,
    MOLDEN_VIBRATIONS_TITLE,
)
from molop.unit import atom_ureg


_HEADER = MolOPPattern(content_pattern=r"(?i)^\s*\[\s*molden\s+format\s*\]")
_SECTION = MolOPPattern(
    content_pattern=r"^[ \t]*\[(?P<name>[^]\r\n]+)\](?P<unit>[^\r\n]*)",
    content_repeat=0,
)


def check_molden(text: str) -> None:
    if not _HEADER.match(text[:1024].lstrip("\ufeff")):
        raise FormatMismatchError("Missing [Molden Format] header")


def _sections(text: str) -> Iterator[tuple[str, str, slice]]:
    markers = iter(_SECTION.find_iter(text) or ())
    marker = next(markers, None)
    header_seen = False
    while marker is not None:
        name = "".join(marker["name"].lower().split())
        if name == "moldenformat":
            if header_seen:
                raise ValueError("Multiple [Molden Format] headers in one file")
            header_seen = True
        unit = marker["unit"].strip().strip("()").lower()
        start = marker.end()
        marker = next(markers, None)
        if name == "geometries" and unit == "xyz":
            # The line immediately after an XYZ count is an unrestricted comment.
            while marker is not None:
                end = marker.start() - 1
                previous = text[text.rfind("\n", start, end) + 1 : end].strip()
                if not previous.removeprefix("+").isdecimal():
                    break
                marker = next(markers, None)
        yield name, unit, slice(start, marker.start() if marker is not None else len(text))


def molden_segments(text: str) -> tuple[LocatedSourceSegment, ...]:
    """Keep orbital files intact. Each XYZ trajectory has its own source segment."""
    whole = LocatedTextBlock(0, len(text))
    geometries = []
    for name, unit, block in _sections(text):
        if name in {"atoms", "fr-coord", "gto", "mo"}:
            return (LocatedSourceSegment(segment=whole, frames=(whole,)),)
        if name == "geometries" and unit == "xyz":
            geometries.append(block)
    if not geometries:
        return (LocatedSourceSegment(segment=whole, frames=(whole,)),)
    segments = []
    for geometry in geometries:
        frames = tuple(
            LocatedTextBlock(geometry.start + frame.start_char, geometry.start + frame.end_char)
            for frame in locate_xyz_frames(text[geometry])
        )
        segments.append(
            LocatedSourceSegment(
                segment=LocatedTextBlock(frames[0].start_char, frames[-1].end_char), frames=frames
            )
        )
    return tuple(segments)


def _geometry(text: str, unit: str, *, indexed: bool) -> tuple[list[int], Any, list[float]]:
    atoms: list[int] = []
    charges, xyz = [], []
    if unit not in {"au", "a.u.", "bohr", "angs", "ang", "angstrom", "angstroms"}:
        raise ValueError(f"Unknown Molden coordinate unit {unit!r}")
    for line in text.splitlines():
        tokens = line.split()
        if not tokens:
            continue
        if len(tokens) != (6 if indexed else 4):
            raise ValueError(f"Invalid Molden coordinate row {line!r}")
        if indexed and integer(tokens[1]) != len(atoms) + 1:
            raise ValueError("Molden atom indices must be sequential from 1")
        # tblite puts the valence charge in the Z column. Use the element
        # label for atom identity and keep the printed charge independently.
        atoms.append(atomic_number(tokens[0]))
        charges.append(number(tokens[2]) if indexed else float(atoms[-1]))
        if not 0 <= charges[-1] <= atoms[-1]:
            raise ValueError("Invalid Molden effective charge")
        xyz.append([number(value) for value in tokens[-3:]])
    if not atoms:
        raise ValueError("Empty Molden geometry")
    length = atom_ureg.bohr if unit in {"au", "a.u.", "bohr"} else atom_ureg.angstrom
    return atoms, (np.asarray(xyz) * length).to(atom_ureg.angstrom), charges


def _effective_charges(sections: dict[str, str], atoms: list[int], charges: list[float]) -> bool:
    """Apply explicit core replacements once, leaving the atom identity intact."""
    assigned: set[int] = set()
    for name in ("core", "pseudo"):
        for line in sections.get(name, "").splitlines():
            row = line.replace(":", " ").split()
            if not row:
                continue
            if name == "pseudo" and len(row) == 3:
                row = row[1:]
            if len(row) != 2:
                raise ValueError(f"Invalid Molden [{name}] assignment")
            label, raw = row
            if label.isdecimal():
                indices = [integer(label) - 1]
            else:
                element = atomic_number(label)
                indices = [i for i, atom in enumerate(atoms) if atom == element]
            if not indices:
                raise ValueError(f"Unknown Molden [{name}] center")
            for index in indices:
                if index < 0 or index >= len(atoms) or index in assigned:
                    raise ValueError(f"Invalid or repeated Molden [{name}] center")
                charge = number(raw)
                if name == "core":
                    charge = atoms[index] - charge
                if not 0 <= charge <= atoms[index]:
                    raise ValueError("Invalid Molden effective charge")
                charges[index] = charge
                assigned.add(index)
    return bool(assigned) or charges != atoms


def _vibrations(sections: dict[str, str], atom_count: int, flags: set[str]) -> Vibrations:
    # Other programs may only report frequencies. MolOP's vibration title
    # promises a complete table, even when the original modes had no numbers.
    if flags and "fr-norm-coord" not in sections:
        raise ValueError("Missing Molden [FR-NORM-COORD] in a MolOP vibration export")
    frequencies = [number(token) for token in sections.get("freq", "").split()]
    if not frequencies or len(frequencies) > 3 * atom_count:
        raise ValueError("Missing or inconsistent Molden frequencies")
    values: dict[str, Any] = {
        "frequencies": np.asarray(frequencies) * atom_ureg.cm_1,
        "orientation": "source",
    }
    if "int" in sections:
        rows = [
            [number(value) for value in line.split()]
            for line in sections["int"].splitlines()
            if line.strip()
        ]
        if len(rows) != len(frequencies) or {len(row) for row in rows} not in ({1}, {2}):
            raise ValueError("Molden [INT] must have one IR and optional Raman value per frequency")
        values["IR_intensities"] = np.asarray(rows)[:, 0] * atom_ureg.Unit("km/mol")
        if len(rows[0]) == 2:
            values["raman_activities"] = np.asarray(rows)[:, 1] * atom_ureg.Unit("angstrom**4/amu")
    if "fr-norm-coord" in sections:
        lines = iter(
            line.split() for line in sections["fr-norm-coord"].splitlines() if line.strip()
        )
        indices, modes = [], []
        for header in lines:
            if len(header) != 2 or header[0].lower() != "vibration":
                raise ValueError("Expected Molden vibration number")
            indices.append(integer(header[1]))
            mode = []
            for _ in range(atom_count):
                row = next(lines, [])
                if len(row) != 3:
                    raise ValueError("Incomplete Molden normal coordinate")
                mode.append([number(value) for value in row])
            modes.append(np.asarray(mode) * atom_ureg.bohr)
        if len(modes) != len(frequencies):
            raise ValueError("Molden normal modes must match frequencies")
        if "unnumbered" in flags and indices != list(range(1, len(modes) + 1)):
            raise ValueError("Invalid generated Molden vibration numbers")
        values.update(
            vibration_modes=modes,
            source_mode_indices=[None] * len(indices) if "unnumbered" in flags else indices,
            normalization="unknown" if "normalization-unknown" in flags else "source_program",
            mass_weighting="not_mass_weighted" if "not-mass-weighted" in flags else "unknown",
        )
    return Vibrations.model_validate(values)


def _embedded_normalization(basis: GaussianBasis) -> bool:
    """Recognize xTB's empty-title Molden convention from its first s contraction."""
    fn = basis.functions[0]
    if fn.angular_momentum or not 2 <= fn.primitive_count <= 32:
        return False
    alpha = basis.exponents.m_as("bohr**-2")[fn.primitive_slice]
    weights = basis.contraction_coefficients[fn.primitive_slice]
    overlap = (2 * np.sqrt(alpha[:, None] * alpha) / (alpha[:, None] + alpha)) ** 1.5
    normalized = weights / primitive_norm(alpha, (0, 0, 0))
    return bool(
        abs(normalized @ overlap @ normalized - 1) < 1e-7
        and abs(weights @ overlap @ weights - 1) > 1e-4
    )


class MoldenParsePhase(Enum):
    STRUCTURE = auto()
    BASIS = auto()
    ORBITALS = auto()
    VIBRATIONS = auto()
    DONE = auto()


def _run_structure_phase(sections: dict[str, str], unit: str) -> tuple[list[int], Any, list[float]]:
    if "atoms" in sections:
        atoms, coords, charges = _geometry(sections["atoms"], unit, indexed=True)
        if "fr-coord" in sections:
            other_atoms, other_coords, _ = _geometry(sections["fr-coord"], "au", indexed=False)
            if other_atoms != atoms or not np.allclose(
                coords.magnitude, other_coords.magnitude, atol=1e-4, rtol=0
            ):
                raise ValueError("Molden [FR-COORD] differs from [Atoms]")
    elif "fr-coord" in sections:
        atoms, coords, charges = _geometry(sections["fr-coord"], "au", indexed=False)
    else:
        raise ValueError("Missing Molden [Atoms] or [FR-COORD] geometry")
    return atoms, coords, charges


def _run_basis_phase(sections: dict[str, str], n_atoms: int, title: str) -> GaussianBasis:
    basis = extract_basis(sections["gto"], sections, n_atoms)
    if "orca_2mkl" in title:
        basis.spherical_phase = "orca"
        basis.normalization = "included_in_contraction_coefficients"
    elif "tblite output" in title or (
        not title and "title" in sections and _embedded_normalization(basis)
    ):
        basis.normalization = "included_in_contraction_coefficients"
    elif "pyscf" in title or title.startswith(EXPORT_TITLE.lower()):
        basis.normalization = "normalized_primitives"
    return basis


def _run_orbitals_phase(
    basis: GaussianBasis,
    sections: dict[str, str],
    mo_blocks: Iterable[str],
    atoms: list[int],
    charges: list[float],
    title: str,
) -> dict[str, Any]:
    effective = _effective_charges(sections, atoms, charges)
    exported = title.startswith(EXPORT_TITLE.lower())
    flags = export_flags(title)
    wf = extract_wavefunction(basis, charges, mo_blocks)
    if "natural" in flags:
        wf.orbital_kind = "natural"
    if "no-mo-energy" in flags:
        wf.energies = None
    if "alpha-only" in flags:
        wf.spin_resolved = True
    # In particular, native xTB writes Z but omits core electrons.
    # A complete, explicitly identified light-element all-electron export
    # or a file with effective nuclear charges supports electron counting.
    complete = wf.n_orbitals == basis.n_functions * (2 if wf.spin_resolved else 1)
    all_electron = max(atoms) <= 2 or (
        max(atoms) <= 18 and ("orca_2mkl" in title or "pyscf" in title or exported)
    )
    return orbital_fields(
        wf, effective_charges=effective or (complete and all_electron), flags=flags
    )


def extract_molden(text: str, *, structure_only: bool) -> dict[str, Any]:
    check_molden(text)
    sections: dict[str, str] = {}
    mo_blocks: list[slice] = []
    unit = ""
    for name, suffix, block in _sections(text):
        if structure_only and name not in {"atoms", "fr-coord", "title", "moldenformat"}:
            continue
        if name == "mo":
            mo_blocks.append(block)
            continue
        if (
            name in {"atoms", "fr-coord", "gto", "freq", "int", "fr-norm-coord", "core", "pseudo"}
            and name in sections
        ):
            raise ValueError(f"Duplicate Molden [{name}] section")
        if name == "atoms":
            unit = suffix
        sections[name] = text[block]
    title = (sections.get("title", "") + sections.get("moldenformat", "")).strip().lower()
    vibration_flags = export_flags(title, MOLDEN_VIBRATIONS_TITLE)
    fields: dict[str, Any] = {}
    atoms: list[int] = []
    charges: list[float] = []
    basis = None
    phase = MoldenParsePhase.STRUCTURE
    while phase is not MoldenParsePhase.DONE:
        if phase is MoldenParsePhase.STRUCTURE:
            atoms, coords, charges = _run_structure_phase(sections, unit)
            fields.update(atoms=atoms, coords=coords)
            if "gto" not in sections and not mo_blocks:
                fields.update(
                    export_state(vibration_flags or export_flags(title, MOLDEN_GEOMETRY_TITLE))
                )
            if structure_only:
                fields.update(export_state(export_flags(title)))
            phase = MoldenParsePhase.DONE if structure_only else MoldenParsePhase.BASIS
        elif phase is MoldenParsePhase.BASIS:
            if "sto" in sections:
                raise ValueError("Slater-type Molden basis functions are unsupported")
            if "gto" in sections:
                basis = _run_basis_phase(sections, len(atoms), title)
                phase = MoldenParsePhase.ORBITALS
            elif mo_blocks:
                raise ValueError("Molden [MO] needs a [GTO] basis to identify its columns")
            else:
                phase = MoldenParsePhase.VIBRATIONS
        elif phase is MoldenParsePhase.ORBITALS:
            assert basis is not None
            fields.update(
                _run_orbitals_phase(
                    basis, sections, (text[block] for block in mo_blocks), atoms, charges, title
                )
            )
            phase = MoldenParsePhase.VIBRATIONS
        elif phase is MoldenParsePhase.VIBRATIONS:
            if sections.keys() & {"freq", "fr-norm-coord", "int"}:
                fields["vibrations"] = _vibrations(sections, len(atoms), vibration_flags)
            phase = MoldenParsePhase.DONE
        else:
            raise AssertionError(f"Unexpected Molden phase {phase!r}")
    return fields
