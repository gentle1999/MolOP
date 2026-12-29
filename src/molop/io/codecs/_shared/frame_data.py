"""Read the fields needed by an output format from a frame-like object."""

from __future__ import annotations

from collections.abc import Iterable, Iterator, Mapping, Sequence, Set
from dataclasses import dataclass
from typing import Any, cast

import numpy as np
from pint.facets.plain import PlainQuantity

from molop.io.base_models.data_classes.comments import CommentContainer, CommentKind
from molop.io.base_models.data_classes.periodic_cell import _triples
from molop.io.codecs._export.prepared import note_array_view
from molop.io.codecs._shared.export_diagnostics import StoredFields
from molop.structure.utils import ATOMIC_NUMBERS, MAX_ATOMIC_NUMBER, atomic_number
from molop.unit import atom_ureg
from molop.utils.arrays import all_finite, iter_array_chunks
from molop.utils.types import PintArrayNx3


def frame_fields(source: object, names: Iterable[str]) -> dict[str, Any]:
    """Read each requested attribute once, leaving absent values to the target."""
    return {name: value for name in names if (value := getattr(source, name, None)) is not None}


@dataclass(frozen=True, slots=True, eq=False)
class _AtomNumbers(Sequence[int]):
    """Expose a validated element column as Python integers when the writer reads it."""

    values: Sequence[Any] | np.ndarray

    def __len__(self) -> int:
        return len(self.values)

    @staticmethod
    def _number(value: Any) -> int:
        return ATOMIC_NUMBERS[value] if isinstance(value, str) else int(value)

    def __iter__(self) -> Iterator[int]:
        return map(self._number, self.values)

    def __getitem__(self, index: Any) -> Any:
        if isinstance(index, slice):
            return _AtomNumbers(self.values[index])
        return self._number(self.values[index])


def atom_paths(source: StoredFields, paths: frozenset[str]) -> frozenset[str]:
    """The symbol column is only consulted if atomic numbers are absent."""
    if getattr(source, "atoms", None) is not None:
        return paths - {"atom_symbols"}
    return paths


def first_comment_paths(
    comments: CommentContainer, kind: CommentKind
) -> tuple[frozenset[str], str | None]:
    """Select the same first matching row as CommentContainer.first_text."""
    rows = getattr(StoredFields(comments), "items", None)
    if not isinstance(rows, (list, tuple)):
        return frozenset({"comments"}), None
    for index, row in enumerate(map(StoredFields, rows)):
        current = getattr(row, "kind", None)
        if current is None:
            return frozenset({"comments"}), None
        if current == kind:
            return frozenset({f"comments.items.{index}.text"}), getattr(row, "text", None)
    return frozenset(), ""


def frame_atom_sequence(source: object) -> Sequence[int]:
    """Borrow an ordered sequence of atomic numbers, converting symbols as needed."""
    atoms = getattr(source, "atoms", None)
    if atoms is None:
        atoms = getattr(source, "atom_symbols", None)
    if atoms is None:
        return []
    if isinstance(atoms, (str, bytes, Set, Mapping)):
        raise ValueError("Expected an ordered sequence of atoms")
    if isinstance(atoms, np.ndarray):
        note_array_view(atoms)
        if atoms.ndim == 1 and atoms.dtype.kind in "iu" and not np.ma.is_masked(atoms):
            for block in iter_array_chunks(atoms):
                if block.min() < 0 or block.max() > MAX_ATOMIC_NUMBER:
                    for number in block:
                        atomic_number(number)
            return _AtomNumbers(atoms)
    elif isinstance(atoms, (list, tuple)):
        if all(type(atom) is int and 0 <= atom <= MAX_ATOMIC_NUMBER for atom in atoms):
            return atoms
    else:
        # A one-shot iterable cannot be retained after validation.
        return [atomic_number(atom) for atom in atoms]
    for atom in atoms:
        atomic_number(atom)
    return _AtomNumbers(atoms)


def frame_atoms(source: object) -> list[int]:
    """Resolve atomic numbers for writers and models requiring lists."""
    atoms = frame_atom_sequence(source)
    return atoms if isinstance(atoms, list) else list(atoms)


def cartesian_positions(coords: Any) -> PintArrayNx3:
    """Return an Å quantity, borrowing already compatible coordinate arrays."""
    positions = _triples(coords)
    if positions.ndim != 2:
        raise ValueError("Expected Cartesian coordinates with shape (N, 3)")
    return cast(PintArrayNx3, atom_ureg.Quantity(positions, "angstrom"))


def borrowed_cartesian_positions(coords: Any) -> PintArrayNx3:
    """Validate Cartesian lengths in Å while keeping the input array in its own units."""
    if not isinstance(coords, PlainQuantity) or str(coords.units) == "angstrom":
        positions = _triples(coords, preserve_dtype=True)
        if positions.ndim != 2:
            raise ValueError("Expected Cartesian coordinates with shape (N, 3)")
        note_array_view(positions)
        return cast(PintArrayNx3, atom_ureg.Quantity(positions, "angstrom"))
    if not coords.check("[length]"):
        raise ValueError("Expected coordinates compatible with angstrom")
    raw = coords.magnitude
    positions = np.asarray(raw)
    note_array_view(positions)
    if positions.ndim != 2 or positions.shape[1] != 3:
        raise ValueError("Expected Cartesian coordinates with shape (N, 3)")
    if positions.dtype.kind not in "iuf" or np.ma.is_masked(raw):
        raise ValueError("Expected finite real coordinates")
    # A value finite in its original units can overflow when converted.
    # Pint operates on one bounded view at a time, including for strided inputs.
    with np.errstate(over="ignore", invalid="ignore"):
        for chunk in iter_array_chunks(positions):
            converted = type(coords)(chunk, coords.units).m_as("angstrom")
            if not all_finite(np.asarray(converted, dtype=float)):
                raise ValueError("Expected finite real coordinates")
    return cast(PintArrayNx3, type(coords)(positions, coords.units))
