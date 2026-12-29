"""Bound the cost of numeric validation and keep input ownership explicit."""

from types import SimpleNamespace

import numpy as np
import pytest

from molop.config import molopconfig
from molop.io.base_models.Molecule import Molecule
from molop.io.codecs._shared.frame_data import borrowed_cartesian_positions, frame_atom_sequence
from molop.io.codecs._shared.writer_helpers import clone_frame
from molop.io.logic.qchem.input.frame_models.QChemInpFileFrame import QChemInpFileFrameMemory
from molop.unit import atom_ureg
from molop.utils.arrays import all_finite, arrays_equal, iter_array_chunks, iter_array_pairs


@pytest.mark.parametrize("layout", ["reversed", "transposed", "broadcast", "strided"])
def test_chunk_validation_visits_every_value_in_bounded_blocks(layout):
    raw = np.arange(173 * 241 * 9, dtype=float).reshape(173, 241, 9)
    arrays = {
        "reversed": raw[::-1, :, ::-1],
        "transposed": raw.transpose(2, 0, 1),
        "broadcast": np.broadcast_to(raw[0], raw.shape),
        "strided": raw[::2, ::2, 1:],
    }
    values = arrays[layout]
    values.flags.writeable = False
    count = 0
    for chunk in iter_array_chunks(values):
        assert chunk.ndim == 1 and not chunk.flags.writeable
        assert 0 < chunk.size <= 65_536
        count += chunk.size
    assert count == values.size
    ordered = np.array(values, order="C", copy=True)
    assert arrays_equal(ordered, values)
    sizes = [a.size for a, b in iter_array_pairs(ordered, values) if a.shape == b.shape]
    assert sum(sizes) == count and max(sizes) <= 65_536
    ordered[-1, -1, -1] += 1
    assert not arrays_equal(ordered, values)
    assert all_finite(values)
    raw[:] = np.inf
    assert not all_finite(values)


def test_chunk_checks_stop_at_first_invalid_block(monkeypatch):
    values = np.zeros(3 * 65_536 + 7)
    finite = np.isfinite
    checked = []

    def inspect(block):
        checked.append(block.size)
        return finite(block)

    monkeypatch.setattr(np, "isfinite", inspect)
    values[0] = np.nan
    assert not all_finite(values) and checked == [65_536]
    checked.clear()
    values[0] = 0
    values[-1] = -np.inf
    assert not all_finite(values) and checked == [65_536] * 3 + [7]


def test_empty_and_mismatched_arrays():
    empty = np.empty((0, 3))
    assert all_finite(empty) and arrays_equal(empty, empty)
    assert list(iter_array_chunks(empty)) == []
    assert not arrays_equal(empty, empty.T)
    with pytest.raises(ValueError, match="identical shapes"):
        list(iter_array_pairs(empty, empty.T))


@pytest.mark.parametrize("unit", ["angstrom", "bohr", "nanometer"])
@pytest.mark.parametrize("dtype", [np.float32, np.float64, np.int32])
def test_read_only_model_projection_borrows_verified_fields(monkeypatch, unit, dtype):
    monkeypatch.setattr(molopconfig, "force_unit_transform", True)
    values = np.arange(18, dtype=dtype).reshape(3, 6).T[::2]
    values.flags.writeable = False
    source = SimpleNamespace(
        atoms=[8, 1, 1], coords=atom_ureg.Quantity(values, unit), charge=0, multiplicity=1
    )
    plan_frame = clone_frame(
        source,
        QChemInpFileFrameMemory,
        target="qcheminp",
        options={"method": "HF", "basis_set": "sto-3g", "task": "sp"},
        defer_graph=True,
    )
    assert plan_frame.atoms is source.atoms
    assert np.shares_memory(plan_frame.coords.m, values)
    assert plan_frame.coords.units == source.coords.units
    assert not plan_frame.coords.m.flags.writeable
    assert plan_frame._structure_state_signature is None
    # Ordinary models own their geometry and must still track independent edits.
    owned = Molecule.model_validate(vars(source))
    assert not np.shares_memory(owned.coords.m, values)
    assert owned.atoms is not source.atoms
    owned.coords.m[0, 0] = 42
    assert source.coords.m[0, 0] == 0


@pytest.mark.parametrize("atoms", [np.array([8, 1, 1]), ["O", "H", "H"], np.array(["O", "H", "H"])])
def test_borrowed_element_column_resolves_python_integers_on_demand(atoms):
    column = frame_atom_sequence(SimpleNamespace(atoms=atoms))
    assert list(column) == [8, 1, 1]
    assert type(column[0]) is int
    assert list(column[::-1]) == [1, 1, 8]
    atoms[0] = 6 if isinstance(atoms, np.ndarray) and atoms.dtype.kind == "i" else "C"
    assert column[0] == 6


def test_borrowed_atom_numbers_check_tail_and_preserve_one_shot_iterables():
    numbers = np.ones(65_539, dtype=np.uint8)[::-1]
    numbers[-1] = 119
    with pytest.raises(ValueError, match="atomic number"):
        frame_atom_sequence(SimpleNamespace(atoms=numbers))
    atoms = frame_atom_sequence(SimpleNamespace(atom_symbols=iter(["O", "H", "H"])))
    assert list(atoms) == list(atoms) == [8, 1, 1]


def test_foreign_units_reject_overflow_and_bad_data_in_last_chunk():
    values = np.zeros((24_000, 3))
    values[-1, 2] = np.finfo(float).max
    with pytest.raises(ValueError, match="finite"):
        borrowed_cartesian_positions(atom_ureg.Quantity(values, "meter"))
    values[-1, 2] = np.nan
    with pytest.raises(ValueError, match="finite"):
        borrowed_cartesian_positions(atom_ureg.Quantity(values, "bohr"))
    with pytest.raises(ValueError, match="compatible"):
        borrowed_cartesian_positions(atom_ureg.Quantity(values, "second"))


def test_alignment_reads_one_current_snapshot_and_detects_later_alias_edits(monkeypatch):
    frame = Molecule(
        atoms=[1, 1],
        coords=atom_ureg.Quantity([[0, 0, 0], [0, 0, 0.74]], "angstrom"),
        bonds=[(0, 1, 1, 0)],
        formal_charges=[0, 0],
        formal_num_radicals=[0, 0],
    )
    calls = 0
    original = Molecule._structure_state

    def observe(self):
        nonlocal calls
        calls += 1
        return original(self)

    monkeypatch.setattr(Molecule, "_structure_state", observe)
    frame.validate_atom_alignment()
    assert calls == 1
    np.asarray(frame.coords.m)[1, 2] = 8
    frame.validate_atom_alignment()
    assert not frame.bonds and not frame.formal_charges and not frame.formal_num_radicals


def test_topology_reads_reuse_coordinate_bytes_but_detect_untracked_edits():
    count = 24_000
    coords = np.arange(3 * count, dtype=float).reshape(3, count).T
    frame = Molecule(
        atoms=[2] * count,
        coords=atom_ureg.Quantity(coords, "angstrom"),
        formal_charges=[0] * count,
        formal_num_radicals=[0] * count,
        bonds=[],
    )
    assert frame.topology_reconstruction_status == "provided"
    original = frame._structure_state_signature
    current = frame._structure_state()
    assert current[0][1][3] is original[0][1][3]
    assert current[0][0] is original[0][0]
    assert current[1][1] is original[1][1]
    # A plain NumPy alias bypasses the tracked array's setter.
    np.asarray(frame.coords.m)[-1, -1] += 1
    assert frame.topology_reconstruction_status is None
    assert frame._structure_state_signature[0][1][3] != original[0][1][3]
