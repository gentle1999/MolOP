"""Native export counters follow writes through views without copying their data."""

from __future__ import annotations

import pickle
from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest

from molop import AutoFileParser, PeriodicCell
from molop.io.base_models._export_tracking import revision_of
from molop.io.base_models.DataClasses import ScalarGrid, Vibrations
from molop.io.base_models.Molecule import Molecule
from molop.unit import atom_ureg


DATA = Path(__file__).parent / "test_files"


def _grid(values=None):
    return ScalarGrid(
        origin=np.zeros(3),
        axes=np.eye(3),
        values=np.arange(24.0).reshape(2, 3, 4) if values is None else values,
    )


@pytest.mark.parametrize(
    "write",
    [
        lambda a: a.__setitem__((0, 0), 4),
        lambda a: a.flat.__setitem__(0, 4),
        lambda a: setattr(a, "real", 4),
        lambda a: a.fill(4),
        lambda a: a.put([2], 4),
        lambda a: a.sort(),
        lambda a: a.partition(1),
        lambda a: a.byteswap(inplace=True),
        lambda a: np.add(a, 1, out=a),
        lambda a: np.add.at(a, (1, 0), 4),
        lambda a: np.copyto(a, 4),
        lambda a: np.fill_diagonal(a, 4),
        lambda a: np.putmask(a, a > 0, 4),
        lambda a: np.place(a, a > 0, 4),
        lambda a: np.put_along_axis(a, np.zeros((1, a.shape[1]), dtype=int), 4, axis=0),
    ],
)
def test_grid_views_share_a_counter_across_noncontiguous_writes(write):
    storage = np.arange(48.0).reshape(4, 3, 4)
    grid = _grid(storage[::2, :, ::-1])
    view = grid.values.T[:, ::-1, 0]
    assert np.shares_memory(view, storage)
    np.testing.assert_array_equal(view.flat < 8, np.asarray(view).flat < 8)
    np.testing.assert_array_equal(view.flat == 1, np.asarray(view).flat == 1)
    assert revision_of(storage) is None
    assert revision_of(view) == revision_of(grid.values) == 0
    write(view)
    assert revision_of(view) == revision_of(grid.values) > 0


def test_readonly_and_independent_arrays_do_not_advance_the_source():
    raw = np.arange(24.0).reshape(2, 3, 4)
    raw.flags.writeable = False
    values = _grid(raw).values
    with pytest.raises(ValueError):
        values[0] = 4
    for result in (
        values.copy(),
        values.flatten(),
        values[[1, 0]],
        values.astype(np.float32),
        values + 1,
        np.zeros_like(values),
    ):
        np.copyto(result, 0)
        assert revision_of(result) > 0
        assert not np.shares_memory(values, result)
    assert revision_of(values) == 0


def test_ufunc_errors_after_writes_invalidate_only_the_destination():
    source = _grid().values + 1
    destination = np.zeros_like(source)
    with np.errstate(divide="raise"), pytest.raises(FloatingPointError):
        np.divide(source, 0, out=destination)
    assert np.isinf(destination).all()
    assert revision_of(source) == 0
    assert revision_of(destination) > 0


def test_shared_grid_fields_keep_counters_through_validation_and_replacement():
    grid = _grid()
    validated = ScalarGrid.model_validate(grid)
    shallow = grid.model_copy()
    for name in ("origin", "axes", "values"):
        original = getattr(grid, name)
        for copy in (validated, shallow):
            alias = getattr(copy, name)
            data = getattr(alias, "magnitude", alias)
            data.flat[0] += 2
            assert revision_of(alias) == revision_of(original) > 0
    raw = np.zeros_like(np.asarray(grid.values))
    for replaced in (grid.model_copy(update={"values": raw}), grid):
        if replaced is grid:
            replaced.values = raw
        assert np.shares_memory(replaced.values, raw)
        assert revision_of(replaced.values) == 0
        replaced.values.flat[-1] = 1
        assert revision_of(replaced.values) == 1


@pytest.mark.parametrize("restore", [deepcopy, lambda obj: pickle.loads(pickle.dumps(obj))])
def test_cloning_and_pickle_rebind_coordinates_and_orbital_data(restore):
    source = AutoFileParser(DATA / "pyscf/water.molden")[0]
    copy = restore(source)
    for item in (source, copy):
        assert revision_of(item.coords) == revision_of(item.atoms) == 0
        assert revision_of(item.wavefunction.coefficients) == 0
        assert revision_of(item.wavefunction.basis.exponents) == 0
    assert source.format_transform("wfn") == copy.format_transform("wfn")
    copy.coords[0, 2] = 1 * atom_ureg.bohr
    copy.atoms.reverse()
    copy.wavefunction.coefficients[:, 0] += 1
    copy.wavefunction.basis.exponents.m[-1] *= 2
    for item, expected in ((source, False), (copy, True)):
        assert (revision_of(item.coords) > 0) is expected
        assert (revision_of(item.atoms) > 0) is expected
        assert (revision_of(item.wavefunction.coefficients) > 0) is expected
        assert (revision_of(item.wavefunction.basis.exponents) > 0) is expected


def test_mutable_containers_track_new_matrices_and_mode_replacements():
    source = AutoFileParser(DATA / "pyscf/water.molden")[0]
    wf = source.wavefunction
    matrix = np.eye(wf.n_functions)
    wf.density_matrices["total"] = matrix
    wf.density_matrices.update(spin=matrix.copy())
    assert np.shares_memory(wf.density_matrices["total"], matrix)
    for array in wf.density_matrices.values():
        assert revision_of(array) == 0
        array.T[0, 0] = 0
        assert revision_of(array) == 1
    modes = Vibrations().vibration_modes
    mode = np.eye(3) * atom_ureg.angstrom
    modes.append(mode)
    modes[0] = mode.copy()
    modes[1:] = [mode]
    assert revision_of(mode) is None  # No mutation of the caller's quantity.
    for quantity in modes:
        assert revision_of(quantity) == 0
        quantity[:2].m[1] = 0
        assert revision_of(quantity) == 1


def test_reader_row_views_invalidate_the_corresponding_source_array():
    frame = AutoFileParser(DATA / "pyscf/water.molden")[0]
    matrix = frame.wavefunction.coefficients
    row = frame.molecular_orbitals.coefficients[0]
    assert np.shares_memory(row, matrix)
    row[0] *= -1
    assert revision_of(row) == revision_of(matrix) == 1

    vibrations = AutoFileParser(DATA / "orca/H2O_hess_orca.hess")[0].vibrations
    mode = vibrations[0].vibration_mode
    mode.m[0, 0] += 1
    assert revision_of(mode) == revision_of(vibrations.vibration_modes[0]) == 1


def test_periodic_cell_tracks_assignment_validation_and_inplace_unit_conversion():
    frame = AutoFileParser(DATA / "vasp_structure/POSCAR")[0]
    vectors = frame.cell
    assert revision_of(vectors) == 0
    vectors[0, 0] = 5 * atom_ureg.angstrom
    assert revision_of(frame.cell) == 1
    cell = PeriodicCell.model_validate_json(frame.periodic_cell.model_dump_json())
    assert revision_of(cell.vectors) == 0
    cell.vectors = 2 * cell.vectors
    assert revision_of(cell.vectors) == 0
    cell.vectors.ito("bohr")
    assert revision_of(cell.vectors) > 0
    assert revision_of(frame.cell) == 1


def test_invalid_structure_edits_leave_existing_counters_intact():
    molecule = Molecule(
        atoms=[1, 1], coords=np.zeros((2, 3)) * atom_ureg.angstrom, bonds=[(0, 1, 1, 0)]
    )
    with pytest.raises(ValueError):
        molecule.coords.m[0] = np.nan
    with pytest.raises(ValueError):
        molecule.atoms[0] = 1000
    assert revision_of(molecule.coords) == revision_of(molecule.atoms) == 0
    assert revision_of(molecule.bonds) == 0
    molecule.bonds.clear()
    assert revision_of(molecule.bonds) == 1
