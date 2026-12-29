"""Structural preflight should retain references and only make isolated working copies on use."""

from __future__ import annotations

from functools import cached_property
from types import SimpleNamespace

import numpy as np
import pytest
from _helpers_export import Frame as _Frame
from rdkit import Chem

from molop.io.base_models.Molecule import Molecule
from molop.io.codecs._shared import graph_input
from molop.structure.serialization import validate_sdf_fields
from molop.unit import atom_ureg


class _NoCopy:
    def __deepcopy__(self, memo):
        pytest.fail("A writer copied an unrelated object")


@pytest.mark.parametrize("target", ["smi", "sdf", "cml"])
@pytest.mark.parametrize(
    "values",
    [
        {"formal_charges": [0]},
        {"formal_charges": [128, 0]},
        {"formal_num_radicals": [0]},
        {"formal_num_radicals": [-1, 0]},
    ],
)
def test_partial_per_atom_fields_are_checked_even_before_inferring_bonds(target, values):
    source = _Frame(
        atoms=[1, 1],
        coords=np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 0.74]]),
        charge=0,
        multiplicity=1,
        **values,
    )
    assert not source.check_export(target).ok
    setattr(source, next(iter(values)), [])
    assert source.check_export(target).ok


@pytest.mark.parametrize("target", ["smi", "cml"])
def test_spin_warning_for_a_borrowed_table_uses_python_integer_totals(target):
    source = _Frame(
        atoms=[1] * 256,
        bonds=[],
        formal_charges=np.zeros(256, dtype=np.int8),
        formal_num_radicals=np.ones(256, dtype=np.uint8),
        multiplicity=1,
        charge=0,
    )
    with np.errstate(over="raise"), pytest.warns(RuntimeWarning, match="spin"):
        checked = source.check_export(target)
    assert checked.ok and [warning.code for warning in checked.warnings] == [f"{target}_spin"]


@pytest.mark.parametrize("target", ["smi", "sdf", "cml", "xyz"])
@pytest.mark.parametrize("unit", [None, "nanometer"])
def test_preflight_checks_the_last_strided_chunk_without_building_a_frame(
    monkeypatch, target, unit
):
    # More than one chunk, with non-contiguous data in both dimensions.
    raw = np.zeros((48_000, 6), dtype=np.float32)[::-2, ::2]
    coords = raw if unit is None else atom_ureg.Quantity(raw, unit)
    frame = _Frame(atoms=[2] * len(raw), coords=coords, charge=0, multiplicity=1)
    original = np.isfinite
    sizes = []

    def finite(array, *args, **kwargs):
        if isinstance(array, np.ndarray):
            sizes.append(array.size)
        return original(array, *args, **kwargs)

    def unexpected(*args, **kwargs):
        pytest.fail("Preflight materialized a full working molecule")

    monkeypatch.setattr(np, "isfinite", finite)
    monkeypatch.setattr(Molecule, "model_validate", unexpected)
    assert frame.check_export(target).ok
    assert sizes and max(sizes) <= 65_536 and sum(sizes) >= raw.size
    raw[-1, -1] = np.inf
    invalid = frame.check_export(target)
    assert not invalid.ok and "finite" in invalid.failure.message
    assert max(sizes) <= 65_536


@pytest.mark.parametrize("representation", ["raw", "native"])
@pytest.mark.parametrize("target", ["smi", "sdf", "cml"])
def test_known_graph_is_inspected_in_place_without_a_new_molecule(
    monkeypatch, representation, target
):
    rd = Chem.MolFromSmiles("[13CH3]O")
    source = Molecule.from_rdmol(rd) if representation == "native" else _Frame(rdmol=rd)
    selected = source._rdmol if representation == "native" else rd

    def unexpected(*args, **kwargs):
        pytest.fail("Preflight built an unnecessary working molecule")

    with monkeypatch.context() as patch:
        patch.setattr(Molecule, "model_validate", unexpected)
        patch.setattr(Molecule, "from_rdmol", unexpected)
        plan = graph_input.prepare_graph(source)
        assert plan.binding.frame is None and plan.available is not None
        graph = plan.available if isinstance(plan.available, Chem.Mol) else plan.available._rdmol
        assert graph is selected
        checked = source.check_export(target)
        assert checked.ok
    assert source.format_transform(checked)
    assert not selected.GetNumConformers()


def test_supplied_graph_order_is_checked_through_an_iterable_view():
    graph = Chem.MolFromSmiles("CC")
    order = graph_input.prepare_graph(_Frame(rdmol=graph)).atoms
    assert order is not None and len(order) == 2
    graph.GetAtomWithIdx(1).SetAtomicNum(8)
    assert tuple(order) == (6, 8)


@pytest.mark.parametrize("target", ["smi", "sdf", "cml"])
def test_lazy_provider_borrows_unrelated_arrays_and_gets_a_private_cache(target):
    calls = []

    class Lazy(_Frame):
        @cached_property
        def rdmol(self):
            calls.append(self.grid)
            return Chem.MolFromSmiles("C=O")

    source = Lazy(grid=np.zeros(100_000), auxiliary=_NoCopy())
    checked = source.check_export(target)
    assert checked.ok and not calls
    output = source.format_transform(checked)
    assert output and "rdmol" not in vars(source)
    assert len(calls) == 1 and calls[0] is source.grid
    assert source.format_transform(checked) == output and len(calls) == 1


def test_qm_bond_orders_borrow_the_matrix_but_only_annotate_an_isolated_graph():
    class Orders(_NoCopy):
        def bond_order_items(self):
            return [("mayer", SimpleNamespace(values=matrix))]

    matrix = np.zeros((2, 2))
    graph = Chem.MolFromSmiles("C=O")
    source = _Frame(
        rdmol=graph,
        bond_orders=Orders(),
        source_to_topology_atom_permutation=[0, 1],
        qm_software="probe",
    )
    checked = source.check_export("sdf", embed_bond_orders=True)
    assert checked.ok
    matrix[0, 1] = 1.875
    output = source.format_transform(checked)
    assert "MAYER_BY_PROBE" in output and "1.875" in output
    assert not graph.GetBondWithIdx(0).HasProp("MAYER_BY_PROBE")
    assert not graph.HasProp("bond.dprop.MAYER_BY_PROBE")


@pytest.mark.parametrize("unit", ["angstrom", "bohr", "nanometer"])
@pytest.mark.parametrize("target", ["xyz", "sdf", "cml"])
def test_borrowed_positions_convert_only_for_output_and_leave_the_graph_unchanged(target, unit):
    raw = np.arange(12, dtype=np.float32).reshape(2, 6)[:, ::2]
    coords = atom_ureg.Quantity(raw, unit)
    graph = Chem.MolFromSmiles("C=O")
    source = _Frame(atoms=[6, 8], coords=coords, rdmol=graph)
    check = source.check_export(target)
    assert check.ok and not graph.GetNumConformers()
    raw[1, 2] = 2.25
    output = source.format_transform(check)
    if target == "xyz":
        actual = np.array([row.split()[1:] for row in output.splitlines()[2:]], dtype=float)
    else:
        restored = Chem.MolFromMolBlock(output) if target == "sdf" else Chem.MolFromMrvBlock(output)
        actual = restored.GetConformer().GetPositions()
    np.testing.assert_allclose(actual, coords.m_as("angstrom"), atol=5.1e-5)
    assert not graph.GetNumConformers() and str(coords.units) == unit


@pytest.mark.parametrize("separator", ["\n", "\r", "\r\n", "\v", "\x1c", "\u2028"])
def test_sdf_rejects_only_invalid_property_rows_in_long_fields(separator):
    graph = Chem.MolFromSmiles("C")
    prefix = ("data" + separator) * 20_000
    graph.SetProp("notes", prefix)
    validate_sdf_fields(graph)
    for bad in (" ", " $$$$ ", ""):
        graph.SetProp("notes", prefix + bad + separator + "trailing")
        with pytest.raises(ValueError, match="blank line or record delimiter"):
            validate_sdf_fields(graph)
