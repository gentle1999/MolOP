"""Real VASP and CP2K structures with independently labeled periodic bonds."""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
import pytest

from molop import AutoFileParser, AutoTextParser, PeriodicCell, PeriodicStructure
from molop.structure import topology_reconstruction


DATA = Path(__file__).parent / "test_files" / "periodic_polymers"


def _expected(name):
    with (DATA / name / "bonds.csv").open(newline="", encoding="utf-8") as handle:
        rows = csv.reader(handle)
        assert next(rows) == ["i", "j", "image_a", "image_b", "image_c", "order"]
        return tuple((*map(int, fields[:5]), float(fields[5])) for fields in rows)


def _check(result, name):
    expected = _expected(name)
    assert result.ok and result.converged, result.issues
    assert not any(result.formal_charges) and not any(result.radicals)
    assert result.require_success().periodic_bonds == result.attempts[-1].bonds
    for attempt in result.attempts:
        assert attempt.ok, attempt.issues
        assert tuple((b.i, b.j, *b.image_shift, b.bond_order) for b in attempt.bonds) == expected


@pytest.mark.parametrize("backend", ["cpp", "python"])
@pytest.mark.parametrize("name", ["pet", "pan", "pbo", "pt-chain"])
def test_vasp_polymer_edges_on_every_cut_and_size(name, backend):
    frame = AutoFileParser(DATA / name / "POSCAR")[0]
    before = frame.periodic_structure
    result = frame.reconstruct_periodic_bonds(molgr_backend=backend, inplace=False)
    assert frame.periodic_structure == before and not frame.periodic_bonds
    _check(result, name)
    assert len(result.structure.topology.components) == 1
    assert result.structure.topology.components[0].dimensionality == 1
    if name in ("pet", "pbo"):
        # A diagonal chain would require 5**3 whole cells for the second size.
        assert len(before.atoms) * 125 > 2048
        assert {(a.repeats, a.shell_depth) for a in result.attempts} == {
            ((3, 3, 3), 1),
            ((5, 5, 5), 2),
        }
        assert len({a.offset for a in result.attempts}) == 4
        assert all(a.atom_count < 150 for a in result.attempts)
    else:
        assert all(a.shell_depth is None and a.cap_count == 2 for a in result.attempts)
    if name == "pt-chain":
        # This compressed inter-ring C-C bond still takes one H per cut end.
        assert before.distance(16, 18).m_as("angstrom") == pytest.approx(1.37384211)


@pytest.mark.parametrize(
    ("filename", "backend", "budget", "depths"),
    [
        ("aiida-1.restart", "cpp", 2048, {None}),
        ("aiida-1.restart", "python", 400, {1, 2}),
        ("initial.inp", "cpp", 400, {1, 2}),
    ],
)
def test_cp2k_ctf_fum_retains_aromatic_triazines_and_double_vinylene_bridges(
    filename, backend, budget, depths
):
    frame = AutoFileParser(DATA / "ctf-fum" / filename)[0]
    assert len(frame.atoms) == 48
    restored = AutoTextParser(frame.format_transform("cp2kinp"))[0]
    assert restored.atoms == frame.atoms and restored.pbc == frame.pbc
    np.testing.assert_allclose(restored.coords.m, frame.coords.m, atol=1e-10, rtol=0)
    result = restored.reconstruct_periodic_bonds(molgr_backend=backend, max_atoms=budget)
    _check(result, "ctf-fum")
    assert restored.periodic_bonds == result.structure.periodic_bonds
    assert len(result.attempts) == 6
    assert {a.shell_depth for a in result.attempts} == depths
    assert all(a.atom_count <= budget for a in result.attempts)
    assert [c.dimensionality for c in result.structure.topology.components] == [2, 2]


@pytest.mark.parametrize(("budget", "depths"), [(70, {1, 2}), (72, {None})])
def test_budget_includes_caps_when_selecting_automatic_expansion(budget, depths):
    # The five-cell cluster has 70 source atoms and two cap hydrogens.
    source = AutoFileParser(DATA / "pan" / "POSCAR")[0].periodic_structure
    result = source.reconstruct_periodic_bonds(max_atoms=budget)
    _check(result, "pan")
    assert {a.shell_depth for a in result.attempts} == depths
    assert all(a.atom_count <= budget for a in result.attempts)


@pytest.mark.parametrize(
    "options", [{"repeats": (3, 3, 3)}, {"total_charge": 1}, {"spin_multiplicity": 3}]
)
def test_partial_cells_are_never_used_for_explicit_repeats_charge_or_spin(monkeypatch, options):
    frame = AutoFileParser(DATA / "pet" / "POSCAR")[0]

    def unexpected_call(*args, **kwargs):
        pytest.fail("oversized full cells reached MolGR")

    monkeypatch.setattr(topology_reconstruction, "reconstruct_single_topology", unexpected_call)
    result = frame.reconstruct_periodic_bonds(max_atoms=100, **options)
    assert not result.ok and result.converged is False and not frame.periodic_bonds
    assert "max_atoms=100" in result.issues[0]
    assert all(a.shell_depth is None and not a.atom_count for a in result.attempts)


def test_unaffordable_second_shell_does_not_commit_clean_first_projection():
    frame = AutoFileParser(DATA / "pet" / "POSCAR")[0]
    result = frame.reconstruct_periodic_bonds(max_atoms=60)
    assert not result.ok and result.converged is False and not frame.periodic_bonds
    assert result.attempts[0].ok and result.attempts[0].shell_depth == 1
    assert any(a.shell_depth == 2 and not a.ok for a in result.attempts)
    assert all(a.atom_count <= 60 for a in result.attempts)
    assert any("max_atoms=60" in issue for issue in result.issues)


@pytest.mark.parametrize("name", ["pet", "pbo"])
def test_diagonal_chain_is_independent_of_site_images_order_and_lattice_basis(name):
    source = AutoFileParser(DATA / name / "POSCAR")[0].periodic_structure
    rng = np.random.default_rng(33001)
    order = rng.permutation(len(source.atoms))
    translations = rng.integers(-4, 5, size=(len(order), 3))
    axes = [2, 0, 1]
    vectors = source.cell.vectors.m_as("angstrom")
    positions = source.coords.m_as("angstrom") + (translations + [0.2, 0.8, 0.4]) @ vectors
    changed = PeriodicStructure(
        cell=PeriodicCell(vectors=vectors[axes]),
        atoms=[source.atoms[i] for i in order],
        coords=positions[order],
    )
    result = changed.reconstruct_periodic_bonds()
    assert result.ok and result.converged, result.issues
    actual = []
    for bond in result.structure.periodic_bonds:
        i, j = order[bond.i], order[bond.j]
        shift = np.asarray(bond.image_shift)[np.argsort(axes)] + translations[j] - translations[i]
        if i > j:
            i, j, shift = j, i, -shift
        actual.append((i, j, *shift, bond.bond_order))
    assert tuple(sorted(actual)) == _expected(name)
