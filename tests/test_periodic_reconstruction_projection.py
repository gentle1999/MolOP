"""Projection tests with hand-built graphs independent of the MolGR backend."""

from dataclasses import replace

import numpy as np
import pytest
from molgr.utils.converter import METAL_UNPAIRED_ELECTRONS_PROP
from rdkit import Chem
from rdkit.Chem import rdDepictor

from molop import PeriodicBond, PeriodicCell, PeriodicStructure
from molop.structure.periodic_reconstruction.cluster import Cluster, build_cluster
from molop.structure.periodic_reconstruction.projection import project_center


_ZERO = (0, 0, 0)
_X = (1, 0, 0)
_SINGLE = Chem.BondType.SINGLE
_DOUBLE = Chem.BondType.DOUBLE


def _graph(cluster):
    mol = Chem.RWMol()
    conformer = Chem.Conformer(len(cluster.symbols))
    for symbol, position in zip(cluster.symbols, cluster.coords, strict=True):
        atom = Chem.Atom(symbol)
        atom.SetNoImplicit(True)
        conformer.SetAtomPosition(mol.AddAtom(atom), position)
    mol.AddConformer(conformer)
    return mol


def _water():
    # Both source coordinates and the central images are deliberately unwrapped.
    cell = PeriodicCell(vectors=[[8, 1, 0], [0, 8, 0], [0, 0, 8]])
    source = PeriodicStructure(
        cell=cell,
        atoms=[8, 1, 1],
        coords=[[0, 0, 0], [7.05, 1, 0], [0.25, 0.92, 0]],
        periodic_bonds=[PeriodicBond(i=0, j=1, image_shift=(-1, 0, 0)), PeriodicBond(i=0, j=2)],
    )
    cluster = Cluster(
        symbols=("H", "H", "O"),
        coords=np.array([[15.05, 2, 0], [16.25, 2.92, 0], [16.0, 2.0, 0.0]]),
        sites=(1, 2, 0),
        images=(_X, (2, 0, 0), (2, 0, 0)),
        center=(2, 0, 1),
    )
    mol = _graph(cluster)
    mol.AddBond(2, 0, _SINGLE)
    mol.AddBond(1, 2, _SINGLE)
    return source, cluster, mol


def test_unwrapped_sites_nonzero_central_images_and_backend_coordinate_rounding():
    source, cluster, mol = _water()
    mol.GetConformer().SetAtomPosition(0, cluster.coords[0] + 5e-6)
    projected = project_center(source, cluster, mol)
    assert projected.issues == ()
    assert projected.bonds == source.periodic_bonds
    assert projected.formal_charges == projected.radicals == (0, 0, 0)


@pytest.mark.parametrize(
    "problem",
    [
        "atom_count",
        "elements",
        "order",
        "missing_coords",
        "drift",
        "nan",
        "center",
        "translation",
        "duplicate",
    ],
)
def test_no_candidate_when_atom_mapping_is_ambiguous(problem):
    source, cluster, mol = _water()
    if problem == "atom_count":
        mol.RemoveAtom(1)
    elif problem == "elements":
        mol.GetAtomWithIdx(1).SetAtomicNum(6)
    elif problem == "order":
        mol = Chem.RenumberAtoms(mol, [1, 0, 2])
    elif problem == "missing_coords":
        mol.RemoveAllConformers()
    elif problem in {"drift", "nan"}:
        delta = 2e-5 if problem == "drift" else np.nan
        mol.GetConformer().SetAtomPosition(0, cluster.coords[0] + delta)
    elif problem == "center":
        cluster = replace(cluster, center=(0, 1, 2))
    elif problem == "translation":
        cluster = replace(cluster, images=(_ZERO, *cluster.images[1:]))
    else:
        cluster = replace(
            cluster,
            sites=(*cluster.sites, 1),
            images=(*cluster.images, _X),
            symbols=(*cluster.symbols, "H"),
            coords=np.vstack((cluster.coords, cluster.coords[0])),
        )
        mol = _graph(cluster)
    result = project_center(source, cluster, mol)
    assert result.issues[0].startswith("mapping:")
    assert result.bonds == result.formal_charges == result.radicals == ()


def _oxygen_chain():
    source = PeriodicStructure(
        cell=PeriodicCell(vectors=np.diag([1.45, 8, 8]), pbc=(True, False, False)),
        atoms=[8],
        coords=[[0, 0, 0]],
        periodic_bonds=[PeriodicBond(i=0, j=0, image_shift=_X)],
    )
    images = tuple((x, 0, 0) for x in range(-2, 3))
    coords = np.asarray(images) @ source.cell.vectors.m
    cluster = Cluster(
        symbols=("O",) * 5 + ("H", "H"),
        coords=np.vstack((coords, [-3.85, 0, 0], [3.85, 0, 0])),
        sites=(0,) * 5 + (-1, -1),
        images=(*images, _ZERO, _ZERO),
        center=(2,),
        cap_parents=(0, 4),
    )
    mol = _graph(cluster)
    for i, j in [(0, 1), (1, 2), (2, 3), (3, 4), (5, 0), (4, 6)]:
        mol.AddBond(i, j, _SINGLE)
    return source, cluster, mol


def test_self_image_pair_has_two_observations_and_ignores_cut_sites():
    source, cluster, mol = _oxygen_chain()
    mol.GetAtomWithIdx(0).SetFormalCharge(-1)
    mol.RemoveAtom(6)
    cluster = replace(
        cluster,
        symbols=cluster.symbols[:-1],
        coords=cluster.coords[:-1],
        sites=cluster.sites[:-1],
        images=cluster.images[:-1],
        cap_parents=(0,),
    )
    mol.GetAtomWithIdx(4).SetNumRadicalElectrons(1)
    result = project_center(source, cluster, mol)
    assert result.issues == () and result.bonds == source.periodic_bonds
    assert result.formal_charges == result.radicals == (0,)


@pytest.mark.parametrize(
    ("problem", "reason"),
    [
        ("reverse", "conflicting bond orders"),
        ("missing", "missing reverse"),
        ("extra", "extra bond"),
        ("cap", "bonded to a cap"),
        ("internal_charge", "charge or radicals"),
        ("internal_order", "connectivity or bond order"),
    ],
)
def test_localized_disagreement_keeps_candidate_for_inspection(problem, reason):
    source, cluster, mol = _oxygen_chain()
    if problem == "reverse":
        mol.GetBondBetweenAtoms(1, 2).SetBondType(_DOUBLE)
    elif problem == "missing":
        mol.RemoveBond(1, 2)
    elif problem == "extra":
        mol.AddBond(0, 2, _SINGLE)
    elif problem == "cap":
        mol.AddBond(5, 2, _SINGLE)
    elif problem == "internal_charge":
        mol.GetAtomWithIdx(1).SetFormalCharge(-1)
    else:
        mol.GetBondBetweenAtoms(0, 1).SetBondType(_DOUBLE)
    result = project_center(source, cluster, mol)
    assert result.bonds
    assert any(issue.startswith("periodicity:") and reason in issue for issue in result.issues)


def test_unindexed_internal_hydrogens_and_nonperiodic_images_are_diagnosed():
    source, cluster, mol = _oxygen_chain()
    mol.GetAtomWithIdx(1).SetNumExplicitHs(1)
    result = project_center(source, cluster, mol)
    assert any("unindexed hydrogens" in s for s in result.issues)
    bad = replace(cluster, images=((-2, 1, 0), *cluster.images[1:]))
    result = project_center(source, bad, mol)
    assert not result.bonds and "invalid image translation" in result.issues[0]


@pytest.mark.parametrize(
    ("problem", "reason"),
    [
        ("detached", "single bond"),
        ("charge", "neutral"),
        ("radical", "radical"),
        ("wrong_end", "parent"),
        ("internal", "internal site"),
    ],
)
def test_caps_must_remain_neutral_hydrogens_on_the_expected_cut_site(problem, reason):
    source, cluster, mol = _oxygen_chain()
    if problem == "charge":
        mol.GetAtomWithIdx(5).SetFormalCharge(1)
    elif problem == "radical":
        mol.GetAtomWithIdx(5).SetNumRadicalElectrons(1)
    else:
        mol.RemoveBond(5, 0)
        if problem == "wrong_end":
            mol.AddBond(5, 4, _SINGLE)
        if problem == "internal":
            mol.AddBond(5, 1, _SINGLE)
    result = project_center(source, cluster, mol)
    assert any(reason in issue for issue in result.issues)
    assert result.bonds == source.periodic_bonds


@pytest.mark.parametrize("inverted", [False, True])
def test_polyacetylene_can_have_valid_valence_but_inverted_orders(inverted):
    # Both solutions saturate all interior carbons. Only the first puts
    # the double bond on the shorter of two images of the same site pair.
    source = PeriodicStructure(
        cell=PeriodicCell(vectors=np.diag([2.8, 8, 8]), pbc=(True, False, False)),
        atoms=[6, 6, 1, 1],
        coords=[[0, 0, 0], [1.34, 0, 0], [0, 1.09, 0], [1.34, -1.09, 0]],
        periodic_bonds=[
            PeriodicBond(i=0, j=1),
            PeriodicBond(i=0, j=1, image_shift=(-1, 0, 0)),
            PeriodicBond(i=0, j=2),
            PeriodicBond(i=1, j=3),
        ],
    )
    images = tuple((shift, 0, 0) for shift in (-1, 0, 1) for _ in range(4))
    cluster = Cluster(
        symbols=tuple(source.atom_symbols) * 3,
        coords=np.tile(source.coords.m, (3, 1)) + np.asarray(images) @ source.cell.vectors.m,
        sites=(0, 1, 2, 3) * 3,
        images=images,
        center=(4, 5, 6, 7),
    )
    mol = _graph(cluster)
    for i in (0, 4, 8):
        mol.AddBond(i, i + 1, _SINGLE if inverted else _DOUBLE)
        mol.AddBond(i, i + 2, _SINGLE)
        mol.AddBond(i + 1, i + 3, _SINGLE)
        if i:
            mol.AddBond(i - 3, i, _DOUBLE if inverted else _SINGLE)
    result = project_center(source, cluster, mol)
    assert len(result.bonds) == 4
    assert [e.bond_order for e in result.bonds if e.j == 1] == (
        [2.0, 1.0] if inverted else [1.0, 2.0]
    )
    if inverted:
        assert len(result.issues) == 1 and "bond order inversion" in result.issues[0]
    else:
        assert result.issues == ()
        constrained = source.with_bonds(
            [
                e.model_copy(update={"bond_order": 3.0})
                if e.j == 1 and e.image_shift == _ZERO
                else e
                for e in source.periodic_bonds
            ]
        )
        assert any(
            "supplied" in reason for reason in project_center(constrained, cluster, mol).issues
        )


def _molecular_crystal(smiles, *, explicit_hydrogens=True):
    mol = Chem.MolFromSmiles(smiles)
    if explicit_hydrogens:
        mol = Chem.AddHs(mol)
    rdDepictor.Compute2DCoords(mol, bondLength=1.3)
    n = mol.GetNumAtoms()
    symbols = tuple(atom.GetSymbol() for atom in mol.GetAtoms())
    cluster = Cluster(
        symbols=symbols,
        coords=mol.GetConformer().GetPositions(),
        sites=tuple(range(n)),
        images=(_ZERO,) * n,
        center=tuple(range(n)),
    )
    source = PeriodicStructure(
        cell=PeriodicCell(vectors=np.eye(3) * 20),
        atoms=symbols,
        coords=cluster.coords,
        periodic_bonds=[
            PeriodicBond(i=b.GetBeginAtomIdx(), j=b.GetEndAtomIdx()) for b in mol.GetBonds()
        ],
    )
    return source, cluster, mol


@pytest.mark.parametrize("smiles", ["c1ccccc1", "c1cocc1", "c1cc[nH]c1", "c1ccc2ccccc2c1"])
def test_aromatic_orders_remain_fractional_without_corrupting_heteroatom_or_fused_valence(smiles):
    source, cluster, mol = _molecular_crystal(smiles)
    flags = [bond.GetIsAromatic() for bond in mol.GetBonds()]
    result = project_center(source, cluster, mol)
    assert not result.issues
    assert sum(edge.bond_order == 1.5 for edge in result.bonds) == sum(flags)
    assert [bond.GetIsAromatic() for bond in mol.GetBonds()] == flags


@pytest.mark.parametrize(
    ("smiles", "charge", "spin"),
    [
        ("[NH4+]", 1, 1),
        ("[OH-]", -1, 1),
        ("[CH3]", 0, 2),
        ("ClC(F)Br", 0, 1),
    ],
)
def test_formal_charges_radicals_and_main_group_valences(smiles, charge, spin):
    source, cluster, mol = _molecular_crystal(smiles)
    result = project_center(source, cluster, mol, total_charge=charge, spin_multiplicity=spin)
    assert result.issues == ()
    assert sum(result.formal_charges) == charge
    assert sum(result.radicals) == spin - 1
    wrong = project_center(
        source, cluster, mol, total_charge=charge + 1, spin_multiplicity=spin + 1
    )
    assert any("unit-cell charge" in s for s in wrong.issues)
    assert any("spin multiplicity" in s for s in wrong.issues)


def test_implicit_hydrogens_and_unrepresentable_bonds_are_diagnostic():
    source, cluster, mol = _molecular_crystal("C", explicit_hydrogens=False)
    result = project_center(source, cluster, mol)
    assert any("implicit" in s for s in result.issues)
    assert any("valence" in s for s in result.issues)
    source, cluster, mol = _molecular_crystal("[NH3]->[Cu+2]")
    mol.GetAtomWithIdx(1).SetProp(METAL_UNPAIRED_ELECTRONS_PROP, "not a spin")
    result = project_center(source, cluster, mol, total_charge=2)
    assert any("invalid spin metadata" in s for s in result.issues)
    assert any("metal coordination" in s for s in result.issues)
    assert any("DATIVE" in s for s in result.issues)
    assert len(result.bonds) == 3


def test_suspicious_fallback_and_unphysical_lengths_are_not_accepted():
    source, cluster, mol = _water()
    mol.SetProp("_MolGRReconstructionStatus", "suspicious_fallback")
    assert any("suspicious" in s for s in project_center(source, cluster, mol).issues)
    mol.ClearProp("_MolGRReconstructionStatus")
    source.coords.m[1, 0] -= 2
    cluster.coords[0, 0] -= 2
    mol.GetConformer().SetAtomPosition(0, cluster.coords[0])
    result = project_center(source, cluster, mol)
    assert any("implausible bond length" in s for s in result.issues)


def test_broken_aromatic_flags_do_not_escape_as_a_trusted_periodic_order():
    source, cluster, mol = _water()
    bond = mol.GetBondWithIdx(0)
    bond.SetBondType(Chem.BondType.AROMATIC)
    bond.SetIsAromatic(True)
    bond.GetBeginAtom().SetIsAromatic(True)
    bond.GetEndAtom().SetIsAromatic(True)
    projection = project_center(source, cluster, mol)
    assert any("aromaticity" in issue for issue in projection.issues)
    assert projection.bonds and bond.GetIsAromatic()


@pytest.mark.parametrize("copies", [1, 2])
def test_locally_saturated_all_double_chain_is_inconsistent_with_split_distances(copies):
    chain = (
        PeriodicStructure(
            cell=PeriodicCell(vectors=np.diag([2.56, 8.0, 8.0]), pbc=(True, False, False)),
            atoms=[6, 6],
            coords=[[0.1, 0, 0], [1.30, 0, 0]],
        )
        .with_inferred_bonds()
        .supercell((copies, 1, 1))
    )
    cluster = build_cluster(chain, (3, 1, 1), (0.0, 0.0, 0.0), "none", max_atoms=12)
    mol = _graph(cluster)
    for i in range(len(cluster.sites) - 1):
        mol.AddBond(i, i + 1, _DOUBLE)
    projection = project_center(chain, cluster, mol)
    assert len(projection.bonds) == 2 * copies
    assert all(b.bond_order == 2 for b in projection.bonds)
    assert len(projection.issues) == 1 and "unequal carbon links" in projection.issues[0]
