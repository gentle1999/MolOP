import sys
from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem, BondType

from molop.structure import StructureTransformation as ST
from molop.structure.substitution_models import ReplacementOptions
from molop.structure.substitution_sites import explicit_site, find_sites, normalize_replacement
from molop.structure.utils import bond_list, bond_stereo_list
from molop.structure.validation import check_crowding
from molop.utils.decorators import ExperimentalWarning


sys.path.append(str(Path(__file__).resolve().parent))

from _helpers_structure import build_rdmol_with_conformer


def _bond_tuple(begin: int, end: int, bond_type: BondType) -> tuple[int, int, int, int]:
    return (
        begin,
        end,
        bond_list.index(bond_type),
        bond_stereo_list.index(Chem.BondStereo.STEREONONE),
    )


@pytest.mark.parametrize(
    "bond", [(0, 1, -1, 0), (0, 1, 1, -1), (0, 1, 800, 0), (0, 1, 1, 500), (1, 1, 1, 0)]
)
def test_bond_records_cannot_select_an_unrelated_type_or_stereo(bond):
    with pytest.raises(ValueError):
        ST.build_mol_from_atoms_and_bonds([6, 6], [bond])


@pytest.mark.parametrize(
    "kwargs",
    [{"formal_charges": [256]}, {"formal_num_radicals": [256]}, {"coords": [(0, 0, np.nan)]}],
)
def test_graph_fields_cannot_wrap_or_contain_nonfinite_coordinates(kwargs):
    with pytest.raises(ValueError):
        ST.build_mol_from_atoms_and_bonds([6], [], **kwargs)


def test_replacement_smiles_keeps_explicit_hydrogen_indices():
    graph = normalize_replacement("[H]O[*]")
    assert [atom.GetAtomicNum() for atom in graph.GetAtoms()] == [1, 8, 0]


def test_explicit_replacement_indices_accept_numpy_integers_and_reject_booleans():
    mol = Chem.MolFromSmiles("CO")
    assert explicit_site(mol, np.int64(0), np.int32(1)).substituent_atom == 1
    with pytest.raises(TypeError):
        explicit_site(mol, False, True)
    with pytest.raises(TypeError):
        find_sites(mol, Chem.MolFromSmarts("O"), bind_idx=False)


@pytest.mark.parametrize("threshold", [np.nan, np.inf, -0.2, True, np.bool_(False), "1"])
def test_crowding_threshold_must_be_finite_and_non_negative(threshold):
    molecule = Chem.MolFromSmiles("CC")
    molecule.AddConformer(Chem.Conformer(2))
    with pytest.raises(ValueError):
        check_crowding(molecule, threshold)
    with pytest.raises(ValueError):
        ReplacementOptions(crowding_threshold=threshold)


def test_nonfinite_atom_distances_cannot_pass_the_overlap_check():
    mol = Chem.MolFromSmiles("CC")
    conf = Chem.Conformer(2)
    conf.SetAtomPosition(0, (np.nan, 0, 0))
    mol.AddConformer(conf)
    assert not check_crowding(mol)


def test_formal_helpers_return_expected_values() -> None:
    mol = Chem.MolFromSmiles("[CH2][O-]")
    assert mol is not None

    charges = ST.get_formal_charges(mol)
    radicals = ST.get_formal_num_radicals(mol)

    assert charges == [0, -1]
    assert radicals == [1, 0]
    assert ST.get_total_charge(mol) == -1
    assert ST.get_total_num_radical(mol) == 1
    assert ST.get_total_multiplicity(mol) == 2


def test_basic_structure_helpers_cover_bonds() -> None:
    mol = Chem.MolFromSmiles("C=C")
    assert mol is not None

    bond_pairs = ST.get_bond_pairs(mol)
    assert len(bond_pairs) == 1
    assert bond_pairs[0][2] == bond_list.index(BondType.DOUBLE)


def test_build_mol_from_atoms_and_bonds_without_coords() -> None:
    mol = ST.build_mol_from_atoms_and_bonds(
        atoms=["C", "O"],
        bonds=[_bond_tuple(0, 1, BondType.SINGLE)],
        formal_charges=[0, -1],
        formal_num_radicals=[0, 0],
        coords=None,
    )

    assert mol.GetNumAtoms() == 2
    assert mol.GetNumBonds() == 1
    assert mol.GetNumConformers() == 0
    assert ST.get_total_charge(mol) == -1
    Chem.SanitizeMol(mol)


@pytest.mark.parametrize(
    "smiles", ["F/C=C/Cl", "F/C=C\\Cl", "F/C(Cl)=C(/Br)I", "C/C=C(/F)Cl", "F/C=C/C=C\\Br"]
)
@pytest.mark.parametrize("explicit_h", [False, True])
def test_alkene_records_recover_priorities_without_a_conformer(smiles, explicit_h):
    source = Chem.MolFromSmiles(smiles)
    if explicit_h:
        source = Chem.AddHs(source)
    records = ST.get_bond_pairs(source)
    result = ST.build_mol_from_atoms_and_bonds(
        [a.GetAtomicNum() for a in source.GetAtoms()], records
    )
    assert result.GetNumConformers() == 0
    assert ST.get_bond_pairs(result) == records
    assert Chem.MolToSmiles(Chem.RemoveHs(result)) == Chem.MolToSmiles(Chem.RemoveHs(source))


@pytest.mark.parametrize("smiles", ["F/C=C/Cl", "F/C=C\\Cl", "FC=CCl"])
def test_alkene_records_override_coordinate_based_directions(smiles):
    records = ST.get_bond_pairs(Chem.MolFromSmiles(smiles))
    # The geometry always describes E, including for Z and unspecified records.
    result = ST.build_mol_from_atoms_and_bonds(
        ["F", "C", "C", "Cl"],
        records,
        coords=[(-1, 1, 0), (0, 0, 0), (1, 0, 0), (2, -1, 0)],
    )
    assert ST.get_bond_pairs(result) == records
    assert Chem.MolToSmiles(Chem.RemoveHs(result)) == smiles


def test_missing_alkene_references_fail_without_calling_rdkit_stereo_setter():
    kind = bond_list.index(BondType.DOUBLE)
    stereo = bond_stereo_list.index(Chem.BondStereo.STEREOCIS)
    with pytest.raises(ValueError, match="stereo reference"):
        ST.build_mol_from_atoms_and_bonds([6, 6], [(0, 1, kind, stereo)])
    with pytest.raises(ValueError, match="double bond"):
        ST.build_mol_from_atoms_and_bonds(
            [6, 6], [(0, 1, bond_list.index(BondType.SINGLE), stereo)]
        )


def test_build_mol_from_atoms_and_bonds_with_valid_coords() -> None:
    mol = ST.build_mol_from_atoms_and_bonds(
        atoms=["C", "O"],
        bonds=[_bond_tuple(0, 1, BondType.DOUBLE)],
        formal_charges=[0, 0],
        formal_num_radicals=[0, 0],
        coords=[(0.0, 0.0, 0.0), (1.2, 0.0, 0.0)],
    )

    assert mol.GetNumAtoms() == 2
    assert mol.GetNumConformers() == 1
    assert mol.GetBondBetweenAtoms(0, 1) is not None
    assert mol.GetBondBetweenAtoms(0, 1).GetBondType() == BondType.DOUBLE
    Chem.SanitizeMol(mol)


@pytest.mark.parametrize("dtype", [np.float32, np.float64, np.int32, np.int64])
def test_build_mol_from_numpy_coordinates_preserves_positions(dtype):
    coords = np.array([[0, 1, 0], [1, 1, 0]], dtype=dtype)
    mol = ST.build_mol_from_atoms_and_bonds(
        [6, 8], [_bond_tuple(0, 1, BondType.SINGLE)], coords=coords
    )
    np.testing.assert_array_equal(mol.GetConformer().GetPositions(), coords)
    assert mol.GetConformer().Is3D()
    assert Chem.MolToSmiles(mol) == "CO"


@pytest.mark.parametrize(
    "coords",
    [
        np.ones((2, 2)),
        np.ones((2, 4)),
        np.ones((2, 3), dtype=bool),
        np.ones((2, 3), dtype=complex),
        np.full((2, 3), np.nan),
    ],
)
def test_build_mol_from_atoms_and_bonds_invalid_coords_raise_value_error(coords) -> None:
    with pytest.raises(ValueError, match="xyz|coordinates|Coordinates"):
        ST.build_mol_from_atoms_and_bonds(
            atoms=["C", "O"],
            bonds=[_bond_tuple(0, 1, BondType.SINGLE)],
            coords=coords,
        )


def test_replace_substituent_rejects_ring_site() -> None:
    mol = Chem.MolFromSmiles("C1CCCCC1")
    assert mol is not None

    ring_bond = mol.GetBondWithIdx(0)
    start = ring_bond.GetBeginAtomIdx()
    end = ring_bond.GetEndAtomIdx()

    with pytest.raises(ValueError, match="ring bonds"):
        ST.replace_substituent(
            mol,
            query="C",
            replacement="[*]C",
            start_idx=start,
            end_idx=end,
        )


def test_multisite_replacement_is_marked_experimental() -> None:
    mol = Chem.MolFromSmiles("CC")
    assert mol is not None
    assert getattr(ST.replace_multisite_substituent, "__experimental__", False) is True

    with (
        pytest.warns(ExperimentalWarning, match="replace_multisite_substituent"),
        pytest.raises(ValueError, match="at least two"),
    ):
        ST.replace_multisite_substituent(
            mol,
            query="C",
            replacement="[*]C",
        )


@pytest.mark.parametrize("tolerance", [np.nan, np.inf, -0.1, False, np.bool_(True)])
def test_multisite_invalid_tolerance_cannot_disable_geometry_checks(tolerance):
    with pytest.warns(ExperimentalWarning), pytest.raises(ValueError, match="anchor_tolerance"):
        ST.replace_multisite_substituent(
            Chem.MolFromSmiles("FCCF"), "F.F", "*CC*", anchor_tolerance=tolerance
        )


@pytest.mark.parametrize("index", [False, 0.9, "0"])
def test_multisite_marker_indices_are_not_coerced(index):
    with pytest.warns(ExperimentalWarning), pytest.raises(TypeError, match="dummy indices"):
        ST.replace_multisite_substituent(
            Chem.MolFromSmiles("FCCF"), "F.F", "*CC*", replacement_absolute_indices=[index, 3]
        )


def test_replace_all_requires_explicit_boolean():
    with pytest.raises(ValueError, match="replace_all"):
        ST.replace_substituent(Chem.MolFromSmiles("FCCF"), "F", "*O", replace_all="False")


def test_replace_substituent_requires_unambiguous_single_site() -> None:
    mol = Chem.MolFromSmiles("OCCO")
    assert mol is not None

    with pytest.raises(ValueError, match="multiple pendant substituents"):
        ST.replace_substituent(mol, query="O", replacement="[*]C")


def test_replace_substituent_replace_all_is_finite() -> None:
    mol = Chem.MolFromSmiles("OCCO")
    assert mol is not None

    replaced = ST.replace_substituent(
        mol,
        query="O",
        replacement="[*]C",
        replace_all=True,
        attempt_num=2,
        randomSeed=101,
    )

    assert not replaced.HasSubstructMatch(Chem.MolFromSmarts("O"))
    Chem.SanitizeMol(replaced)


def test_replace_substituent_happy_path_returns_sanitizable_molecule() -> None:
    mol = build_rdmol_with_conformer(
        atom_symbols=["C", "C", "O"],
        bonds=[(0, 1, 1), (1, 2, 1)],
        coordinates=[
            (0.0, 0.0, 0.0),
            (1.54, 0.0, 0.0),
            (2.85, 0.0, 0.0),
        ],
    )

    replaced = ST.replace_substituent(
        mol=mol,
        query="O",
        replacement="[*]C",
        replace_all=False,
        randomSeed=101,
        start_idx=1,
        end_idx=2,
    )

    assert replaced.GetNumAtoms() >= 3
    assert replaced.GetNumBonds() >= 2
    Chem.SanitizeMol(replaced)


@pytest.mark.parametrize("stereo", ["E", "Z"])
def test_replace_substituent_double_bond_records_requested_stereo(stereo: str) -> None:
    mol = Chem.MolFromSmiles("FC=O")
    assert mol is not None

    replaced = ST.replace_substituent(
        mol,
        query="O",
        replacement="[*]=[CH](Cl)",
        start_idx=1,
        end_idx=2,
        attempt_num=2,
        randomSeed=101,
        stereo_policy=stereo,
    )

    bond = replaced.GetBondBetweenAtoms(1, 2)
    assert bond is not None
    assert (
        bond.GetStereo()
        == {
            "E": Chem.BondStereo.STEREOE,
            "Z": Chem.BondStereo.STEREOZ,
        }[stereo]
    )
    assert Chem.MolToSmiles(Chem.RemoveHs(replaced)) == {"E": "F/C=C/Cl", "Z": "F/C=C\\Cl"}[stereo]


@pytest.mark.parametrize(
    ("parent", "replacement", "product"),
    [
        ("F[C@](Cl)(Br)C", "*O", "O[C@](Cl)(Br)C"),
        ("C[C@@H](F)Cl", "*O", "C[C@@H](O)Cl"),
        ("CF", "*[C@H](Br)I", "C[C@H](Br)I"),
        ("CF", "Cl[C@](*)(Br)I", "Cl[C@](C)(Br)I"),
        ("F/C=C/Cl", "*O", "O/C=C/Cl"),
        ("CF", "*/C=C\\Cl", "C/C=C\\Cl"),
        ("F/C=C/Cl", "*/C=C/Cl", "Cl/C=C/C=C/Cl"),
        ("C/C=C(/F)Cl", "*Br", "C/C=C(/Br)Cl"),
        ("F[C@](Cl)(Br)C", "*Cl", "ClC(Cl)(Br)C"),
        ("FC=CCl", "*O", "OC=CCl"),
        ("FC(Cl)(Br)C", "*I", "IC(Cl)(Br)C"),
    ],
)
@pytest.mark.parametrize("explicit_h", [False, True])
def test_replacement_preserves_stereo_on_both_sides_of_the_new_bond(
    parent, replacement, product, explicit_h
):
    source = Chem.MolFromSmiles(parent)
    if explicit_h:
        source = Chem.AddHs(source)
    assert AllChem.EmbedMolecule(source, randomSeed=114514) == 0
    before = Chem.MolToSmiles(source)
    coordinates = source.GetConformer().GetPositions()
    result = ST.replace_substituent(
        source, query="F", replacement=replacement, crowding_threshold=0.25, angle_split=6
    )
    expected = Chem.MolToSmiles(Chem.MolFromSmiles(product))
    assert Chem.MolToSmiles(Chem.RemoveHs(result)) == expected
    assert Chem.MolToSmiles(source) == before
    np.testing.assert_array_equal(source.GetConformer().GetPositions(), coordinates)
    assert not any(
        key.startswith("_MolOP") for bond in result.GetBonds() for key in bond.GetPropNames(True)
    )
    if "@" in product or "/" in product:
        from_geometry = Chem.Mol(result)
        Chem.AssignStereochemistryFrom3D(from_geometry, replaceExistingTags=True)
        assert Chem.MolToSmiles(Chem.RemoveHs(from_geometry)) == expected


@pytest.mark.parametrize("host_ids, fragment_ids", [([7], [3]), ([3, 0], [0, 1]), ([0, 0], [5, 5])])
def test_replacement_uses_first_conformers_even_when_ids_do_not_match(host_ids, fragment_ids):
    host = Chem.AddHs(Chem.MolFromSmiles("CCF"))
    fragment = Chem.AddHs(Chem.MolFromSmiles("*CO"))
    for mol, ids in [(host, host_ids), (fragment, fragment_ids)]:
        AllChem.EmbedMultipleConfs(mol, numConfs=len(ids), randomSeed=48)
        for index, (conformer, identifier) in enumerate(zip(mol.GetConformers(), ids, strict=True)):
            conformer.SetId(identifier)
            for atom_index, row in enumerate(conformer.GetPositions() + index * 12):
                conformer.SetAtomPosition(atom_index, row.tolist())
    expected = host.GetConformer().GetPositions()[:2]
    result = ST.replace_substituent(host, "F", fragment, crowding_threshold=0.25)
    assert result.GetNumConformers() == 1
    np.testing.assert_allclose(result.GetConformer().GetPositions()[:2], expected, atol=1e-10)
    assert [c.GetId() for c in host.GetConformers()] == host_ids
    assert [c.GetId() for c in fragment.GetConformers()] == fragment_ids


def test_replace_substituent_accepts_explicit_site_without_query() -> None:
    mol = Chem.MolFromSmiles("CCO")
    assert mol is not None

    replaced = ST.replace_substituent(
        mol,
        query=None,
        replacement="[*]C",
        start_idx=1,
        end_idx=2,
        attempt_num=1,
    )

    assert not replaced.HasSubstructMatch(Chem.MolFromSmarts("O"))
    Chem.SanitizeMol(replaced)
