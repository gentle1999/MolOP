"""Extensible bond-order records follow the atomic-population container contract."""

import json

import numpy as np
import pytest
from pydantic import ValidationError
from rdkit import Chem

from molop import AutoTextParser
from molop.io.base_models.ChemFileFrame import BaseCalcFrame
from molop.io.base_models.data_classes import BondOrderMatrix as ExportedBondOrderMatrix
from molop.io.base_models.DataClasses import BondOrderMatrix, BondOrders
from molop.structure.serialization import restore_topology_annotations
from molop.unit import atom_ureg


def test_arbitrary_bond_order_schemes_keep_matrix_and_provenance_together():
    matrix = np.array([[np.nan, 0.0], [0.0, np.nan]])
    record = BondOrderMatrix(
        scheme="qtaim_delocalization_index",
        values=matrix,
        spin_channel="alpha",
        source_label="Observed pair index",
        print_threshold=0.05,
        missing_reason="pair not printed",
        metadata={"source_option": "custom"},
    )
    orders = BondOrders(bond_orders={"custom_pair_index": record})
    assert ExportedBondOrderMatrix is BondOrderMatrix
    assert orders["custom_pair_index"] is record
    assert orders.get_bond_order("absent") is None
    assert orders.bond_order_names == ["custom_pair_index"]
    assert len(orders) == 1
    assert set(orders.model_dump()) == {"bond_orders"}
    dumped = orders.to_unitless_dump()
    assert dumped["bond_orders"]["custom_pair_index"]["values"] == [[None, 0], [0, None]]
    assert dumped["bond_orders"]["custom_pair_index"]["print_threshold"] == 0.05
    binary = orders.to_unitless_dump_with_unit_keys(array_mode="ndarray")
    assert np.isnan(binary["bond_orders"]["custom_pair_index"]["values"][0, 0])
    tensor = orders.to_property_bundle().tensor_properties["custom_pair_index"]
    assert tensor.metadata["scheme"] == record.scheme
    assert tensor.metadata["spin_channel"] == "alpha"
    assert tensor.metadata["source_label"] == record.source_label
    assert tensor.metadata["missing_reason"] == record.missing_reason
    assert tensor.metadata["source_metadata"] == record.metadata
    json.dumps(dumped, allow_nan=False)
    json.dumps(orders.to_property_bundle().to_unitless_dump_with_unit_keys(), allow_nan=False)
    assert np.isnan(matrix[0, 0])


def test_bond_order_records_validate_atom_alignment_without_a_scheme_allowlist():
    assert len(BondOrders()) == 0
    with pytest.raises(ValidationError, match="non-empty"):
        BondOrderMatrix(scheme="custom", values=np.empty((0, 0)))
    with pytest.raises(ValidationError, match="same shape"):
        BondOrders(
            bond_orders={
                "first": BondOrderMatrix(scheme="first", values=np.eye(2)),
                "second": BondOrderMatrix(scheme="second", values=np.eye(3)),
            }
        )
    with pytest.raises(ValidationError, match="Extra inputs"):
        BondOrders.model_validate({"mayer_bond_order": np.eye(2)})
    with pytest.raises(ValidationError, match="frame atom count"):
        BaseCalcFrame(
            atoms=[1, 1],
            coords=np.zeros((2, 3)) * atom_ureg.angstrom,
            bond_orders=BondOrders(
                bond_orders={
                    "custom": BondOrderMatrix(scheme="custom", values=np.eye(3)),
                }
            ),
        )


@pytest.mark.parametrize("observed", [0.0, 0.75, np.nan])
def test_rdkit_embedding_discovers_custom_schemes_and_preserves_observed_zero(observed):
    frame = BaseCalcFrame(
        qm_software="Custom",
        atoms=[1, 1],
        coords=np.array([[0, 0, 0], [0, 0, 0.74]]) * atom_ureg.angstrom,
        bond_orders=BondOrders(
            bond_orders={
                "custom_pair_index": BondOrderMatrix(
                    scheme="custom",
                    values=np.array([[np.nan, observed], [observed, np.nan]]),
                ),
            }
        ),
    )
    mol = frame.qm_embedded_rdmol()
    assert mol.GetNumBonds() == 1
    bond = mol.GetBondBetweenAtoms(0, 1)
    name = "CUSTOM_PAIR_INDEX_BY_CUSTOM"
    if np.isnan(observed):
        assert not bond.HasProp(name)
    else:
        assert bond.GetDoubleProp(name) == observed


@pytest.mark.parametrize("nonbonded_value", [-0.15, 0.0008])
def test_rdkit_embedding_does_not_turn_pair_indices_into_chemical_bonds(nonbonded_value):
    values = np.array([[0, 0.9, -0.1], [0.9, 0, nonbonded_value], [-0.1, nonbonded_value, 0]])
    frame = BaseCalcFrame(
        qm_software="Custom",
        atoms=[8, 1, 1],
        coords=np.array([[0, 0, 0], [0.96, 0, 0], [-0.24, 0.93, 0]]) * atom_ureg.angstrom,
        bonds=[(0, 1, 1, 0), (0, 2, 1, 0)],
        formal_charges=[0, 0, 0],
        formal_num_radicals=[0, 0, 0],
        bond_orders=BondOrders(
            bond_orders={"custom": BondOrderMatrix(scheme="custom", values=values)}
        ),
    )
    embedded = frame.qm_embedded_rdmol()
    assert embedded.GetNumBonds() == 2
    assert embedded.GetBondBetweenAtoms(1, 2) is None
    assert embedded.GetBondBetweenAtoms(0, 2).GetDoubleProp("CUSTOM_BY_CUSTOM") == -0.1
    assert frame.bond_orders["custom"].values[1, 2] == nonbonded_value
    assert frame.rdmol.GetNumBonds() == 2
    assert not frame.rdmol.GetBondBetweenAtoms(0, 2).HasProp("CUSTOM_BY_CUSTOM")


def test_sparse_bond_property_lists_work_without_rdkit_bond_list_helper(monkeypatch):
    values = np.array([[0, 0, np.nan], [0, 0, 0.25], [np.nan, 0.25, 0]])
    frame = BaseCalcFrame(
        qm_software="Custom",
        atoms=[8, 1, 1],
        coords=np.array([[0, 0, 0], [0.96, 0, 0], [-0.24, 0.93, 0]]) * atom_ureg.angstrom,
        bonds=[(0, 1, 1, 0), (0, 2, 1, 0)],
        formal_charges=[0, 0, 0],
        formal_num_radicals=[0, 0, 0],
        bond_orders=BondOrders(
            bond_orders={"custom": BondOrderMatrix(scheme="custom", values=values)}
        ),
    )
    name = "CUSTOM_BY_CUSTOM"
    key = f"bond.dprop.{name}"
    # An earlier annotation on the supplied graph cannot fill a missing measurement.
    supplied = frame.rdmol
    supplied.GetBondWithIdx(1).SetDoubleProp(name, 1.25)
    frame._set_provided_topology(supplied)
    monkeypatch.delattr(Chem, "CreateBondDoublePropertyList", raising=False)
    embedded = frame.qm_embedded_rdmol()
    assert embedded.GetProp(key) == "0 n/a"
    assert embedded.GetBondWithIdx(0).GetDoubleProp(name) == 0
    assert not embedded.GetBondWithIdx(1).HasProp(name)
    assert not frame.rdmol.HasProp(key)
    assert frame.rdmol.GetBondWithIdx(1).GetDoubleProp(name) == 1.25
    block = frame.to_population_embedded_SDF_block()
    assert f"<{key}>" in block and "\n0 n/a\n" in block
    restored = AutoTextParser(block, parser_detection="sdf")[0].rdmol
    assert restored.GetBondWithIdx(0).GetDoubleProp(name) == 0
    assert not restored.GetBondWithIdx(1).HasProp(name)


@pytest.mark.parametrize("level,smiles", [("atom", "CCC"), ("bond", "CCCC")])
@pytest.mark.parametrize(
    "raw,expected",
    [
        ("[?] 0 ?\n-2.5e-3", [0.0, None, -0.0025]),
        ("0 n/a -0.5", [0.0, None, -0.5]),
        ("1 2", [None] * 3),
        ("1 2 bad", [None] * 3),
        ("1 inf 3", [None] * 3),
        ("nan 0 0", [None] * 3),
        ("1 1e400 0", [None] * 3),
        ("0 1 2 3", [None] * 3),
    ],
)
def test_sdf_reader_never_assigns_a_partial_numeric_column(level, smiles, raw, expected):
    mol = Chem.MolFromSmiles(smiles)
    field = f"{level}.dprop.custom"
    mol.SetProp(field, raw)
    mol.SetProp(f"{level}.dprop.valid", "4 5 6")
    parsed = AutoTextParser(Chem.SDWriter.GetText(mol), parser_detection="sdf")[0].rdmol
    # Compare an in-memory graph with the actual SD file path through RDKit.
    restore_topology_annotations(mol)
    for graph in (mol, parsed):
        sites = graph.GetAtoms() if level == "atom" else graph.GetBonds()
        assert [
            site.GetDoubleProp("custom") if site.HasProp("custom") else None for site in sites
        ] == expected
        assert [site.GetDoubleProp("valid") for site in sites] == [4, 5, 6]
        assert graph.GetProp(field) == raw


@pytest.mark.parametrize("level,smiles", [("atom", "CCC"), ("bond", "CCCC")])
@pytest.mark.parametrize(
    "raw,expected",
    [
        ("[H] n/a [Cl-]", ["[H]", None, "[Cl-]"]),
        ("[?] [H] ? [Cl-]", ["[H]", None, "[Cl-]"]),
        ("[?] [H] n/a [Cl-]", ["[H]", "n/a", "[Cl-]"]),
    ],
)
def test_sdf_string_columns_distinguish_bracketed_labels_from_missing_markers(
    level, smiles, raw, expected
):
    mol = Chem.MolFromSmiles(smiles)
    field = f"{level}.prop.custom.label"
    mol.SetProp(field, raw)
    parsed = AutoTextParser(Chem.SDWriter.GetText(mol), parser_detection="sdf")[0].rdmol
    sites = parsed.GetAtoms() if level == "atom" else parsed.GetBonds()
    assert [
        site.GetProp("custom.label") if site.HasProp("custom.label") else None for site in sites
    ] == expected
    assert parsed.GetProp(field) == raw


@pytest.mark.parametrize("level,smiles", [("atom", "CCC"), ("bond", "CCCC")])
def test_sdf_typed_columns_validate_boolean_and_integer_ranges_independently(level, smiles):
    mol = Chem.MolFromSmiles(smiles)
    invalid = {
        "iprop.overflow": "0 1 2147483648",
        "iprop.underflow": "-2147483649 1 2",
        "iprop.partial": "0 1 2.0",
        "dprop.grouping": "0 1_000 2",
        "bprop.out_of_range": "0 1 2",
    }
    for key, value in invalid.items():
        mol.SetProp(f"{level}.{key}", value)
    mol.SetProp(f"{level}.iprop.count", "-2147483648 n/a 2147483647")
    mol.SetProp(f"{level}.bprop.flag", "[?] 1 ? 0")
    graph = AutoTextParser(Chem.SDWriter.GetText(mol), parser_detection="sdf")[0].rdmol
    sites = list(graph.GetAtoms() if level == "atom" else graph.GetBonds())
    assert [site.GetIntProp("count") if site.HasProp("count") else None for site in sites] == [
        -(2**31),
        None,
        2**31 - 1,
    ]
    assert sites[0].GetBoolProp("flag") is True
    assert not sites[1].HasProp("flag")
    assert sites[2].GetBoolProp("flag") is False
    for key, value in invalid.items():
        assert graph.GetProp(f"{level}.{key}") == value
        assert not any(site.HasProp(key.split(".")[1]) for site in sites)


def test_embedding_refuses_unverified_order_even_for_same_element_sites():
    # The two hydrogen positions have different measured bond orders.
    frame = BaseCalcFrame(
        qm_software="Custom",
        atoms=[8, 1, 1],
        coords=np.array([[0, 0, 0], [0.96, 0, 0], [-0.24, 0.93, 0]]) * atom_ureg.angstrom,
        bond_orders=BondOrders(
            bond_orders={
                "custom": BondOrderMatrix(
                    scheme="custom",
                    values=np.array([[0, 0.90, 0.81], [0.90, 0, 0], [0.81, 0, 0]]),
                )
            }
        ),
    )
    graph = Chem.RWMol(Chem.MolFromXYZBlock(frame.to_XYZ()))
    graph.AddBond(0, 1, Chem.BondType.SINGLE)
    graph.AddBond(0, 2, Chem.BondType.SINGLE)
    frame._apply_reconstruction_result(Chem.RenumberAtoms(graph, [0, 2, 1]))
    assert frame.source_to_topology_atom_permutation is None
    with pytest.raises(ValueError, match="atom order"):
        frame.qm_embedded_rdmol()
    with pytest.raises(ValueError, match="atom order"):
        frame.to_population_embedded_SDF_block()
    plain = frame.qm_embedded_rdmol(embed_bond_orders=False)
    assert plain.GetNumBonds() == 2
    assert not plain.GetBondWithIdx(0).HasProp("CUSTOM_BY_CUSTOM")
