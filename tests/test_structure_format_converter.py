import sys
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from molop.structure import FormatConverter as fc


sys.path.append(str(Path(__file__).resolve().parent))

from _helpers_structure import build_methane_rdmol, build_water_rdmol


def test_rdmol_to_omol_roundtrip_atom_count() -> None:
    rdmol = build_water_rdmol()

    omol = fc.rdmol_to_omol(rdmol)

    assert omol.OBMol.NumAtoms() == rdmol.GetNumAtoms()


def test_omol_to_rdmol_by_graph_returns_sanitizable_mol() -> None:
    source = build_methane_rdmol()
    omol = fc.rdmol_to_omol(source)

    converted = fc.omol_to_rdmol_by_graph(omol)

    assert converted is not None
    assert converted.GetNumAtoms() == source.GetNumAtoms()
    assert converted.GetNumBonds() == source.GetNumBonds()
    Chem.SanitizeMol(converted)


def test_validate_rdmol_accepts_expected_charge_and_radical() -> None:
    methane = build_methane_rdmol()

    assert fc.validate_rdmol(methane, total_charge=0, total_radical=0)
    assert not fc.validate_rdmol(methane, total_charge=1, total_radical=0)


def test_validate_rdmol_singlet_normalization_rule() -> None:
    singlet_carbene = Chem.MolFromSmiles("[CH2]")

    assert singlet_carbene is not None
    assert sum(atom.GetNumRadicalElectrons() for atom in singlet_carbene.GetAtoms()) == 2
    assert fc.validate_rdmol(singlet_carbene, total_charge=0, total_radical=0)
    assert not fc.validate_rdmol(singlet_carbene, total_charge=0, total_radical=1)


def test_omol_to_rdmol_uses_molblock_path_when_valid(monkeypatch: pytest.MonkeyPatch) -> None:
    source = build_water_rdmol()
    omol = fc.rdmol_to_omol(source)
    # Supply a known valid record. Some native Open Babel writers emit
    # bonds with zero endpoints, which correctly triggers the graph path.
    block = Chem.MolToMolBlock(source)

    def write_valid_record(self, fmt):
        assert fmt == "mol"
        return block

    monkeypatch.setattr(type(omol), "write", write_valid_record)

    def fail_if_called(_omol: object) -> None:
        raise AssertionError("graph fallback should not be called for valid molblock path")

    monkeypatch.setattr(fc, "omol_to_rdmol_by_graph", fail_if_called)

    converted = fc.omol_to_rdmol(omol, total_charge=0, total_radical=0)

    assert converted is not None
    assert converted.GetNumAtoms() == source.GetNumAtoms()
    assert converted.GetNumBonds() == source.GetNumBonds()


def test_omol_to_rdmol_falls_back_to_graph_when_molblock_invalid() -> None:
    source = build_methane_rdmol()
    omol = fc.rdmol_to_omol(source)

    with (
        patch.object(fc.Chem, "MolFromMolBlock", return_value=None) as reader,
        patch.object(fc, "omol_to_rdmol_by_graph", wraps=fc.omol_to_rdmol_by_graph) as fallback,
    ):
        converted = fc.omol_to_rdmol(omol, total_charge=0, total_radical=0)

    reader.assert_called_once()
    fallback.assert_called_once_with(omol)
    assert converted is not None
    assert converted.GetNumAtoms() == source.GetNumAtoms()
    assert converted.GetNumBonds() == source.GetNumBonds()
    Chem.SanitizeMol(converted)


def test_rdmol_to_gjf_geom_has_expected_block_shape() -> None:
    methane = build_methane_rdmol()

    block = fc.rdmol_to_gjf_geom(methane, total_radical=0)

    lines = block.splitlines()
    assert len(lines) == methane.GetNumAtoms() + 1

    charge_text, multiplicity_text = lines[0].split()
    assert int(charge_text) == 0
    assert int(multiplicity_text) == 1

    for idx, line in enumerate(lines[1:]):
        tokens = line.split()
        assert len(tokens) == 4
        assert tokens[0] == methane.GetAtomWithIdx(idx).GetSymbol()
        float(tokens[1])
        float(tokens[2])
        float(tokens[3])


def test_rdmol_to_gjf_connectivity_uses_one_based_indices() -> None:
    methane = build_methane_rdmol()

    block = fc.rdmol_to_gjf_connectivity(methane)

    lines = block.splitlines()
    assert len(lines) == methane.GetNumAtoms()
    assert sum((len(line.split()) - 1) // 2 for line in lines) == methane.GetNumBonds()
    atom_count = methane.GetNumAtoms()

    for expected_idx, line in enumerate(lines, start=1):
        tokens = line.split()
        assert tokens[0] == str(expected_idx)
        assert (len(tokens) - 1) % 2 == 0
        for offset in range(1, len(tokens), 2):
            neighbor_idx = int(tokens[offset])
            bond_order = float(tokens[offset + 1])
            assert expected_idx < neighbor_idx <= atom_count
            assert bond_order > 0


@pytest.mark.parametrize(
    "smiles",
    [
        "[H]",
        "[O]",
        "[O-]",
        "[C]",
        "[CH3]",
        "[nH]1cccc1",
        "[NH4+]",
        "[13CH3]CO",
        "F[C@H](Br)I",
        "[C@@H](F)(Cl)Br",
        "F/C(Cl)=C(/Br)I",
        "C/C=C\\C",
        "CC=CC",
        "[Pt@SP1](F)(Cl)(Br)I",
        "[Pt@SP2](F)(Cl)(Br)I",
        "[Pt@SP3](F)(Cl)(Br)I",
        "[NH3]->[Cu+2]",
    ],
)
def test_openbabel_graph_roundtrip(smiles: str) -> None:
    graph = Chem.MolFromSmiles(smiles)
    expected = Chem.MolToSmiles(graph)
    charge = Chem.GetFormalCharge(graph)
    radicals = sum(atom.GetNumRadicalElectrons() for atom in graph.GetAtoms())
    sources = [fc.rdmol_to_omol(graph)]
    if "->" not in smiles:
        sources.append(fc.pybel.readstring("smi", smiles))
    for omol in sources:
        for restored in (
            fc.omol_to_rdmol_by_graph(omol),
            fc.omol_to_rdmol(omol, charge, radicals),
        ):
            assert restored is not None
            assert restored.GetNumConformers() == 0
            assert Chem.MolToSmiles(restored) == expected
            assert [a.GetTotalNumHs() for a in restored.GetAtoms()] == [
                a.GetTotalNumHs() for a in graph.GetAtoms()
            ]


@pytest.mark.parametrize("smiles", ["F[C@H](Cl)Br", "F/C=C/Cl", "F/C(Cl)=C(/Br)I"])
@pytest.mark.parametrize("invert", [False, True])
def test_openbabel_preserves_supplied_stereo_and_exact_coordinates(smiles: str, invert: bool):
    graph = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(graph, randomSeed=42) == 0
    graph = Chem.RenumberAtoms(graph, list(reversed(range(graph.GetNumAtoms()))))
    if invert:
        if "@" in smiles:
            center = next(a for a in graph.GetAtoms() if a.GetChiralTag())
            center.InvertChirality()
        else:
            bond = next(b for b in graph.GetBonds() if b.GetStereo())
            tag = (
                Chem.BondStereo.STEREOZ
                if bond.GetStereo() == Chem.BondStereo.STEREOE
                else Chem.BondStereo.STEREOE
            )
            bond.SetStereo(tag)
            Chem.SetDoubleBondNeighborDirections(graph)
    expected = Chem.MolToSmiles(graph)
    positions = graph.GetConformer().GetPositions()
    omol = fc.rdmol_to_omol(graph)
    for restored in (fc.omol_to_rdmol_by_graph(omol), fc.omol_to_rdmol(omol)):
        assert restored is not None
        assert Chem.MolToSmiles(restored) == expected
        np.testing.assert_allclose(
            restored.GetConformer().GetPositions(), positions, atol=1e-12, rtol=0
        )
