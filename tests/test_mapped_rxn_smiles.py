from __future__ import annotations

from typing import Any

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import rdChemReactions

from molop.io.base_models.ChemFileFrame import BaseCalcFrame
from molop.io.base_models.DataClasses import Vibrations
from molop.unit import atom_ureg


def _molecule(smiles: str) -> Chem.Mol:
    molecule = Chem.MolFromSmiles(smiles)
    assert molecule is not None
    return molecule


def _atom_maps(smiles: str) -> list[int]:
    molecule = _molecule(smiles)
    return [atom.GetAtomMapNum() for atom in molecule.GetAtoms()]


def test_to_reaction_uses_one_based_source_atom_order(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    endpoints = (_molecule("C.C"), _molecule("CC"))
    monkeypatch.setattr(
        BaseCalcFrame,
        "possible_pre_post_ts",
        lambda self, **_kwargs: endpoints,
    )

    reaction = BaseCalcFrame().to_reaction()
    assert isinstance(reaction, rdChemReactions.ChemicalReaction)
    reactant_smiles, product_smiles = BaseCalcFrame().to_mapped_rxn_smiles().split(">>")

    assert _atom_maps(reactant_smiles) == [1, 2]
    assert _atom_maps(product_smiles) == [1, 2]
    assert [atom.GetAtomMapNum() for atom in endpoints[0].GetAtoms()] == [0, 0]
    assert [atom.GetAtomMapNum() for atom in endpoints[1].GetAtoms()] == [0, 0]


def test_to_mapped_rxn_smiles_exports_from_a_chemical_reaction(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    endpoints = (_molecule("C.C"), _molecule("CC"))
    captured: dict[str, object] = {}

    monkeypatch.setattr(
        BaseCalcFrame,
        "possible_pre_post_ts",
        lambda self, **_kwargs: endpoints,
    )

    def fake_reaction_to_smiles(
        reaction: rdChemReactions.ChemicalReaction,
        canonical: bool = True,
    ) -> str:
        captured["reaction"] = reaction
        captured["canonical"] = canonical
        assert reaction.GetNumReactantTemplates() == 2
        assert reaction.GetNumProductTemplates() == 1
        assert [
            atom.GetAtomMapNum()
            for template_index in range(reaction.GetNumReactantTemplates())
            for atom in reaction.GetReactantTemplate(template_index).GetAtoms()
        ] == [1, 2]
        return "exported-by-reaction"

    monkeypatch.setattr(rdChemReactions, "ReactionToSmiles", fake_reaction_to_smiles)

    assert BaseCalcFrame().to_mapped_rxn_smiles() == "exported-by-reaction"
    assert isinstance(captured["reaction"], rdChemReactions.ChemicalReaction)
    assert captured["canonical"] is False


def test_to_mapped_rxn_smiles_can_select_additional_endpoint_sampling(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    frame = BaseCalcFrame()
    standard = (_molecule("C.C"), _molecule("CC"))
    additional = (_molecule("C.C"), _molecule("C=C"))
    calls: dict[str, Any] = {}

    def fake_possible(
        self: BaseCalcFrame,
        show_3D: bool = False,
        **_kwargs: Any,
    ) -> tuple[Chem.Mol, Chem.Mol]:
        assert self is frame
        calls["show_3D"] = show_3D
        return standard

    def fake_additional(
        self: BaseCalcFrame,
        pre: Chem.Mol,
        post: Chem.Mol,
        **_kwargs: Any,
    ) -> tuple[Chem.Mol, Chem.Mol]:
        assert self is frame
        assert (pre, post) == standard
        calls["additional"] = True
        return additional

    monkeypatch.setattr(BaseCalcFrame, "possible_pre_post_ts", fake_possible)
    monkeypatch.setattr(BaseCalcFrame, "additional_pre_post_ts", fake_additional)

    reaction_smiles = frame.to_mapped_rxn_smiles(additional=True)

    assert calls == {"show_3D": True, "additional": True}
    assert _atom_maps(reaction_smiles.split(">>")[0]) == [1, 2]
    assert _atom_maps(reaction_smiles.split(">>")[1]) == [1, 2]


def test_to_reaction_rejects_nonconserved_atom_order(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(
        BaseCalcFrame,
        "possible_pre_post_ts",
        lambda self, **_kwargs: (_molecule("CO"), _molecule("OC")),
    )

    with pytest.raises(ValueError, match="same atom order"):
        BaseCalcFrame().to_reaction()


@pytest.mark.parametrize(
    "left,right,reason",
    [
        ("", "", "at least one atom"),
        ("CO", "C", "same number of atoms"),
        ("OC", "O.C", "source frame atom order"),
    ],
)
def test_invalid_endpoints_cannot_produce_a_mapped_reaction(monkeypatch, left, right, reason):
    frame = BaseCalcFrame(atoms=[6, 8], coords=np.zeros((2, 3)) * atom_ureg.angstrom)
    monkeypatch.setattr(
        BaseCalcFrame,
        "possible_pre_post_ts",
        lambda self, **_kwargs: (_molecule(left), _molecule(right)),
    )
    with pytest.raises(ValueError, match=reason):
        frame.to_mapped_rxn_smiles()


@pytest.mark.parametrize(
    "left,right,changed",
    [
        ("C.C", "CC", {(0, 1)}),
        ("CC", "C.C", {(0, 1)}),
        ("C.CC", "CC.C", {(0, 1), (1, 2)}),
        ("F/C=C/Cl", "FCCCl", {(1, 2)}),
        ("C=C", "CC", {(0, 1)}),
        ("CC", "CC", set()),
        ("C.O", "OC", set()),
    ],
)
def test_difference_graph_compares_bonds_in_source_order(monkeypatch, left, right, changed):
    endpoints = _molecule(left), _molecule(right)
    original = [Chem.MolToSmiles(x) for x in endpoints]
    atoms = [atom.GetAtomicNum() for atom in endpoints[0].GetAtoms()]
    frequencies = np.ones(max(1, 3 * len(atoms) - 6))
    frequencies[0] = -1
    frame = BaseCalcFrame(
        atoms=atoms,
        coords=np.zeros((len(atoms), 3)) * atom_ureg.angstrom,
        vibrations=Vibrations(frequencies=frequencies / atom_ureg.cm),
    )
    monkeypatch.setattr(BaseCalcFrame, "possible_pre_post_ts", lambda self, **kwargs: endpoints)
    difference = frame.to_diff_rdmol()
    assert [Chem.MolToSmiles(x) for x in endpoints] == original
    if not changed:
        assert difference is None
        return
    assert difference is not None
    assert [atom.GetAtomicNum() for atom in difference.GetAtoms()] == atoms
    zero_bonds = {
        tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))): b
        for b in difference.GetBonds()
        if b.GetBondType() == Chem.BondType.ZERO
    }
    assert set(zero_bonds) == changed
    assert all(b.GetStereo() == Chem.BondStereo.STEREONONE for b in zero_bonds.values())
