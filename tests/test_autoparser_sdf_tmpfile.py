from pathlib import Path

import pytest
from rdkit import Chem

from molop.io import AutoParser, AutoTextParser


def test_autoparser_sdf_tmpfile(tmp_path: Path) -> None:
    path = tmp_path / "example.sdf"
    mol = Chem.MolFromSmiles("CCO")
    mol_block = Chem.MolToMolBlock(mol)
    path.write_text(f"{mol_block}\n$$$$\n", encoding="utf-8")
    batch = AutoParser(str(path))
    assert len(batch) > 0
    assert len(batch[0]) > 0
    last_frame = batch[0][-1]
    atoms = getattr(last_frame, "atoms", None)
    coords = getattr(last_frame, "coords", None)
    assert atoms is not None and len(atoms) > 0
    assert coords is not None


@pytest.mark.parametrize("level,smiles", [("atom", "CCC"), ("bond", "CCCC")])
def test_malformed_property_cannot_hide_later_columns_or_records(tmp_path, level, smiles):
    molecule = Chem.MolFromSmiles(smiles)
    molecule.SetProp(f"{level}.dprop.too_long", "0 1 2 3")
    molecule.SetProp(f"{level}.iprop.overflow", "1 2147483648 2")
    molecule.SetProp(f"{level}.bprop.invalid", "0 2 1")
    molecule.SetProp(f"{level}.iprop.count", "-2 n/a 3")
    molecule.SetProp(f"{level}.bprop.mask", "1 0 n/a")
    molecule.SetProp(f"{level}.prop.site.label", "[?] A ? B")
    molecule.SetProp("source", "first")
    next_mol = Chem.MolFromSmiles("O")
    next_mol.SetProp("source", "second")
    path = tmp_path / "mixed-properties.sdf"
    path.write_text(Chem.SDWriter.GetText(molecule) + Chem.SDWriter.GetText(next_mol))
    first, second = AutoParser(path, n_jobs=1)[0]
    assert second.rdmol.GetProp("source") == "second"
    restored = AutoTextParser(first.format_transform("sdf"), parser_detection="sdf")[0]
    for graph in [first.rdmol, restored.rdmol]:
        assert graph.GetProp("source") == "first"
        assert graph.GetProp(f"{level}.dprop.too_long") == "0 1 2 3"
        a, b, c = graph.GetAtoms() if level == "atom" else graph.GetBonds()
        assert a.GetIntProp("count") == -2 and c.GetIntProp("count") == 3
        assert a.GetBoolProp("mask") and not b.GetBoolProp("mask")
        assert a.GetProp("site.label") == "A" and c.GetProp("site.label") == "B"
        assert not b.HasProp("count") and not c.HasProp("mask") and not b.HasProp("site.label")
        for name in ("too_long", "overflow", "invalid"):
            assert not any(site.HasProp(name) for site in (a, b, c))
