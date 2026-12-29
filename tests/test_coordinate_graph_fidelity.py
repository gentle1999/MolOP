"""Independent CTAB inputs and graph-preserving structure conversions."""

import warnings

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import rdDepictor

from molop import AutoFileParser, AutoTextParser
from molop.io.base_models.Molecule import Molecule
from molop.io.codec_exceptions import FormatMismatchError


def _sdf(text):
    return AutoTextParser(text, parser_detection="sdf")[0]


@pytest.mark.parametrize("number", [1000, 12345, 100000])
def test_v2000_never_truncates_overwide_mapping_numbers(number):
    lines = Chem.MolToMolBlock(Chem.MolFromSmiles("CO")).splitlines()
    lines[4] = lines[4][:60] + str(number) + lines[4][63:]
    with pytest.raises(FormatMismatchError, match="atom map"):
        _sdf("\n".join(lines))

    good = AutoTextParser(f"[13CH3:{number}]O", parser_detection="smi")[0]
    block = good.format_transform("sdf")
    assert "V3000" in block
    atom = _sdf(block).rdmol.GetAtomWithIdx(0)
    assert atom.GetAtomMapNum() == number and atom.GetIsotope() == 13


def test_v2000_mapping_at_field_limit_allows_a_reaction_flag():
    lines = Chem.MolToMolBlock(Chem.MolFromSmiles("CO")).splitlines()
    lines[4] = lines[4][:60] + "999001000"
    assert _sdf("\n".join(lines)).rdmol.GetAtomWithIdx(0).GetAtomMapNum() == 999


@pytest.mark.parametrize("v3000", [False, True])
@pytest.mark.parametrize("symbol", ["B", "N", "O", "F", "P", "S", "Cl", "Br", "I"])
def test_zero_valence_mol_does_not_turn_into_a_hydride(v3000, symbol):
    # Plain external MOL with no explicit spin and an explicit ban on implicit H.
    mol = Chem.MolFromSmiles(f"[{symbol}]")
    mol.GetAtomWithIdx(0).SetNumRadicalElectrons(0)
    source = _sdf(Chem.MolToMolBlock(mol, forceV3000=v3000))
    assert source.rdmol.GetAtomWithIdx(0).GetTotalNumHs() == 0
    with pytest.warns(RuntimeWarning, match="spin multiplicity"):
        result = source.format_transform("smi", return_report=True)
    assert result.value == f"[{symbol}]"
    assert "smi_spin" in {w.code for w in result.warnings}
    atom = AutoTextParser(result.value, parser_detection="smi")[0].rdmol.GetAtomWithIdx(0)
    assert atom.GetSymbol() == symbol and atom.GetTotalNumHs() == 0
    assert source.formal_num_radicals == [0] and source.multiplicity == 1


@pytest.mark.parametrize("v3000", [False, True])
@pytest.mark.parametrize("smiles", ["N", "O", "Cl", "[OH-]", "[NH4+]", "c1cc[nH]c1"])
def test_mol_with_hydrogens_does_not_acquire_an_open_shell(v3000, smiles):
    graph = Chem.MolFromSmiles(smiles)
    source = _sdf(Chem.MolToMolBlock(graph, forceV3000=v3000))
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        restored = AutoTextParser(source.format_transform("smi"), parser_detection="smi")[0]
        assert restored.multiplicity == 1
        assert Chem.MolToSmiles(restored.rdmol) == Chem.MolToSmiles(graph)


def _carbene(v3000, *, singlet):
    graph = Chem.MolFromSmiles("[CH2].[CH3]")
    block = Chem.MolToMolBlock(graph, forceV3000=v3000)
    if not singlet:
        return block
    if v3000:
        return block.replace("M  V30 1 C", "M  V30 23 C").replace("RAD=3", "rad=+1")
    return block.replace("M  RAD  2   1   3", "M  RAD  2   1   1")


@pytest.mark.parametrize("v3000", [False, True])
def test_singlet_and_triplet_carbene_have_different_spin_and_do_not_leak_between_records(
    v3000, tmp_path
):
    first = _carbene(v3000, singlet=True)
    second = _carbene(v3000, singlet=False)
    path = tmp_path / "spin.sdf"
    path.write_text(first + "$$$$\n" + second + "$$$$\n", encoding="utf8")
    parsed = AutoFileParser(path)
    assert [f.formal_num_radicals for f in parsed] == [[2, 1], [2, 1]]
    assert [f.multiplicity for f in parsed] == [2, 4]
    assert AutoFileParser(path, only_last_frame=True)[0].multiplicity == 4
    text = parsed.format_transform("sdf", frame="all")
    assert text.count("RAD=1") == 1
    assert [f.multiplicity for f in AutoTextParser(text)] == [2, 4]
    for source in (parsed[0], Molecule.model_validate(parsed[0].model_dump())):
        assert _sdf(source.topology_v3000_molblock).multiplicity == 2
        assert "RAD=1" in source.format_transform("sdf")
    with pytest.warns(UserWarning, match="inconsistent SDF record"):
        alternate = parsed[0].format_transform("sdf", engine="openbabel")
    assert "RAD=1" in alternate and _sdf(alternate).multiplicity == 2
    with pytest.warns(RuntimeWarning, match="multiplicity from 2 to 4"):
        result = parsed[0].format_transform("smi", return_report=True)
    assert "smi_spin" in {note.code for note in result.warnings}


def test_atomic_singlet_restores_native_rad_code_even_if_rdkit_omits_it():
    record = Chem.MolToMolBlock(Chem.MolFromSmiles("[O]"))
    source = _sdf(record.replace("M  END", "M  RAD  1   1   1\nM  END"))
    assert source.formal_num_radicals == [2]
    assert source.multiplicity == 1
    output = source.format_transform("sdf")
    assert any("RAD=1" in row and " O " in row for row in output.splitlines())
    assert _sdf(output).multiplicity == 1


@pytest.mark.parametrize("engine", ["rdkit", "openbabel"])
@pytest.mark.parametrize("layout", ["none", "zero", "line", "normal", "swapped"])
def test_sdf_retains_both_tetrahedral_and_ez_assignments_across_drawings(layout, engine):
    graph = Chem.MolFromSmiles("C[C@H](F)/C=C(/Cl)Br")
    expected = Chem.MolToSmiles(graph)
    if layout != "none":
        rdDepictor.Compute2DCoords(graph)
        conf = graph.GetConformer()
        if layout in ("zero", "line"):
            for i in range(graph.GetNumAtoms()):
                conf.SetAtomPosition(i, (float(i) if layout == "line" else 0.0, 0.0, 0.0))
        if layout == "swapped":
            positions = conf.GetPositions()
            conf.SetAtomPosition(5, positions[6])
            conf.SetAtomPosition(6, positions[5])
        before = conf.GetPositions()
    source = Molecule.from_rdmol(graph)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "Open Babel returned an inconsistent SDF record")
        block = source.format_transform("sdf", engine=engine)
    restored = _sdf(block)
    assert restored.format_transform("smi") == expected
    assert restored.rdmol.GetBondWithIdx(3).GetStereo() == graph.GetBondWithIdx(3).GetStereo()
    if layout == "none":
        assert graph.GetNumConformers() == 0
    else:
        np.testing.assert_allclose(restored.coords.m, before, rtol=0, atol=5.1e-5)
        np.testing.assert_array_equal(graph.GetConformer().GetPositions(), before)


@pytest.mark.parametrize("kind", ["HYDROGEN", "ZERO", "QUINTUPLE", "ONEANDAHALF"])
def test_warning_names_unsupported_smiles_bonds_and_keeps_source_graph(kind):
    graph = Chem.RWMol(Chem.MolFromSmiles("[Mo].[Mo]"))
    bond_type = getattr(Chem.BondType, kind)
    graph.AddBond(0, 1, bond_type)
    graph.UpdatePropertyCache(strict=False)
    source = Molecule.from_rdmol(graph)
    with pytest.warns(RuntimeWarning, match=f"{kind}.*unspecified") as emitted:
        check = source.check_export("smi")
        conversion = source.format_transform(check, return_report=True)
    assert len(emitted) == 1 and check.ok and conversion.ok
    assert [w.fields for w in conversion.warnings if w.code == "smi_bond_type"] == [("bonds",)]
    restored = AutoTextParser(conversion.value)[0]
    assert restored.rdmol.GetBondWithIdx(0).GetBondType() == Chem.BondType.UNSPECIFIED
    assert source.rdmol.GetBondWithIdx(0).GetBondType() == bond_type


def test_an_explicitly_unspecified_bond_is_not_lossy_in_smiles():
    frame = AutoTextParser("C~N", parser_detection="smi")[0]
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        assert frame.format_transform("smi") == "C~N"


@pytest.mark.parametrize("token", ["[0H:12]", "[0#1:12]", "[H:12]", "[2H:12]"])
def test_mapped_hydrogen_is_not_removed_from_a_stereocenter(token):
    text = token + "[C@](F)(Br)Cl"
    options = Chem.SmilesParserParams()
    options.removeHs = False
    expected = Chem.MolToSmiles(Chem.MolFromSmiles(text, options))
    frame = AutoTextParser(text, parser_detection="smi")[0]
    assert frame.atoms == [1, 6, 9, 35, 17]
    assert frame.rdmol.GetAtomWithIdx(0).GetAtomMapNum() == 12
    assert frame.format_transform("smi") == expected
    assert _sdf(frame.format_transform("sdf")).format_transform("smi") == expected


@pytest.mark.parametrize("engine", ["rdkit", "openbabel"])
@pytest.mark.parametrize(
    "smiles", ["[13CH3][C@H](F)/C=C(/Cl)Br", "[O-][N+](=O)c1c[nH]cc1", "[2H]O[3H]"]
)
def test_cross_backend_isotope_charge_hydrogen_and_stereo_reference(smiles, engine):
    reference = Chem.MolFromSmiles(smiles)
    frame = AutoTextParser(smiles, parser_detection="smi")[0]
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "Open Babel returned an inconsistent SDF record")
        block = frame.format_transform("sdf", engine=engine)
    rdkit = Chem.MolFromMolBlock(block, removeHs=False)
    assert Chem.MolToSmiles(rdkit) == Chem.MolToSmiles(reference)
    restored = _sdf(block)
    assert restored.format_transform("smi") == Chem.MolToSmiles(reference)
    for expected, actual in zip(reference.GetAtoms(), restored.rdmol.GetAtoms(), strict=True):
        assert actual.GetAtomicNum() == expected.GetAtomicNum()
        assert actual.GetIsotope() == expected.GetIsotope()
        assert actual.GetFormalCharge() == expected.GetFormalCharge()
        assert actual.GetNumExplicitHs() == expected.GetNumExplicitHs()
        assert actual.GetNumImplicitHs() == expected.GetNumImplicitHs()


def test_plain_and_extended_xyz_keep_explicit_state_but_do_not_invent_an_ionic_graph(tmp_path):
    # Extra per-site fields in Properties do not declare molecular formal charges.
    text = (
        "2\ncharge -1 multiplicity 2\n8 1 2 3\nO 2.21 2 3\n"
        '2\ncharge +1 multiplicity +2 Lattice="4 0 0 -1 5 0 0 0 6" pbc="T F T" '
        "Properties=Z:I:1:charge:R:1:pos:R:3:species:S:1\n"
        "8 0.5 1.0D+0 2 3 O\n8 0.5 2.21 2 3 O"
    )
    path = tmp_path / "oxygen.xyz"
    path.write_bytes(text.replace("\n", "\r\n").encode("utf-8-sig"))
    source = AutoFileParser(path)
    rendered = source.format_transform("xyz", frame="all")
    assert "Properties=species:S:1:pos:R:3" in rendered
    assert "charge:R:1" not in rendered
    restored = AutoTextParser(rendered)
    for file in (source, restored):
        assert [(frame.charge, frame.multiplicity) for frame in file] == [(-1, 2), (1, 2)]
        assert file[1].pbc == (True, False, True)
        np.testing.assert_allclose(file[1].cell.m, [[4, 0, 0], [-1, 5, 0], [0, 0, 6]])
        for frame in file:
            assert frame.atoms == [8, 8]
            np.testing.assert_allclose(frame.coords.m, [[1, 2, 3], [2.21, 2, 3]])
            assert frame.topology_reconstruction_status is None
    assert AutoFileParser(path, only_last_frame=True)[0].charge == 1


@pytest.mark.parametrize("keep_hydrogens", [False, True])
@pytest.mark.parametrize("smiles", ["[O]", "[N]", "[C]", "[O][O]"])
def test_supplied_zero_hydrogen_graph_never_gains_hydrogens_on_export(smiles, keep_hydrogens):
    from molop.io.codec_registry import write_frame

    graph = Chem.MolFromSmiles(smiles)
    for atom in graph.GetAtoms():
        atom.SetNumRadicalElectrons(0)
    frame = Molecule.from_rdmol(graph)
    assert frame.to_SMILES() == frame.to_canonical_SMILES() == smiles
    with pytest.warns(RuntimeWarning, match="spin multiplicity"):
        assert frame.format_transform("smi", keep_hydrogens=keep_hydrogens) == smiles
    with pytest.warns(RuntimeWarning, match="spin multiplicity"):
        assert write_frame("smi", graph, keep_hydrogens=keep_hydrogens) == smiles
    assert frame.multiplicity == 1
    for source in [graph, frame.rdmol]:
        for atom in source.GetAtoms():
            assert not atom.HasProp("smilesSymbol")
            assert atom.GetNumRadicalElectrons() == 0
            assert atom.GetTotalNumHs() == 0


@pytest.mark.parametrize("last", [False, True])
def test_smiles_hash_comments_do_not_hide_real_records_or_triple_bonds(tmp_path, last):
    from molop import AutoBytesParser

    text = "# generated\r\nCCO ethanol\r\n  # comment\r\nC#N\r\n[#6] carbon\r\n# end"
    path = tmp_path / "table.smi"
    path.write_bytes(text.encode("utf-8-sig"))
    for source in (
        AutoFileParser(path, only_last_frame=last),
        AutoTextParser(text, only_last_frame=last),
        AutoBytesParser(path.read_bytes(), only_last_frame=last, parser_detection="smi"),
    ):
        assert source.source_format == "smi"
        assert [f.format_transform("smi") for f in source] == (
            ["[C]"] if last else ["CCO", "C#N", "[C]"]
        )
    assert AutoTextParser("# generated\nCCO", parser_detection="smi")[0].to_SMILES() == "CCO"


@pytest.mark.parametrize(
    "text", ["# comment only", "\n \t# comment\n\t", "# note\n[Fe+256]\n# another\nO"]
)
def test_smiles_comment_filter_never_skips_a_malformed_first_molecule(text):
    with pytest.raises(FormatMismatchError):
        AutoTextParser(text, parser_detection="smi", only_last_frame=True)


def test_sdf_openbabel_rejects_a_different_coordination_permutation(monkeypatch):
    original = Molecule.from_rdmol(Chem.MolFromSmiles("[Pt@SP1](Cl)(F)(Br)I"))
    other = Molecule.from_rdmol(Chem.MolFromSmiles("[Pt@SP2](Cl)(F)(Br)I"))
    invalid = other.format_transform("sdf")
    monkeypatch.setattr(type(original.omol), "write", lambda *args, **kwargs: invalid)
    with pytest.warns(UserWarning, match="inconsistent SDF"):
        block = original.format_transform("sdf", engine="openbabel")
    assert _sdf(block).canonical_smiles == original.canonical_smiles != other.canonical_smiles


def test_sdf_openbabel_cannot_reverse_a_dative_bond_between_the_same_atoms(monkeypatch):
    def pair(donor):
        graph = Chem.RWMol(Chem.MolFromSmiles("[Na+].[Cl-]"))
        graph.AddBond(donor, 1 - donor, Chem.BondType.DATIVE)
        graph.UpdatePropertyCache(strict=False)
        return Molecule.from_rdmol(graph)

    original = pair(1)
    reversed_pair = pair(0).format_transform("sdf")
    monkeypatch.setattr(type(original.omol), "write", lambda *args, **kwargs: reversed_pair)
    with pytest.warns(UserWarning, match="inconsistent SDF"):
        block = original.format_transform("sdf", engine="openbabel")
    bond = _sdf(block).rdmol.GetBondWithIdx(0)
    assert bond.GetBondType() == Chem.BondType.DATIVE
    assert (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()) == (1, 0)


def test_openbabel_allows_kekule_but_not_loss_of_ring_bond_orders(monkeypatch):
    source = Molecule.from_rdmol(Chem.MolFromSmiles("c1ccccc1"))
    # Keep the same six carbons, one H on each site and the same electron
    # counts, but remove the double bonds. This is not a Kekulé form.
    wrong = Chem.MolFromSmiles("[CH]1[CH][CH][CH][CH][CH]1")
    for atom in wrong.GetAtoms():
        atom.SetNumRadicalElectrons(0)
    output = Molecule.from_rdmol(wrong).format_transform("sdf")
    monkeypatch.setattr(type(source.omol), "write", lambda *args, **kwargs: output)
    with pytest.warns(UserWarning, match="inconsistent SDF"):
        recovered = source.format_transform("sdf", engine="openbabel")
    assert _sdf(recovered).canonical_smiles == "c1ccccc1"
    output = Chem.MolToMolBlock(source.rdmol, kekulize=True) + "$$$$\n"
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        assert source.format_transform("sdf", engine="openbabel") == output


@pytest.mark.parametrize("source", ["v2000", "v3000", "pdb", "rdkit", "openbabel"])
def test_3d_methyl_does_not_gain_chirality_next_to_a_real_stereocenter(source):
    from rdkit.Chem.rdDistGeom import EmbedMolecule

    graph = Chem.AddHs(Chem.MolFromSmiles("C[C@@](N)(F)Cl"))
    assert EmbedMolecule(graph, randomSeed=125) == 0
    if source in ("v2000", "v3000"):
        block = Chem.MolToMolBlock(graph, forceV3000=source == "v3000")
    elif source == "pdb":
        frame = AutoTextParser(Chem.MolToPDBBlock(graph))[0]
        block = frame.format_transform("sdf")
    else:
        frame = Molecule.from_rdmol(graph)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", "Open Babel returned an inconsistent SDF record")
            block = frame.format_transform("sdf", engine=source)
    restored = _sdf(block)
    tagged = [a.GetIdx() for a in restored.rdmol.GetAtoms() if a.GetChiralTag()]
    assert tagged == [1]
    assert restored.rdmol.GetAtomWithIdx(1).GetProp("_CIPCode") == "R"
    assert restored.format_transform("smi", keep_hydrogens=True) == Chem.MolToSmiles(graph)


def test_3d_hydrogen_isotopes_still_distinguish_real_tetrahedral_ligands():
    from rdkit.Chem.rdDistGeom import EmbedMolecule

    graph = Chem.AddHs(Chem.MolFromSmiles("F[C@@](Cl)([2H])[H]"))
    assert EmbedMolecule(graph, randomSeed=125) == 0
    restored = _sdf(Chem.MolToMolBlock(graph))
    assert restored.rdmol.GetAtomWithIdx(1).GetChiralTag()
    assert restored.to_SMILES() == Chem.MolToSmiles(graph)


def test_3d_imine_with_identical_substituents_does_not_keep_stray_bond_directions():
    from rdkit.Chem.rdDistGeom import EmbedMolecule

    graph = Chem.AddHs(Chem.MolFromSmiles("NC(=N)N"))
    assert EmbedMolecule(graph, randomSeed=125) == 0
    frame = AutoTextParser(Chem.MolToPDBBlock(graph))[0]
    restored = _sdf(frame.format_transform("sdf")).rdmol
    assert not any(
        b.GetBondDir() in (Chem.BondDir.ENDUPRIGHT, Chem.BondDir.ENDDOWNRIGHT)
        for b in restored.GetBonds()
    )
    assert Chem.MolToSmiles(Chem.RemoveHs(restored)) == "N=C(N)N"


@pytest.mark.parametrize("engine", ["rdkit", "openbabel"])
@pytest.mark.parametrize(
    "smiles", ["c1ccccc1", "c1cc[nH]c1", "O=[N+]([O-])c1ccccc1", "c1cc2[nH]c3ccccc3c2cc1"]
)
def test_sdf_aromatic_orders_are_explicit_without_breaking_other_readers(engine, smiles):
    graph = Chem.MolFromSmiles(smiles)
    source = Molecule.from_rdmol(graph)
    block = source.format_transform("sdf", engine=engine)
    assert block.count("<MolOP_AROMATIC_BONDS>") == 1
    # Commodity CTAB readers must still be able to locate the H on a pyrrolic nitrogen.
    unannotated = Chem.MolFromMolBlock(block, removeHs=False)
    assert Chem.MolToSmiles(unannotated) == Chem.MolToSmiles(graph)
    restored = _sdf(block)
    assert restored.topology_reconstruction_status == "provided"
    for edge in graph.GetBonds():
        actual = restored.rdmol.GetBondBetweenAtoms(edge.GetBeginAtomIdx(), edge.GetEndAtomIdx())
        assert actual.GetBondType() == edge.GetBondType()
        assert actual.GetIsAromatic() == edge.GetIsAromatic()
    assert Chem.MolToSmiles(restored.rdmol) == Chem.MolToSmiles(graph)
    assert restored.format_transform("sdf").count("<MolOP_AROMATIC_BONDS>") == 1
    assert not graph.HasProp("MolOP_AROMATIC_BONDS")


@pytest.mark.parametrize("tag", ["1 2", "1 2\\n2 3", "1 2\\n2 1", "-1 4", "1 9", "no atoms"])
def test_partial_or_stale_aromatic_metadata_cannot_change_a_ctab(tag):
    graph = Chem.MolFromSmiles("c1ccccc1")
    graph.SetProp("MolOP_AROMATIC_BONDS", tag)
    raw = Chem.SDWriter.GetText(graph, kekulize=True)
    expected = Chem.MolFromMolBlock(raw, sanitize=False, removeHs=False)
    assert [b.GetBondType() for b in _sdf(raw).rdmol.GetBonds()] == [
        b.GetBondType() for b in expected.GetBonds()
    ]


def test_saturation_and_explicit_kekule_order_survive_sdf_edits():
    former = Molecule.from_rdmol(Chem.MolFromSmiles("c1ccccc1")).format_transform("sdf")
    saturated = Chem.MolToMolBlock(Chem.MolFromSmiles("C1CCCCC1"))
    edited = saturated + former.partition("M  END\\n")[2]
    recovered = _sdf(edited)
    assert Chem.MolToSmiles(recovered.rdmol) == "C1CCCCC1"
    assert all(not b.GetIsAromatic() for b in recovered.rdmol.GetBonds())
    assert "MolOP_AROMATIC_BONDS" not in recovered.format_transform("sdf")
    alternating = _sdf(Chem.MolToMolBlock(Chem.MolFromSmiles("c1ccccc1"), kekulize=True))
    orders = [b.GetBondTypeAsDouble() for b in alternating.rdmol.GetBonds()]
    assert orders in ([2, 1] * 3, [1, 2] * 3)
    assert _sdf(alternating.format_transform("sdf")).bonds == alternating.bonds


@pytest.mark.parametrize(
    "smiles",
    [
        "CCCCCC[CH]1CCCCN1",
        "C[13CH3]",
        "[NH4+].[Cl-]",
        "N[C@@H](F)Cl",
        "c1cc[nH]c1",
    ],
)
def test_openbabel_sdf_keeps_bracket_h_distinct_from_implicit_h(smiles):
    def counts(graph):
        return [(a.GetNumImplicitHs(), a.GetNumExplicitHs()) for a in graph.GetAtoms()]

    graph = Chem.MolFromSmiles(smiles)
    source = Molecule.from_rdmol(graph)
    for _ in range(2):
        block = source.format_transform("sdf", engine="openbabel")
        if "OpenBabel" in block:
            assert block.count("<MolOP_EXPLICIT_H_COUNT>") == 1
        source = _sdf(block)
        assert counts(source.rdmol) == counts(graph)
        assert not source.rdmol.HasProp("MolOP_EXPLICIT_H_COUNT")
        assert Chem.MolToSmiles(source.rdmol) == Chem.MolToSmiles(graph)
    assert not graph.HasProp("MolOP_EXPLICIT_H_COUNT")


def test_openbabel_sdf_must_keep_real_hydrogen_count_when_a_bond_is_edited():
    original = Molecule.from_rdmol(Chem.MolFromSmiles("C[13CH3]"))
    data = original.format_transform("sdf", engine="openbabel")
    edited = Chem.MolToMolBlock(Chem.MolFromSmiles("C=[13CH2]"))
    restored = _sdf(edited + data.split("M  END\n", 1)[1])
    atom = restored.rdmol.GetAtomWithIdx(1)
    assert (atom.GetNumExplicitHs(), atom.GetNumImplicitHs()) == (0, 2)


@pytest.mark.parametrize("engine", ["rdkit", "openbabel"])
@pytest.mark.parametrize("target", ["sdf", "cml"])
@pytest.mark.parametrize("geometry", ["absent", "2d", "3d"])
@pytest.mark.parametrize("unknown", [False, True])
def test_unknown_and_unspecified_double_bonds_are_independent_of_adjacent_stereo(
    engine,
    target,
    geometry,
    unknown,
):
    from rdkit.Chem.rdDistGeom import EmbedMolecule

    graph = Chem.MolFromSmiles("CC=C/C=C/C")
    if geometry == "2d":
        rdDepictor.Compute2DCoords(graph)
    elif geometry == "3d":
        with_h = Chem.AddHs(graph)
        assert EmbedMolecule(with_h, randomSeed=125) == 0
        graph = Chem.RemoveHs(with_h)
    if unknown:
        graph.GetBondWithIdx(1).SetStereo(Chem.BondStereo.STEREOANY)
        graph.GetBondWithIdx(1).SetBondDir(Chem.BondDir.EITHERDOUBLE)
    frame = Molecule.from_rdmol(graph)
    text = frame.format_transform(target, engine=engine)
    expected = Chem.BondStereo.STEREOANY if unknown else Chem.BondStereo.STEREONONE
    if target == "sdf" and geometry != "3d":
        assert Chem.MolToSmiles(Chem.MolFromMolBlock(text)) == "CC=C/C=C/C"
    restored = AutoTextParser(text, parser_detection=target)[0]
    for current in (frame, restored, Molecule.model_validate(restored.model_dump())):
        result = current.rdmol
        assert result.GetBondBetweenAtoms(1, 2).GetStereo() == expected
        assert result.GetBondBetweenAtoms(3, 4).GetStereo() == Chem.BondStereo.STEREOE
        assert list(result.GetBondBetweenAtoms(3, 4).GetStereoAtoms()) == [2, 5]
        assert Chem.MolToSmiles(result) == "CC=C/C=C/C"


@pytest.mark.parametrize("engine", ["rdkit", "openbabel"])
@pytest.mark.parametrize("target", ["cml", "sdf"])
def test_explicit_crossed_ring_bond_survives_even_when_not_a_stereo_center(target, engine):
    # A source like NCI's first CTAB explicitly marks two quinone ring bonds.
    raw = Chem.MolToMolBlock(Chem.MolFromSmiles("CC1=CC(=O)C=CC1=O"))
    for a, b in ((2, 3), (6, 7)):
        raw = raw.replace(f"{a:3}{b:3}  2  0", f"{a:3}{b:3}  2  3")
    frame = _sdf(raw)
    restored = AutoTextParser(
        frame.format_transform(target, engine=engine), parser_detection=target
    )[0]
    for current in (frame, restored):
        for i in (1, 5):
            assert (
                current.rdmol.GetBondBetweenAtoms(i, i + 1).GetStereo() == Chem.BondStereo.STEREOANY
            )
        assert current.rdmol.GetBondBetweenAtoms(3, 4).GetStereo() == Chem.BondStereo.STEREONONE


def test_alkene_records_match_endpoints_when_ctab_bonds_are_sorted():
    source = Molecule.from_rdmol(Chem.MolFromSmiles("c1ccccc1N=CC"))
    text = source.format_transform("sdf")
    lines = text.splitlines()
    begin = 4 + len(source.atoms)
    end = begin + len(source.bonds)
    lines[begin:end] = lines[begin:end][::-1]
    result = _sdf("\n".join(lines) + "\n")
    assert result.rdmol.GetBondBetweenAtoms(6, 7).GetStereo() == Chem.BondStereo.STEREONONE
