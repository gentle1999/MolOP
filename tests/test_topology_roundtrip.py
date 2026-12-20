from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from molgr.utils.converter import METAL_UNPAIRED_ELECTRONS_PROP
from pydantic import TypeAdapter
from rdkit import Chem
from rdkit.Chem import AllChem

from molop import AutoFileParser, AutoTextParser
from molop.io.base_models.Molecule import Molecule, reconstruct_topologies_batch
from molop.structure.FormatConverter import (
    omol_to_rdmol,
    omol_to_rdmol_by_graph,
    rdmol_to_gjf_geom,
    rdmol_to_omol,
    validate_rdmol,
)
from molop.structure.serialization import (
    restore_topology_annotations,
    sdf_block,
    topology_v3000_block,
)
from molop.structure.topology import get_total_multiplicity


ROOT = Path(__file__).parent / "test_files"
ORCA = ROOT / "orca" / "single_point_inputs"


@pytest.mark.parametrize("smiles", ["[13CH3][NH3+]", "[2H]C#C[2H]", "F[C@](Cl)(Br)I", "F/C=C/F"])
@pytest.mark.parametrize("compact", [False, True])
def test_python_round_trip_preserves_topology_beyond_bond_records(smiles, compact):
    frame = AutoTextParser(smiles, parser_detection="smi")[0]
    payload = frame.model_dump(round_trip=True, exclude_defaults=compact)
    assert "smiles" not in payload and "canonical_smiles" not in payload
    assert "V3000" in payload["topology_v3000_molblock"]
    restored = type(frame).model_validate(payload)
    assert restored.canonical_smiles == frame.canonical_smiles
    np.testing.assert_array_equal(restored.coords.m, frame.coords.m)
    assert restored.bonds == frame.bonds
    assert [a.GetIsotope() for a in restored.rdmol.GetAtoms()] == [
        a.GetIsotope() for a in frame.rdmol.GetAtoms()
    ]


def test_round_trip_respects_field_selection_and_does_not_infer_missing_graphs():
    key = "topology_v3000_molblock"
    lazy = Molecule.from_coords([1, 1], np.array([[0, 0, 0], [0, 0, 0.74]]))
    ready = Molecule.from_rdmol(Chem.MolFromSmiles("[13CH3]C"))
    assert ready.model_dump(round_trip=True, include={"charge"}) == {"charge": 0}
    assert key not in ready.model_dump(round_trip=True, exclude={key})
    assert key not in ready.model_dump(round_trip=True, exclude_computed_fields=True)
    adapter = TypeAdapter(list[Molecule])
    payload = adapter.dump_python([lazy, ready], round_trip=True)
    assert key not in payload[0] and lazy.topology_reconstruction_status is None
    assert key in payload[1]
    restored = adapter.validate_python(payload)
    assert restored[1].canonical_smiles == ready.canonical_smiles
    assert restored[1].rdmol.GetNumConformers() == 0


@pytest.mark.parametrize(
    "smiles", ["[13CH3]C=CC", "N[C@H](C)O", "c1cc[nH]c1", "[Na+].[Cl-]", "[CH3]"]
)
def test_graph_without_conformer_roundtrips_without_inventing_positions(smiles):
    graph = Chem.MolFromSmiles(smiles)
    expected = Chem.MolToSmiles(graph)
    original = Molecule.from_rdmol(graph)
    assert graph.GetNumConformers() == 0
    restored = Molecule.model_validate(original.model_dump())
    for model in (original, restored):
        assert model.coords.shape == (0, 3)
        assert model.topology_reconstruction_status == "provided"
        assert model.source_to_topology_atom_permutation == list(range(graph.GetNumAtoms()))
        assert model.rdmol.GetNumConformers() == 0
        assert Chem.MolToSmiles(model.rdmol) == expected
        assert len(model.bonds) == graph.GetNumBonds()
        assert model.multiplicity == get_total_multiplicity(graph)
        with pytest.raises(ValueError, match="coordinates"):
            model.to_XYZ()


def test_materialized_bond_records_without_coords_keep_the_graph_only():
    model = Molecule(
        atoms=[6, 8], bonds=[(0, 1, 1, 0)], formal_charges=[0, 0], formal_num_radicals=[0, 0]
    )
    assert Chem.MolToSmiles(model.rdmol) == "CO"
    assert model.rdmol.GetNumConformers() == 0
    assert model.topology_reconstruction_status == "provided"
    assert model.reset_atom_index(mapping_indice=[1]).atoms == [8, 6]


@pytest.mark.parametrize("compact", [False, True])
@pytest.mark.parametrize("kind", ["ions", "radicals", "cleaved"])
def test_explicit_empty_bonds_preserve_disconnected_components_before_inference(kind, compact):
    if kind == "ions":
        model = Molecule(
            atoms=[11, 17], bonds=[], formal_charges=[1, -1], formal_num_radicals=[0, 0]
        )
    else:
        model = Molecule.from_coords(
            [1, 1],
            np.array([[0, 0, 0], [0, 0, 0.74]]),
            bonds=[] if kind == "radicals" else [(0, 1, 1, 0)],
            formal_charges=[0, 0],
            formal_num_radicals=[1, 1] if kind == "radicals" else [0, 0],
        )
        if kind == "cleaved":
            assert model.rdmol.GetNumBonds() == 1
            model.bonds.clear()
            model.formal_num_radicals[:] = [1, 1]
    restored = Molecule.model_validate(model.model_dump(round_trip=True, exclude_defaults=compact))
    assert reconstruct_topologies_batch([restored], max_workers=1) == []
    for current in (model, restored):
        graph = current.rdmol
        assert graph.GetNumBonds() == 0
        assert graph.GetNumConformers() == int(kind != "ions")
        assert current.topology_reconstruction_status == "provided"
        assert current.formal_charges == ([1, -1] if kind == "ions" else [0, 0])
        assert current.formal_num_radicals == ([0, 0] if kind == "ions" else [1, 1])
        assert set(Chem.MolToSmiles(graph).split(".")) == (
            {"[Na+]", "[Cl-]"} if kind == "ions" else {"[H]"}
        )


@pytest.mark.parametrize("compact", [False, True])
def test_omitted_bonds_still_allow_inference_with_atom_properties(compact):
    model = Molecule.from_coords(
        [1, 1],
        np.array([[0, 0, 0], [0, 0, 0.74]]),
        formal_charges=[0, 0],
        formal_num_radicals=[0, 0],
    )
    restored = Molecule.model_validate(model.model_dump(round_trip=True, exclude_defaults=compact))
    for current in (model, restored):
        assert current.topology_reconstruction_status is None
        assert current.rdmol.GetNumBonds() == 1
        assert current.topology_reconstruction_status == "succeeded"


def test_assigning_empty_bonds_declares_components_until_geometry_changes():
    model = Molecule.from_coords(
        [1, 1],
        np.array([[0, 0, 0], [0, 0, 0.74]]),
        formal_charges=[0, 0],
        formal_num_radicals=[1, 1],
    )
    assert model.topology_reconstruction_status is None
    model.bonds = []
    assert model.rdmol.GetNumBonds() == 0
    assert model.formal_num_radicals == [1, 1]
    np.asarray(model.coords.m)[1, 2] = 0.75
    assert model.topology_reconstruction_status is None
    assert model.formal_num_radicals == []
    model.formal_charges = [0, 0]
    model.formal_num_radicals = [0, 0]
    assert model.topology_reconstruction_status is None
    assert model.rdmol.GetNumBonds() == 1


@pytest.mark.parametrize("status", ["failed", "suspicious_fallback"])
def test_empty_bond_records_cannot_override_a_failed_or_untrusted_status(status):
    model = Molecule(
        atoms=[2],
        bonds=[],
        formal_charges=[0],
        formal_num_radicals=[0],
        topology_reconstruction_status=status,
    )
    assert model.rdmol is None
    assert model.topology_reconstruction_status == status
    assert model.canonical_smiles == ""


def _coupled_oxygen_pair(multiplicity=1):
    return Molecule.from_coords(
        [8, 8],
        np.array([[0.0, 0.0, 2.0], [1.4, 0.0, 2.0]]),
        multiplicity=multiplicity,
        bonds=[(0, 1, 1, 0)],
        formal_charges=[0, 0],
        formal_num_radicals=[1, 1],
    )


def test_geometric_edits_do_not_recouple_the_electronic_state():
    pair = _coupled_oxygen_pair()
    graph = pair.rdmol
    for molecule in [
        pair.reset_atom_index(mapping_indice=[1]),
        pair.reset_atom_index(mapping_smarts="OO"),
        pair.standard_orient([1, 0]),
        Molecule.from_rdmol(graph),
        Molecule.model_validate(pair.model_dump()),
    ]:
        assert molecule.charge == 0
        assert molecule.multiplicity == get_total_multiplicity(molecule.rdmol) == 1
        assert molecule.formal_num_radicals == [1, 1]
        assert molecule.canonical_smiles == pair.canonical_smiles
    assert rdmol_to_gjf_geom(graph).splitlines()[0] == "0 1"
    assert validate_rdmol(graph, 0, 0)
    obmol = pair.omol
    assert obmol.spin == 1
    for converted in [omol_to_rdmol_by_graph(obmol), omol_to_rdmol(obmol)]:
        assert converted is not None
        assert get_total_multiplicity(converted) == 1


@pytest.mark.parametrize("multiplicity", [1, 3])
@pytest.mark.parametrize("engine", ["rdkit", "openbabel", "V3000"])
def test_sdf_preserves_local_radicals_and_declared_total_spin(multiplicity, engine):
    pair = _coupled_oxygen_pair(multiplicity)
    block = (
        pair.topology_v3000_molblock
        if engine == "V3000"
        else pair.format_transform("sdf", engine=engine)
    )
    assert ("MolOP_COUPLED_SPIN" in block) is (multiplicity == 1)
    frame = AutoTextParser(block, parser_detection="sdf")[0]
    assert frame.multiplicity == multiplicity
    assert frame.formal_num_radicals == [1, 1]
    assert get_total_multiplicity(frame.rdmol) == multiplicity


@pytest.mark.parametrize("annotation", ["1 4", "2 2", "5 2", "0 2", "1", "bad", "1 2 3"])
def test_stale_or_invalid_spin_annotations_do_not_override_the_graph(annotation):
    graph = _coupled_oxygen_pair(3).rdmol
    graph.SetProp("MolOP_COUPLED_SPIN", annotation)
    assert get_total_multiplicity(graph) == 3
    block = Chem.SDWriter.GetText(graph)
    restored = AutoTextParser(block, parser_detection="sdf")[0]
    assert restored.multiplicity == 3
    assert not restored.rdmol.HasProp("MolOP_COUPLED_SPIN")


@pytest.mark.parametrize(
    ("filename", "metal_spins"),
    [
        ("orca6_energygradients_002_hf.inp", [1]),
        ("orca6_energygradients_139_def2_svp_moread.inp", [5, 5]),
    ],
)
def test_metal_spin_survives_serialization_and_reordering(
    filename: str, metal_spins: list[int]
) -> None:
    frame = AutoFileParser(str(ORCA / filename))[0]
    expected = metal_spins + [0] * (len(frame.atoms) - len(metal_spins))
    multiplicity = 1 + sum(metal_spins)
    graph = frame.rdmol
    assert frame.multiplicity == multiplicity
    assert frame.formal_num_radicals == expected
    assert Molecule.from_rdmol(graph).multiplicity == multiplicity
    assert validate_rdmol(Chem.Mol(graph), frame.charge, multiplicity - 1)
    assert rdmol_to_gjf_geom(graph).splitlines()[0] == f"{frame.charge} {multiplicity}"
    for idx, spin in enumerate(metal_spins):
        atom = graph.GetAtomWithIdx(idx)
        assert atom.GetNumRadicalElectrons() == 0
        assert atom.GetIntProp(METAL_UNPAIRED_ELECTRONS_PROP) == spin

    omol = rdmol_to_omol(graph)
    for converted in (
        omol_to_rdmol_by_graph(omol),
        omol_to_rdmol(omol, frame.charge, multiplicity - 1),
    ):
        assert converted is not None
        assert get_total_multiplicity(converted) == multiplicity
        for idx, spin in enumerate(metal_spins):
            atom = converted.GetAtomWithIdx(idx)
            assert atom.GetNumRadicalElectrons() == 0
            assert atom.GetIntProp(METAL_UNPAIRED_ELECTRONS_PROP) == spin

    for block in [
        frame.topology_v3000_molblock,
        frame.format_transform("sdf"),
        frame.format_transform("sdf", engine="openbabel"),
    ]:
        other = AutoTextParser(block, parser_detection="sdf")[0]
        assert other.topology_reconstruction_status == "provided"
        assert other.formal_num_radicals == expected
        assert other.multiplicity == multiplicity
        assert other.canonical_smiles == frame.canonical_smiles

    for fields_only in (True, False):
        restored = Molecule.model_validate(frame.model_dump(exclude_computed_fields=fields_only))
        assert get_total_multiplicity(restored.rdmol) == multiplicity
        assert restored.rdmol.GetAtomWithIdx(0).GetNumRadicalElectrons() == 0
        assert restored.formal_num_radicals == expected
        if not fields_only:
            assert restored.canonical_smiles == frame.canonical_smiles
    reordered = frame.reset_atom_index(mapping_indice=[len(expected) - 1])
    assert reordered.multiplicity == multiplicity
    block = Chem.SDWriter.GetText(reordered.rdmol)
    assert AutoTextParser(block, parser_detection="sdf")[0].formal_num_radicals == [
        0,
        *expected[:-1],
    ]


def test_first_lazy_dump_has_consistent_graph_and_restores_source_geometry() -> None:
    frame = AutoFileParser(str(ROOT / "g16log" / "dsgdb9nsd_042726-4+.log"))[1]
    assert (
        frame.model_dump(exclude_computed_fields=True).get("topology_reconstruction_status") is None
    )
    assert frame.topology_reconstruction_status is None

    payload = frame.model_dump()
    assert payload["topology_reconstruction_status"] == "succeeded"
    assert payload["bonds"] == frame.bonds and frame.bonds
    assert "@" in payload["canonical_smiles"]
    restored = Molecule.model_validate(payload)
    assert restored.canonical_smiles == frame.canonical_smiles
    np.testing.assert_array_equal(
        restored.rdmol.GetConformer().GetPositions(), frame.coords.m_as("angstrom")
    )
    # Stale portable data cannot overwrite a modified graph.
    payload["bonds"] = payload["bonds"][:-1]
    changed = Molecule.model_validate(payload)
    assert changed.rdmol.GetNumBonds() == len(payload["bonds"])


def test_isolated_hydrogen_survives_ctab_and_embedded_sdf() -> None:
    frame = AutoFileParser(str(ROOT / "g16fchk" / "H_ccsd_t.fchk"))[0]
    for block in [frame.topology_v3000_molblock, frame.to_population_embedded_SDF_block()]:
        other = AutoTextParser(block, parser_detection="sdf")[0]
        assert other.multiplicity == 2 and other.formal_num_radicals == [1]
        assert other.rdmol.GetAtomWithIdx(0).GetNumRadicalElectrons() == 1


@pytest.mark.parametrize("smiles", ["[H]", "[O]", "[C-]", "[N]", "[Se]", "C.[C]", "[CH3].[F]"])
def test_supplied_radicals_survive_sdf_and_portable_topology(smiles):
    frame = AutoTextParser(smiles, parser_detection="smi")[0]
    for block in (frame.format_transform("sdf"), frame.topology_v3000_molblock):
        restored = AutoTextParser(block, parser_detection="sdf")[0]
        assert restored.formal_num_radicals == frame.formal_num_radicals
        assert restored.multiplicity == frame.multiplicity
        assert restored.canonical_smiles == frame.canonical_smiles


@pytest.mark.parametrize(
    "smiles,unpaired", [("[Li+2]", 1), ("[Li+3]", 0), ("[C+5]", 1), ("[Fe+25]", 1)]
)
def test_isolated_smiles_ions_with_at_most_one_electron(smiles, unpaired):
    frame = AutoTextParser(smiles, parser_detection="smi")[0]
    assert frame.formal_num_radicals == [unpaired]
    assert frame.multiplicity == 1 + unpaired
    assert frame.rdmol.GetAtomWithIdx(0).GetNumRadicalElectrons() == unpaired
    for block in (frame.format_transform("sdf"), frame.topology_v3000_molblock):
        restored = AutoTextParser(block, parser_detection="sdf")[0]
        assert restored.formal_num_radicals == [unpaired]
        assert restored.charge == frame.charge


@pytest.mark.parametrize("smiles", ["[Li+4]", "[LiH+]"])
def test_smiles_rejects_radical_assignments_exceeding_available_electrons(smiles):
    with pytest.raises(ValueError, match="electron"):
        AutoTextParser(smiles, parser_detection="smi")


@pytest.mark.parametrize(
    "smiles",
    ["[Pt@SP1](Cl)(Br)(I)F", "[P@TB1](F)(Cl)(Br)(I)N", "[Co@OH12](F)(Cl)(Br)(I)(N)O"],
)
def test_sdf_retains_supplied_coordination_stereo_without_mutating_graph(smiles):
    frame = AutoTextParser(smiles, parser_detection="smi")[0]
    graph = frame.rdmol
    block = sdf_block(graph, reconstructed=False)
    assert not graph.HasProp("atom.prop.MolOP_ATOM_STEREO")
    restored = AutoTextParser(block, parser_detection="sdf")[0]
    assert restored.canonical_smiles == frame.canonical_smiles
    assert restored.format_transform("sdf").count("<atom.prop.MolOP_ATOM_STEREO>") == 1


def test_sdf_does_not_infer_a_new_chiral_assignment_or_modify_the_source() -> None:
    graph = Chem.AddHs(Chem.MolFromSmiles("F[C@](Br)(Cl)I"))
    assert AllChem.EmbedMolecule(graph, randomSeed=10) == 0
    Chem.RemoveStereochemistry(graph)
    center = graph.GetAtomWithIdx(1)
    plain = sdf_block(graph, reconstructed=False)
    assert "MolOP_ATOM_STEREO" not in plain
    assert AutoTextParser(plain, parser_detection="sdf")[0].rdmol.GetAtomWithIdx(1).GetChiralTag()
    exported = sdf_block(graph, reconstructed=True)
    assert "MolOP_ATOM_STEREO" in exported and not center.HasProp("MolOP_ATOM_STEREO")
    reread = AutoTextParser(exported, parser_detection="sdf")[0]
    assert reread.rdmol.GetAtomWithIdx(1).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED
    # A ligand list edited out of order must not overwrite the 3D assignment.
    edited = exported.replace("NONE.1.3.4.5", "NONE.3.1.4.5")
    assert AutoTextParser(edited, parser_detection="sdf")[0].rdmol.GetAtomWithIdx(1).GetChiralTag()


def test_dative_only_tetrahedral_center_has_no_single_bond_for_a_wedge() -> None:
    graph = Chem.MolFromSmiles("N->[Ni+2](<-O)(<-[Cl-])<-[Br-]")
    tag = Chem.ChiralType.CHI_TETRAHEDRAL_CW
    graph.GetAtomWithIdx(1).SetChiralTag(tag)
    block = topology_v3000_block(graph)
    restored = AutoTextParser(block, parser_detection="sdf")[0]
    assert restored.rdmol.GetAtomWithIdx(1).GetChiralTag() == tag
    assert topology_v3000_block(restored.rdmol).count("MolOP_COORDINATION_STEREO") == 1


@pytest.mark.parametrize("clear", [False, True])
@pytest.mark.parametrize(
    "smiles",
    ["F[Pt@SP1](Cl)(Br)I", "F[P@TB4](Cl)(Br)(I)N", "F[Co@OH1](Cl)(Br)(I)(N)O", "F[Si@](Br)(Cl)I"],
)
def test_portable_stereo_record_follows_edits_to_the_restored_center(smiles, clear):
    original = topology_v3000_block(Chem.MolFromSmiles(smiles))
    graph = AutoTextParser(original, parser_detection="sdf")[0].rdmol
    center = graph.GetAtomWithIdx(1)
    before = Chem.MolToSmiles(graph)
    if clear:
        center.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    elif center.HasProp("_chiralPermutation"):
        center.SetIntProp("_chiralPermutation", 2)
    else:
        center.InvertChirality()
    expected = Chem.MolToSmiles(graph)
    assert expected != before
    for block in (topology_v3000_block(graph), sdf_block(graph, reconstructed=False)):
        restored = AutoTextParser(block, parser_detection="sdf")[0].rdmol
        assert Chem.MolToSmiles(restored) == expected
    assert len(Chem.GetMolSubstanceGroups(graph)) == 1


@pytest.mark.parametrize("smiles", ["[C]", "[Co+2]"])
@pytest.mark.parametrize("count", [0, 2])
def test_portable_spin_record_follows_edits_to_the_restored_center(smiles, count):
    graph = Chem.MolFromSmiles(smiles)
    if smiles == "[Co+2]":
        graph.GetAtomWithIdx(0).SetIntProp(METAL_UNPAIRED_ELECTRONS_PROP, 4)
        graph.GetAtomWithIdx(0).SetNumRadicalElectrons(0)
    original = topology_v3000_block(graph)
    frame = AutoTextParser(original, parser_detection="sdf")[0]
    assert frame.formal_num_radicals == [4]
    edited = frame.rdmol
    atom = edited.GetAtomWithIdx(0)
    if smiles == "[Co+2]":
        atom.SetIntProp(METAL_UNPAIRED_ELECTRONS_PROP, count)
    else:
        atom.SetNumRadicalElectrons(count)
    for block in (topology_v3000_block(edited), sdf_block(edited, reconstructed=False)):
        restored = AutoTextParser(block, parser_detection="sdf")[0]
        assert restored.formal_num_radicals == [count]
        assert restored.multiplicity == count + 1
    assert len(Chem.GetMolSubstanceGroups(edited)) == 1


@pytest.mark.parametrize("smiles", ["F/C=C/Cl", "F/C=C\\Cl"])
def test_sdf_records_double_bond_stereo_in_the_graph_and_bond_tuples(smiles: str) -> None:
    graph = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(graph, randomSeed=8) == 0
    original = Molecule.from_rdmol(graph)
    frame = AutoTextParser(sdf_block(graph, reconstructed=True), parser_detection="sdf")[0]
    assert frame.bonds == original.bonds
    assert frame.rdmol.GetBondWithIdx(1).GetStereo() == graph.GetBondWithIdx(1).GetStereo()
    assert list(frame.rdmol.GetBondWithIdx(1).GetStereoAtoms()) == [0, 3]


@pytest.mark.parametrize("smiles", ["F/C(Cl)=C(/Br)I", "F/C(Cl)=C(\\Br)I"])
@pytest.mark.parametrize("references", [(2, 5), (0, 5), (2, 4), (0, 4)])
def test_relative_alkene_stereo_keeps_the_chosen_ligands(smiles, references):
    graph = Chem.MolFromSmiles(smiles)
    Chem.AssignCIPLabels(graph)
    bond = graph.GetBondWithIdx(2)
    cis, trans = Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOTRANS
    # Changing just one reference ligand reverses the relative label.
    same_side = smiles.endswith(r"(\Br)I")
    if (references[0] == 0) != (references[1] == 4):
        same_side = not same_side
    bond.SetStereoAtoms(*references)
    bond.SetStereo(cis if same_side else trans)
    Chem.SetDoubleBondNeighborDirections(graph)
    model = Molecule.from_rdmol(graph)
    payload = model.model_dump(round_trip=True)
    restored = Molecule.model_validate(payload)
    assert restored.bonds == model.bonds
    for result in [
        restored.rdmol,
        AutoTextParser(payload["topology_v3000_molblock"], parser_detection="sdf")[0].rdmol,
        AutoTextParser(sdf_block(graph, reconstructed=False), parser_detection="sdf")[0].rdmol,
    ]:
        actual = result.GetBondWithIdx(2)
        assert actual.GetStereo() == bond.GetStereo()
        assert tuple(actual.GetStereoAtoms()) == references
        assert Chem.MolToSmiles(result) == smiles


@pytest.mark.parametrize("smiles", ["F/C=C/Cl", "F/C=C\\Cl"])
def test_sdf_recovers_double_bond_tags_when_3d_positions_disagree(smiles):
    graph = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(graph, randomSeed=43) == 0
    coords = graph.GetConformer().GetPositions()
    coords[[0, 4]] = coords[[4, 0]]
    for index, row in enumerate(coords):
        graph.GetConformer().SetAtomPosition(index, row.tolist())
    block = sdf_block(graph, reconstructed=False)
    assert not graph.HasProp("MolOP_DOUBLE_BOND_STEREO")
    restored = AutoTextParser(block, parser_detection="sdf")[0]
    assert Chem.MolToSmiles(Chem.RemoveHs(restored.rdmol)) == smiles
    np.testing.assert_allclose(restored.coords.m, coords, atol=5.1e-5)
    assert restored.format_transform("sdf").count("<MolOP_DOUBLE_BOND_STEREO>") == 1
    # An edited ligand signature must not override the new coordinate assignment.
    stale = block.replace("1:9:0:0", "1:8:0:0")
    assert stale != block
    for edited in [stale, block.replace(" 1 4 2:", " 0 4 2:"), block.replace(" 1 4 2:", " 1 2 2:")]:
        assert edited != block
        reread = AutoTextParser(edited, parser_detection="sdf")[0]
        assert Chem.MolToSmiles(Chem.RemoveHs(reread.rdmol)) == (
            "F/C=C\\Cl" if smiles == "F/C=C/Cl" else "F/C=C/Cl"
        )


def test_sdf_preserves_explicit_tetrahedral_tag_and_cip_label_after_reflection():
    graph = Chem.AddHs(Chem.MolFromSmiles("N[C@H](C)O"))
    assert AllChem.EmbedMolecule(graph, randomSeed=42) == 0
    coords = graph.GetConformer().GetPositions()
    coords[:, 0] *= -1
    for index, row in enumerate(coords):
        graph.GetConformer().SetAtomPosition(index, row.tolist())
    block = sdf_block(graph, reconstructed=False)
    result = AutoTextParser(block, parser_detection="sdf")[0].rdmol
    assert Chem.MolToSmiles(Chem.RemoveHs(result)) == Chem.MolToSmiles(Chem.RemoveHs(graph))
    assert result.GetAtomWithIdx(1).GetProp("_CIPCode") == graph.GetAtomWithIdx(1).GetProp(
        "_CIPCode"
    )


@pytest.mark.parametrize("count", [-1, 123])
def test_sdf_rejects_impossible_metal_spin_annotations(count: int) -> None:
    from molop.io.logic.coords.frame_parsers._coords_extractors import extract_sdf_frame_payload

    graph = Chem.MolFromSmiles("[Cu+2]")
    graph.GetAtomWithIdx(0).SetIntProp(METAL_UNPAIRED_ELECTRONS_PROP, count)
    Chem.CreateAtomIntPropertyList(graph, METAL_UNPAIRED_ELECTRONS_PROP)
    with pytest.raises(ValueError, match="Invalid metal spin count"):
        extract_sdf_frame_payload(Chem.SDWriter.GetText(graph))


@pytest.mark.parametrize(
    "smiles",
    ["C[13CH3]", "C[CH](C)O", "N[C@H](C)O", "[NH4+].[Cl-]", "[CH3]", "c1cc[nH]c1", "[nH+]1ccccc1"],
)
def test_explicit_hydrogen_counts_and_implicit_policy_survive_graph_writers(smiles):
    frame = AutoTextParser(smiles, parser_detection="smi")[0]

    def sites(mol):
        return [
            (a.GetIdx(), a.GetNumExplicitHs(), a.GetNumImplicitHs(), a.GetNoImplicit())
            for a in mol.GetAtoms()
            if a.GetNumExplicitHs()
        ]

    expected = sites(frame.rdmol)
    assert expected
    for copy in [
        Molecule.model_validate(frame.model_dump()),
        AutoTextParser(frame.format_transform("sdf"), parser_detection="sdf")[0],
    ]:
        assert sites(copy.rdmol) == expected
        assert copy.canonical_smiles == frame.canonical_smiles
        assert copy.atoms == frame.atoms
        again = Molecule.model_validate(copy.model_dump())
        assert sites(again.rdmol) == expected
        assert len(Chem.GetMolSubstanceGroups(again.rdmol)) == len(
            Chem.GetMolSubstanceGroups(copy.rdmol)
        )


@pytest.mark.parametrize(
    "smiles", ["c1cc[nH]c1", "c1ncc[nH]1", "O=c1[nH][nH]c2c(Cl)cccc12", "[nH+]1ccccc1"]
)
def test_v3000_keeps_aromatic_hydrogens_without_adding_atom_nodes(smiles):
    frame = AutoTextParser(smiles, parser_detection="smi")[0]
    original = frame.rdmol
    payload = frame.model_dump()
    for restored in (
        Molecule.model_validate(payload),
        AutoTextParser(payload["topology_v3000_molblock"], parser_detection="sdf")[0],
        AutoTextParser(sdf_block(original, reconstructed=True), parser_detection="sdf")[0],
    ):
        assert restored.atoms == frame.atoms
        assert restored.canonical_smiles == frame.canonical_smiles
        assert [a.GetIsAromatic() for a in restored.rdmol.GetAtoms()] == [
            a.GetIsAromatic() for a in original.GetAtoms()
        ]
        assert [a.GetNumExplicitHs() for a in restored.rdmol.GetAtoms()] == [
            a.GetNumExplicitHs() for a in original.GetAtoms()
        ]
        repeated = Molecule.model_validate(restored.model_dump())
        assert repeated.canonical_smiles == frame.canonical_smiles
        assert len(Chem.GetMolSubstanceGroups(repeated.rdmol)) == len(
            Chem.GetMolSubstanceGroups(restored.rdmol)
        )
    assert not Chem.GetMolSubstanceGroups(original)


@pytest.mark.parametrize(
    "smiles",
    [
        "[13CH3]C=CC",
        "CC=CC.C[C@@H](O)F",
        "C/C=C/C.CC=CC",
        "CC=CC.CS(=O)(=O)O",
        "O=C(O)C=CC(=O)O.C",
        "CC=CC.c1cc[nH]c1",
    ],
)
def test_unspecified_double_bond_cannot_discard_supplied_graph_on_model_reload(smiles):
    frame = AutoTextParser(smiles, parser_detection="smi")[0]
    restored = Molecule.model_validate(frame.model_dump())
    assert restored.canonical_smiles == frame.canonical_smiles
    assert [bond.GetStereo() for bond in restored.rdmol.GetBonds()] == [
        bond.GetStereo() for bond in frame.rdmol.GetBonds()
    ]
    assert [a.GetIsotope() for a in restored.rdmol.GetAtoms()] == [
        a.GetIsotope() for a in frame.rdmol.GetAtoms()
    ]


@pytest.mark.parametrize(
    "smiles,bond_type,expected",
    [
        ("C[13CH3]", Chem.BondType.DOUBLE, 2),
        ("C=[13CH2]", Chem.BondType.SINGLE, 3),
    ],
)
def test_stale_hydrogen_annotation_does_not_override_edited_valence(smiles, bond_type, expected):
    block = topology_v3000_block(Chem.MolFromSmiles(smiles))
    edited = Chem.MolFromMolBlock(block, sanitize=False, removeHs=False)
    edited.GetBondWithIdx(0).SetBondType(bond_type)
    restore_topology_annotations(edited)
    carbon = edited.GetAtomWithIdx(1)
    assert carbon.GetNumExplicitHs() == 0
    assert carbon.GetTotalNumHs() == expected


def test_hydrogen_annotations_refresh_without_dropping_unrelated_groups():
    graph = Chem.MolFromSmiles("C[13CH3]")
    group = Chem.CreateMolDataSubstanceGroup(graph, "Measured", "1.234")
    group.AddAtomWithIdx(0)
    for _ in range(3):
        graph = Chem.MolFromMolBlock(topology_v3000_block(graph), sanitize=False, removeHs=False)
        restore_topology_annotations(graph)
        groups = Chem.GetMolSubstanceGroups(graph)
        assert len(groups) == 2
        data = next(g for g in groups if g.GetProp("FIELDNAME") == "Measured")
        assert list(data.GetAtoms()) == [0]
        assert list(data.GetStringVectProp("DATAFIELDS")) == ["1.234"]
        assert graph.GetAtomWithIdx(1).GetNumExplicitHs() == 3


@pytest.mark.parametrize(
    "replacement", ["2 1 6 13 0 1", "256 1 6 13 0 1", "x 1 6 13 0 1", "3 1 6 14 0 1"]
)
def test_malformed_hydrogen_annotations_do_not_replace_the_actual_ctab(replacement):
    block = topology_v3000_block(Chem.MolFromSmiles("C[13CH3]"))
    damaged = block.replace("3 1 6 13 0 1", replacement)
    assert damaged != block
    rd = Chem.MolFromMolBlock(damaged, sanitize=False, removeHs=False)
    restore_topology_annotations(rd)
    assert rd.GetAtomWithIdx(1).GetNumExplicitHs() == 0
    assert rd.GetAtomWithIdx(1).GetTotalNumHs() == 3
