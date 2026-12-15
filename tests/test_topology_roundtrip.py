from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from molgr.utils.converter import METAL_UNPAIRED_ELECTRONS_PROP
from rdkit import Chem
from rdkit.Chem import AllChem

from molop import AutoFileParser, AutoTextParser
from molop.io.base_models.Molecule import Molecule
from molop.structure.FormatConverter import rdmol_to_gjf_geom, validate_rdmol
from molop.structure.serialization import sdf_block, topology_v3000_block
from molop.structure.topology import get_total_multiplicity


ROOT = Path(__file__).parent / "test_files"
ORCA = ROOT / "orca" / "single_point_inputs"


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

    for block in [frame.topology_v3000_molblock, frame.format_transform("sdf")]:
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


@pytest.mark.parametrize("smiles", ["F/C=C/Cl", "F/C=C\\Cl"])
def test_sdf_records_double_bond_stereo_in_the_graph_and_bond_tuples(smiles: str) -> None:
    graph = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(graph, randomSeed=8) == 0
    original = Molecule.from_rdmol(graph)
    frame = AutoTextParser(sdf_block(graph, reconstructed=True), parser_detection="sdf")[0]
    assert frame.bonds == original.bonds
    assert frame.rdmol.GetBondWithIdx(1).GetStereo() == graph.GetBondWithIdx(1).GetStereo()
    assert list(frame.rdmol.GetBondWithIdx(1).GetStereoAtoms()) == [0, 3]


@pytest.mark.parametrize("count", [-1, 123])
def test_sdf_rejects_impossible_metal_spin_annotations(count: int) -> None:
    from molop.io.logic.coords.frame_parsers._coords_extractors import extract_sdf_frame_payload

    graph = Chem.MolFromSmiles("[Cu+2]")
    graph.GetAtomWithIdx(0).SetIntProp(METAL_UNPAIRED_ELECTRONS_PROP, count)
    Chem.CreateAtomIntPropertyList(graph, METAL_UNPAIRED_ELECTRONS_PROP)
    with pytest.raises(ValueError, match="Invalid metal spin count"):
        extract_sdf_frame_payload(Chem.SDWriter.GetText(graph))
