"""Structural writer contracts independent of the reader and storage model."""

from types import SimpleNamespace

import numpy as np
import pytest
from _helpers_export import Frame
from rdkit import Chem

from molop import AutoMemoryParser, PeriodicCell, PeriodicStructure
from molop.io.base_models._format_transform import FrameFormatTransformMixin
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_registry import Registry, write, write_frame
from molop.io.codec_types import ParseResult, StructureLevel
from molop.unit import atom_ureg


@pytest.mark.parametrize("target", ["sdf", "smi", "cml"])
@pytest.mark.parametrize("smiles", ["[13CH3:1][C@H:2](F)Cl", "F/C=C/Br", "[Na+]"])
def test_provided_graph_needs_no_conformer_and_preserves_stereo(target, smiles):
    mol = Chem.MolFromSmiles(smiles)
    mol.SetProp("note", "original data")
    before = mol.ToBinary(Chem.PropertyPickleOptions.AllProps)

    class Holder(FrameFormatTransformMixin):
        calls = 0

        @property
        def rdmol(self):
            self.calls += 1
            return mol

    source = Holder()
    result = source.format_transform(target, return_report=True)
    assert source.calls == 1
    assert result.ok
    assert result.value == write_frame(target, mol)
    assert result.value == write_frame(
        target, ParseResult(SimpleNamespace(rdmol=mol), StructureLevel.COORDS)
    )
    if target == "cml":
        restored = Chem.MolFromMrvBlock(result.value)
    elif target == "sdf":
        restored = Chem.MolFromMolBlock(result.value)
        assert "original data" in result.value
    else:
        restored = Chem.MolFromSmiles(result.value)
    assert before == mol.ToBinary(Chem.PropertyPickleOptions.AllProps)
    assert Chem.MolToSmiles(restored) == Chem.MolToSmiles(mol)


@pytest.mark.parametrize("target", ["sdf", "smi", "cml"])
@pytest.mark.parametrize("status", ["suspicious_fallback", "failed", "marked", "empty"])
def test_untrusted_graph_cannot_be_laundered_by_wrapping_or_relabeling(target, status):
    mol = Chem.MolFromSmiles("CC") if status != "empty" else Chem.Mol()
    frame = Frame(rdmol=mol)
    if status == "marked":
        mol.SetProp("_MolGRReconstructionStatus", "suspicious_fallback")
    elif status != "empty":
        frame.topology_reconstruction_status = status
    assert frame.check_export(target).missing == ("graph",)
    with pytest.raises(MissingExportData):
        write_frame(target, ParseResult(frame, StructureLevel.GRAPH))


@pytest.mark.parametrize("target", ["smi", "sdf", "cml"])
def test_graph_writers_only_materialize_selected_records(target):
    class Skipped:
        @property
        def rdmol(self):
            raise AssertionError("An unselected graph must not be touched")

    frame = Frame(
        atoms=np.array([8, 1, 1]),
        bonds=[(0, 1, 1, 0), (0, 2, 1, 0)],
        formal_charges=[0, 0, 0],
        formal_num_radicals=[0, 0, 0],
    )
    file = SimpleNamespace(frames=[Skipped(), frame])
    direct = write_frame(target, frame)
    assert write(target, file, frame=[1, 1], embed_in_one_file=False) == [direct, direct]
    assert direct.strip()
    assert "rdmol" not in vars(frame)


def test_existing_graph_plugin_still_gets_its_raw_graph():
    registry = Registry(autoload_defaults=False)
    mol = Chem.MolFromSmiles("C")

    @registry.writer_factory(
        format_id="external", required_level=StructureLevel.GRAPH, domain="frame"
    )
    def raw_graph_writer():
        return SimpleNamespace(write=lambda graph: graph)

    assert registry.write_frame("external", SimpleNamespace(rdmol=mol)) is mol


def test_periodic_structure_can_write_xyz_without_an_electronic_state():
    structure = PeriodicStructure(
        atoms=["He"],
        coords=[[1, 2, 3]],
        cell=PeriodicCell(vectors=np.eye(3) * 8, pbc=(True, False, True)),
    )
    result = structure.format_transform("xyz", return_report=True)
    assert result.ok and "charge" not in result.value
    assert {f for warn in result.warnings for f in warn.fields} == {"cell", "pbc"}
    assert AutoMemoryParser(result.value)[0].atoms == [2]
    comment = 'Lattice="8 0 0 0 8 0 0 0 8" pbc="T F T"'
    check = structure.check_export("xyz", comment=comment)
    assert check.ok and not check.warnings
    assert structure.check_export("smi").missing == ("graph",)
    assert structure.check_export("gjf", method="HF", basis_set="sto-3g").missing == (
        "charge",
        "multiplicity",
    )
    assert structure.check_export(
        "gjf", method="HF", basis_set="sto-3g", charge=0, multiplicity=1
    ).ok


@pytest.mark.parametrize("names", [{"atoms": (8, 1)}, {"atom_symbols": ("O", "H")}])
def test_xyz_uses_dimensions_and_live_attributes_without_probing_graph(names):
    class Positions(Frame):
        @property
        def rdmol(self):
            raise AssertionError("Plain XYZ needs no graph")

    coords = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 0.097]]) * atom_ureg.nanometer
    frame = Positions(**names, coords=coords)
    assert frame.check_export("poscar").missing == ("cell",)
    frame.cell = PeriodicCell(vectors=np.eye(3) * 5)
    assert frame.check_export("poscar").ok
    block = frame.format_transform("xyz")
    assert "charge" not in block
    restored = AutoMemoryParser(block)[0]
    assert restored.atoms == [8, 1]
    np.testing.assert_allclose(restored.coords.m, coords.m_as("angstrom"))
    frame.charge, frame.multiplicity = 0, 2
    assert "charge 0 multiplicity 2" in frame.format_transform("xyz")
    assert coords.units == atom_ureg.nanometer


def test_xyz_reports_missing_and_rejects_invalid_data():
    assert Frame(coords=[[0, 0, 0]]).check_export("xyz").missing == ("atoms",)
    assert Frame(atoms=[2]).check_export("xyz").missing == ("coords",)
    for coords in (
        [[np.nan, 0, 1]],
        [[0, 0]],
        [[0, 0, 0], [1, 0, 0]],
        np.ones((1, 3)) * atom_ureg.second,
    ):
        with pytest.raises(ValueError):
            write_frame("xyz", SimpleNamespace(atoms=[2], coords=coords))


@pytest.mark.parametrize("target", ["sdf", "cml", "smi"])
@pytest.mark.parametrize("explicit", [False, True])
def test_periodic_chain_is_not_an_isolated_acetylene(target, explicit):
    from molop import AutoFileParser

    job = AutoFileParser("docs/assets/examples/polyacetylene.xyz")
    source = job[0]
    if explicit:
        source.reconstruct_periodic_bonds().require_success()
    attrs = Frame(
        atom_symbols=source.atom_symbols,
        coords=source.coords,
        charge=0,
        multiplicity=1,
        cell=source.periodic_cell,
        periodic_bonds=source.periodic_bonds,
    )
    for value in (source, attrs, job):
        check = value.check_export(target)
        assert check.ok is not explicit
        result = value.format_transform(check, return_report=True)
        assert not result.ok and result.missing == ("graph",)
        assert "periodic" in result.failure.hint
        with pytest.raises(MissingExportData, match="Periodic"):
            value.format_transform(target)
    assert bool(source.periodic_bonds) == explicit


@pytest.mark.parametrize("target", ["sdf", "cml", "smi"])
def test_cell_does_not_block_finite_molecule_or_explicit_graph(target):
    frame = Frame(
        atom_symbols=["O", "H", "H"],
        coords=[[0, 0, 0], [0, 0, 0.96], [0.93, 0, -0.24]],
        charge=0,
        multiplicity=1,
    )
    reference = frame.format_transform(target)
    frame.cell = PeriodicCell(vectors=np.eye(3) * 8)
    assert frame.format_transform(target) == reference
    frame.cell = PeriodicCell(vectors=np.eye(3) * 0.8, pbc=(False,) * 3)
    assert frame.format_transform(target) == reference
    frame.cell = PeriodicCell(vectors=np.eye(3) * 0.8)
    plan = frame.check_export(target)
    assert plan.ok
    assert frame.format_transform(plan, return_report=True).missing == ("graph",)
    frame.rdmol = Chem.AddHs(Chem.MolFromSmiles("O"))
    assert frame.check_export(target).ok


@pytest.mark.parametrize("target", ["sdf", "cml"])
def test_graph_writers_preserve_explicit_coordinates_on_a_copy(target):
    graph = Chem.MolFromSmiles("C=O")
    positions = np.array([[0.25, 0.1, 0.4], [1.47, 0.1, 0.4]])
    frame = Frame(
        rdmol=graph, atom_symbols=["C", "O"], coords=(positions * atom_ureg.angstrom).to("bohr")
    )
    raw = frame.format_transform(target)
    restored = Chem.MolFromMolBlock(raw) if target == "sdf" else Chem.MolFromMrvBlock(raw)
    np.testing.assert_allclose(restored.GetConformer().GetPositions(), positions)
    assert not graph.GetNumConformers()
    frame.atom_symbols = ["O", "C"]
    with pytest.raises(ValueError, match="atom order"):
        frame.format_transform(target)
    assert frame.check_export("smi").ok


@pytest.mark.parametrize("target", ["sdf", "cml"])
def test_explicit_coordinates_keep_a_matching_2d_depiction(target):
    from rdkit.Chem import rdDepictor

    graph = Chem.MolFromSmiles("F[C@H](Cl)Br")
    rdDepictor.Compute2DCoords(graph)
    positions = graph.GetConformer().GetPositions()
    frame = Frame(rdmol=graph, coords=(positions * atom_ureg.angstrom).to("bohr"))
    assert write_frame(target, frame) == write_frame(target, graph)
    assert not graph.GetConformer().Is3D()
    positions[0, 2] = 0.2
    frame.coords = positions
    raw = write_frame(target, frame)
    restored = Chem.MolFromMolBlock(raw) if target == "sdf" else Chem.MolFromMrvBlock(raw)
    assert restored.GetConformer().Is3D()
    assert not graph.GetConformer().Is3D()
