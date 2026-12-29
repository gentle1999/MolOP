"""Retain coordinate bonds and report only verified SMILES spin changes."""

import warnings
from pathlib import Path
from types import SimpleNamespace

import pytest
from _helpers_export import Frame as _Host
from molgr.utils.converter import METAL_UNPAIRED_ELECTRONS_PROP
from rdkit import Chem

from molop import AutoFileParser, AutoTextParser
from molop.io.base_models._format_transform import FrameFormatTransformMixin
from molop.io.base_models.Molecule import Molecule
from molop.io.codec_exceptions import FormatMismatchError
from molop.io.codec_registry import write, write_frame
from molop.io.export_report import export_warnings


TRAJECTORY = Path(__file__).parent / "test_files/vasp_structure/XDATCAR"


def _closed_shell_pair(smiles):
    graph = Chem.MolFromSmiles(smiles)
    acceptor = graph.GetAtomWithIdx(0)
    acceptor.SetNumRadicalElectrons(0)
    acceptor.SetIntProp(METAL_UNPAIRED_ELECTRONS_PROP, 0)
    return graph


@pytest.mark.parametrize("api", ["frame", "combined", "split"])
def test_smiles_spin_warning_matches_readback_once_per_selected_export(api):
    # Here we are testing finite, isolated pairs without the NaCl lattice.
    xyz = AutoFileParser(TRAJECTORY).format_transform("xyz", frame="all")
    trajectory = AutoTextParser(xyz)
    source = trajectory[-1] if api == "frame" else trajectory
    options = {} if api == "frame" else {"frame": [2, 0, 2], "embed_in_one_file": api == "combined"}
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        preview = source.check_export("smi", **options)
    assert preview.ok and not any(note.code == "smi_spin" for note in preview.warnings)
    with pytest.warns(RuntimeWarning, match="multiplicity from 1 to 8") as caught:
        executed = source.format_transform(preview, return_report=True)
    assert len(caught) == 1 and executed.ok
    assert source.format_transform(preview, return_report=True) == executed
    with pytest.warns(RuntimeWarning, match="Use SDF") as caught:
        result = source.format_transform("smi", return_report=True, **options)
    assert len(caught) == 1 and result.ok and result == executed
    notes = [w for w in result.warnings if w.code == "smi_spin"]
    assert len(notes) == 1 and notes[0].message == str(caught[0].message)
    assert notes[0].fields == ("multiplicity",)
    blocks = result.value if api == "split" else result.value.splitlines()
    assert len(blocks) == (1 if api == "frame" else 3)
    for token in blocks:
        restored = AutoTextParser(token)[0]
        assert restored.multiplicity == 8
        assert restored.rdmol.GetBondWithIdx(0).GetBondType() == Chem.BondType.DATIVE
    assert trajectory[-1].multiplicity == 1
    assert trajectory[-1].formal_num_radicals == [0, 0]
    assert trajectory[-1].rdmol.GetBondWithIdx(0).GetBondType() == Chem.BondType.DATIVE
    sdf = AutoTextParser(trajectory[-1].format_transform("sdf"))[0]
    assert sdf.multiplicity == 1 and sdf.formal_num_radicals == [0, 0]
    assert sdf.rdmol.GetBondWithIdx(0).GetBondType() == Chem.BondType.DATIVE


@pytest.mark.parametrize("smiles", ["[Na+]<-[Cl-]", "[K+]<-[Cl-]", "[Mg+2]<-[O-2]"])
def test_custom_graph_keeps_its_bond_and_spin_attributes_when_smiles_is_lossy(smiles):
    graph = _closed_shell_pair(smiles)
    source = _Host(rdmol=graph)
    snapshot = graph.ToBinary(Chem.PropertyPickleOptions.AllProps)
    with pytest.warns(RuntimeWarning, match="spin multiplicity"):
        result = source.format_transform("smi", return_report=True)
    assert result.ok and [w.code for w in result.warnings] == ["smi_spin"]
    with pytest.warns(RuntimeWarning, match="spin multiplicity"):
        assert write_frame("smi", graph) == result.value
    assert graph.ToBinary(Chem.PropertyPickleOptions.AllProps) == snapshot
    assert graph.GetNumConformers() == 0
    assert (
        AutoTextParser(result.value)[0].rdmol.GetBondWithIdx(0).GetBondType()
        == Chem.BondType.DATIVE
    )


def test_smiles_that_the_reader_would_reject_cannot_overwrite_a_file(tmp_path):
    graph = _closed_shell_pair("[Li+]<-[Cl-]")
    model = Molecule.from_rdmol(graph)
    with pytest.raises(FormatMismatchError, match="available electrons"):
        AutoTextParser(Chem.MolToSmiles(graph), parser_detection="smi")
    path = tmp_path / "ions.smi"
    path.write_text("previous")
    preview = model.check_export("smi", file_path=path)
    assert preview.ok
    result = model.format_transform(preview, write_to_disk=True, return_report=True)
    assert not result.ok and "Use SDF" in result.failure.message
    assert path.read_text() == "previous"
    with pytest.raises(ValueError, match="available electrons"):
        model.format_transform("smi", file_path=path, write_to_disk=True)
    assert path.read_text() == "previous"


def test_single_electron_dative_bond_is_not_silently_written_as_unspecified():
    graph = Chem.RWMol(Chem.MolFromSmiles("N.[Cu+2]"))
    graph.AddBond(0, 1, Chem.BondType.DATIVEONE)
    graph.UpdatePropertyCache(strict=False)
    source = _Host(rdmol=graph)
    preview = source.check_export("smi")
    assert not preview.ok and "one-electron dative bond" in preview.failure.message
    with pytest.raises(ValueError, match="one-electron dative bond"):
        source.format_transform("smi")
    assert graph.GetBondWithIdx(0).GetBondType() == Chem.BondType.DATIVEONE


@pytest.mark.parametrize(
    "smiles",
    ["CCO", "[CH3]", "[Na+].[Cl-]", "[Cu+]<-[Cl-]", "[Zn+2]<-[O-2]", "N->[B-](F)(F)F"],
)
def test_spin_preserving_smiles_do_not_warn(smiles):
    frame = AutoTextParser(smiles)[0]
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        check = frame.check_export("smi")
        result = frame.format_transform("smi", return_report=True)
    assert result.ok and check.ok and check.warnings == result.warnings
    assert not any(w.code == "smi_spin" for w in result.warnings)
    assert AutoTextParser(result.value)[0].multiplicity == frame.multiplicity


def test_spin_reporting_does_not_materialize_a_lazy_graph():
    class LazyFrame:
        @property
        def rdmol(self):
            raise AssertionError("Loss reporting cannot ask for a graph")

    assert export_warnings("smi", [LazyFrame()], {}) == ()


def test_raw_writer_checks_each_frame_and_coalesces_spin_warnings():
    source = SimpleNamespace(rdmol=_closed_shell_pair("[Na+]<-[Cl-]"))
    file = SimpleNamespace(frames=[source, source])
    with pytest.warns(RuntimeWarning, match="spin multiplicity") as caught:
        text = write("smi", file, frame="all")
    assert len(caught) == 1 and len(text.splitlines()) == 2
    file.frames[1] = SimpleNamespace(rdmol=_closed_shell_pair("[Li+]<-[Cl-]"))
    with pytest.warns(RuntimeWarning), pytest.raises(ValueError, match="available electrons"):
        write("smi", file, frame="all")


@pytest.mark.parametrize(("target", "code"), [("smi", "smi_spin"), ("cml", "cml_coordination")])
def test_warnings_use_the_rendered_graph_even_when_the_input_is_not_cached(target, code):
    calls = []

    class Source(FrameFormatTransformMixin):
        @property
        def rdmol(self):
            calls.append("rdmol")
            return _closed_shell_pair("[Na+]<-[Cl-]")

    source = Source()
    check = source.check_export(target)
    assert check.ok and not calls and not check.warnings
    with pytest.warns(RuntimeWarning) as caught:
        executed = source.format_transform(check, return_report=True)
    assert source.format_transform(check, return_report=True) == executed
    assert calls == ["rdmol"]
    assert executed.ok and [w.code for w in executed.warnings] == [code]
    assert len(caught) == 1 and executed.warnings[0].message == str(caught[0].message)
    assert not _Host(rdmol=Chem.MolFromSmiles("C")).check_export(target).warnings
