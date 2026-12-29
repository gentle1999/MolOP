from __future__ import annotations

from dataclasses import dataclass
from types import SimpleNamespace
from typing import Literal
from xml.etree import ElementTree as ET

import pytest
from _helpers_export import CML_ENGINES, Frame, requires_openbabel_cml
from rdkit import Chem

from molop import AutoTextParser
from molop.io.codec_types import StructureLevel
from molop.io.codecs.cml_codec import CMLFrameWriter, CMLWriter


@dataclass
class DummyFrame:
    frame_id: int
    rdmol: object | None = None
    omol: object | None = None


@pytest.mark.parametrize("engine", CML_ENGINES)
@pytest.mark.parametrize(
    "smiles,counts",
    [
        ("F[C@](Cl)(Br)I\nN", [1, 5, 1]),
        ("[F:1][C@@H:2]([Cl:3])[Br:4]\n[CH3:11]/[CH:12]=[CH:13]/[CH3:14]", [4, 4, 4]),
    ],
    ids=["tetrahedral", "mapped-stereo"],
)
def test_cml_writer_renders_selected_frames_in_one_file(engine, smiles, counts) -> None:
    source = AutoTextParser(smiles, parser_detection="smi")
    rendered = source.format_transform("cml", frame=[1, 0, 1], engine=engine)
    document = ET.fromstring(rendered)
    molecules = document.findall(".//{*}molecule")
    assert [len(m.findall(".//{*}atom")) for m in molecules] == counts
    ids = [
        node.attrib[key]
        for node in document.iter()
        for key in ("id", "molID")
        if key in node.attrib
    ]
    assert len(ids) == len(set(ids))
    for molecule in molecules:
        atom_ids = {node.attrib["id"] for node in molecule.findall(".//{*}atom")}
        for node in molecule.iter():
            for key, value in node.attrib.items():
                if key.startswith("atomRefs"):
                    assert set(value.split()) <= atom_ids
    assert len(molecules[1].findall(".//{*}bond")) == counts[1] - 1
    assert (
        molecules[1].find(".//{*}bondStereo" if engine == "rdkit" else ".//{*}atomParity")
        is not None
    )
    if engine == "rdkit":
        for model in source.frames:
            mol = Chem.MolFromMrvBlock(model.format_transform("cml"))
            assert Chem.MolToSmiles(mol) == Chem.MolToSmiles(model.rdmol)


@pytest.mark.parametrize(
    "options,expected",
    [
        ({"frame": -1}, "cml:c"),
        ({"frame": [2, 0, 2], "embed_in_one_file": False}, ["cml:c", "cml:a", "cml:c"]),
    ],
    ids=["negative-index", "separate-blocks"],
)
def test_cml_writer_frame_selection(monkeypatch, options, expected):
    writer = CMLWriter(format_id="cml", required_level=StructureLevel.GRAPH, priority=100)
    monkeypatch.setattr("rdkit.Chem.MolToMrvBlock", lambda mol: f"cml:{mol}")
    source = SimpleNamespace(frames=[DummyFrame(i, rdmol=x) for i, x in enumerate("abc")])
    assert writer.write(source, **options) == expected


@requires_openbabel_cml
def test_cml_writer_supports_openbabel_engine() -> None:
    writer = CMLWriter(format_id="cml", required_level=StructureLevel.GRAPH, priority=100)
    omol = SimpleNamespace(write=lambda fmt: "<cml />" if fmt == "cml" else None)

    rendered = writer.write(
        SimpleNamespace(frames=[DummyFrame(0, omol=omol)]),
        frame=[0],
        embed_in_one_file=False,
        engine="openbabel",
    )

    assert rendered == ["<cml />"]


@requires_openbabel_cml
def test_missing_openbabel_plugin_still_writes_standard_cml(monkeypatch) -> None:
    from openbabel import openbabel as ob

    source = AutoTextParser("F[C@](Cl)(Br)I\n[NH4+]", parser_detection="smi")
    original = ob.OBConversion.SetOutFormat

    def without_cml(conversion, fmt, *args):
        return False if fmt == "cml" else original(conversion, fmt, *args)

    monkeypatch.setattr(ob.OBConversion, "SetOutFormat", without_cml)
    with pytest.warns(RuntimeWarning, match="Open Babel has no CML writer"):
        single = source[1].format_transform("cml", engine="openbabel")
    namespace = "{http://www.xml-cml.org/schema}"
    assert ET.fromstring(single).find(f"{namespace}molecule").attrib["formalCharge"] == "1"
    with pytest.warns(RuntimeWarning, match="Open Babel has no CML writer"):
        combined = source.format_transform("cml", engine="openbabel", frame=[1, 0, 1])
    molecules = ET.fromstring(combined).findall(f"{namespace}molecule")
    assert [m.attrib["formalCharge"] for m in molecules] == ["1", "0", "1"]
    assert [m.attrib["id"] for m in molecules] == ["m1", "m2", "m3"]
    parity = molecules[1].find(f".//{namespace}atomParity")
    assert parity is not None
    refs = parity.attrib["atomRefs4"].split()
    assert len(refs) == 4
    assert set(refs) <= {a.attrib["id"] for a in molecules[1].findall(f".//{namespace}atom")}


@requires_openbabel_cml
def test_openbabel_writer_errors_do_not_trigger_a_backend_change(monkeypatch) -> None:
    from openbabel import openbabel as ob

    source = AutoTextParser("N", parser_detection="smi")

    def fail_write(self, fmt):
        raise ValueError("cannot serialize molecule")

    monkeypatch.setattr(ob.OBConversion, "SetOutFormat", lambda self, fmt: True)
    monkeypatch.setattr(type(source[0].omol), "write", fail_write)
    with pytest.raises(ValueError, match="cannot serialize molecule"):
        source[0].format_transform("cml", engine="openbabel")


@pytest.mark.parametrize("output", [None, "", "  ", b"<molecule />"])
@pytest.mark.parametrize("engine", CML_ENGINES)
def test_cml_writer_rejects_missing_or_non_text_output(monkeypatch, output, engine):
    writer = CMLFrameWriter(format_id="cml", required_level=StructureLevel.GRAPH, priority=100)
    if engine == "rdkit":
        monkeypatch.setattr("rdkit.Chem.MolToMrvBlock", lambda mol: output)
        frame = DummyFrame(0, rdmol="frame")
    else:
        frame = DummyFrame(0, omol=SimpleNamespace(write=lambda fmt: output))
    with pytest.raises(ValueError, match="No CML text"):
        writer.write(frame, engine=engine)


def test_cml_writer_requires_frames() -> None:
    writer = CMLWriter(format_id="cml", required_level=StructureLevel.GRAPH, priority=100)

    with pytest.raises(TypeError, match="BaseChemFile-compatible"):
        writer.write(object())


def test_cml_frame_writer_renders_single_frame(monkeypatch: pytest.MonkeyPatch) -> None:
    writer = CMLFrameWriter(format_id="cml", required_level=StructureLevel.GRAPH, priority=100)
    monkeypatch.setattr("rdkit.Chem.MolToMrvBlock", lambda mol: f"cml:{mol}")

    rendered = writer.write(DummyFrame(0, rdmol="frame"), engine="rdkit")

    assert rendered == "cml:frame"


def test_cml_frame_writer_rejects_unknown_engine() -> None:
    writer = CMLFrameWriter(format_id="cml", required_level=StructureLevel.GRAPH, priority=100)

    with pytest.raises(ValueError, match="Unsupported engine"):
        writer.write(DummyFrame(0, rdmol="frame"), engine="not-a-real-engine")


def test_windows_cml_engine_selection_matches_preflight_and_execution(monkeypatch):
    from molop.io.codec_registry import get_writer_option_specs
    from molop.io.logic.coords import _requirements
    from molop.io.logic.coords.frame_models import CMLFileFrame

    def choices(target):
        specs = get_writer_option_specs(target)
        return next(spec.value_candidates for spec in specs if spec.name == "engine")

    assert choices("cml") == CML_ENGINES
    monkeypatch.setattr(_requirements, "CMLEngine", Literal["rdkit"])
    monkeypatch.setattr(CMLFileFrame, "CMLEngine", Literal["rdkit"])
    assert choices("cml") == ("rdkit",)
    assert choices("sdf") == ("rdkit", "openbabel")
    job = AutoTextParser("[H]C#N", parser_detection="smi")
    for source in (job, job[0]):
        checked = source.check_export("cml", engine="openbabel")
        assert not checked.ok and "engine='rdkit'" in checked.failure.message
        with pytest.raises(ValueError, match="engine='rdkit'"):
            source.format_transform("cml", engine="openbabel")
        plan = source.check_export("cml", engine="rdkit")
        assert plan.ok
        text = source.format_transform(plan)
        assert text == source.format_transform("cml")
        restored = AutoTextParser(text, parser_detection="cml")[0]
        assert restored.atoms == [1, 6, 7]
        assert restored.bonds == [(0, 1, 1, 0), (1, 2, 3, 0)]


@pytest.mark.parametrize("storage", ["disk", "memory"])
@pytest.mark.parametrize("engine", CML_ENGINES)
def test_cml_models_render_the_same_selection_via_native_and_registered_paths(storage, engine):
    import numpy as np

    from molop.io.logic.coords.frame_models.CMLFileFrame import CMLFileFrameDisk, CMLFileFrameMemory
    from molop.io.logic.coords.models.CMLFile import CMLFileDisk, CMLFileMemory
    from molop.unit import atom_ureg

    file_cls, frame_cls = (
        (CMLFileDisk, CMLFileFrameDisk)
        if storage == "disk"
        else (CMLFileMemory, CMLFileFrameMemory)
    )
    source = file_cls()
    for atom, order, length in ((7, 3, 1.09753), (1, 1, 0.74)):
        source.append(
            frame_cls(
                atoms=[atom, atom],
                coords=np.array([[0.0, -0.23, 0.0], [0.0, -0.23, length]]) * atom_ureg.angstrom,
                bonds=[(0, 1, order, 0)],
                formal_charges=[0, 0],
                formal_num_radicals=[0, 0],
            )
        )

    options = {"engine": engine, "frame": [1, -2, 1]}
    checked = source.check_export("cml", strict=True, **options)
    combined = source.format_transform(checked)
    assert source._render(**options) == source.format_transform("cml", **options) == combined
    root = ET.fromstring(combined)
    assert [bond.attrib["order"] for bond in root.findall(".//{*}bond")] == ["1", "3", "1"]
    assert [float(atom.attrib["z3"]) for atom in root.findall(".//{*}atom")] == pytest.approx(
        [0, 0.74, 0, 1.09753, 0, 0.74], abs=5.1e-6
    )
    split = source._render(embed_in_one_file=False, **options)
    assert split == source.format_transform("cml", embed_in_one_file=False, **options)
    assert split[0] == split[2] == source[1]._render(engine=engine)
    assert split[1] == source[0].format_transform("cml", engine=engine)


def test_cml_registry_selects_the_graph_models_in_both_domains():
    from molop.io.codec_registry import default_registry
    from molop.io.codecs._shared.writer_helpers import FileRendererWriter, FrameRendererWriter
    from molop.io.logic.coords.frame_models.CMLFileFrame import CMLFileFrameDisk
    from molop.io.logic.coords.models.CMLFile import CMLFileDisk

    document = default_registry.resolve_writer("cml", domain="file")
    record = default_registry.resolve_writer("cml", domain="frame")
    assert isinstance(document, FileRendererWriter)
    assert isinstance(record, FrameRendererWriter)
    assert document.file_cls is CMLFileDisk
    assert document.frame_cls is record.frame_cls is CMLFileFrameDisk
    assert record.required_level == document.required_level == StructureLevel.GRAPH
    assert record.priority == document.priority == 100
    assert CMLWriter("legacy", StructureLevel.GRAPH, 9).priority == 9
    assert CMLFrameWriter("legacy", StructureLevel.GRAPH, 9).format_id == "legacy"


@pytest.mark.parametrize("engine", CML_ENGINES)
def test_cml_registered_writer_rejects_unverified_backend_proxies(engine):
    from molop.io.codec_exceptions import MissingExportData
    from molop.io.codec_registry import default_registry

    field = "rdmol" if engine == "rdkit" else "omol"
    source = Frame(**{field: SimpleNamespace(write=lambda fmt: "<cml/>")})
    checked = source.check_export("cml", engine=engine)
    assert checked.missing == ("graph",)
    assert source.format_transform("cml", engine=engine, return_report=True).missing == ("graph",)
    with pytest.raises(MissingExportData) as record:
        default_registry.write_frame("cml", source, engine=engine)
    with pytest.raises(MissingExportData) as document:
        default_registry.write("cml", SimpleNamespace(frames=[source]), engine=engine)
    assert record.value.fields == document.value.fields == checked.missing
