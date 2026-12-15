from __future__ import annotations

from typing import Any
from xml.etree import ElementTree as ET

import pytest
from openbabel import openbabel as ob

from molop import AutoTextParser
from molop.io.codec_types import StructureLevel
from molop.io.codecs.cml_codec import CMLFrameWriter, CMLWriter


class DummyFrame:
    def __init__(self, frame_id: int, *, rdmol: object | None = None, omol: Any = None) -> None:
        self.frame_id = frame_id
        self.rdmol = rdmol
        self.omol = omol


class DummyFile:
    def __init__(self, frames: list[DummyFrame]) -> None:
        self.frames = frames


@pytest.mark.parametrize("engine", ["rdkit", "openbabel"])
def test_cml_writer_renders_selected_frames_in_one_file(engine) -> None:
    source = AutoTextParser("F[C@](Cl)(Br)I\nN", parser_detection="smi")
    rendered = source.format_transform("cml", frame=[1, 0, 1], engine=engine)
    document = ET.fromstring(rendered)
    molecules = document.findall(".//{*}molecule")
    assert [len(m.findall(".//{*}atom")) for m in molecules] == [1, 5, 1]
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
    assert len(molecules[1].findall(".//{*}bond")) == 4
    assert (
        molecules[1].find(".//{*}bondStereo" if engine == "rdkit" else ".//{*}atomParity")
        is not None
    )


def test_cml_writer_supports_negative_frame_id(monkeypatch: pytest.MonkeyPatch) -> None:
    writer = CMLWriter(format_id="cml", required_level=StructureLevel.GRAPH, priority=100)
    monkeypatch.setattr("molop.io.codecs.cml_codec.Chem.MolToMrvBlock", lambda mol: f"cml:{mol}")

    rendered = writer.write(
        DummyFile([DummyFrame(0, rdmol="a"), DummyFrame(1, rdmol="b")]),
        frame=-1,
    )

    assert rendered == "cml:b"


def test_cml_writer_can_return_selected_frames_as_separate_blocks(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    writer = CMLWriter(format_id="cml", required_level=StructureLevel.GRAPH, priority=100)
    monkeypatch.setattr("molop.io.codecs.cml_codec.Chem.MolToMrvBlock", lambda mol: f"cml:{mol}")

    rendered = writer.write(
        DummyFile(
            [
                DummyFrame(0, rdmol="a"),
                DummyFrame(1, rdmol="b"),
                DummyFrame(2, rdmol="c"),
            ]
        ),
        frame=[2, 0, 2],
        embed_in_one_file=False,
    )

    assert rendered == ["cml:c", "cml:a", "cml:c"]


def test_cml_writer_supports_openbabel_engine() -> None:
    writer = CMLWriter(format_id="cml", required_level=StructureLevel.GRAPH, priority=100)
    omol = type("DummyOMol", (), {"write": lambda self, fmt: "<cml />" if fmt == "cml" else None})()

    rendered = writer.write(
        DummyFile([DummyFrame(0, omol=omol)]),
        frame=[0],
        embed_in_one_file=False,
        engine="openbabel",
    )

    assert rendered == ["<cml />"]


def test_missing_openbabel_plugin_still_writes_standard_cml(monkeypatch) -> None:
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


def test_openbabel_writer_errors_do_not_trigger_a_backend_change(monkeypatch) -> None:
    source = AutoTextParser("N", parser_detection="smi")

    def fail_write(self, fmt):
        raise ValueError("cannot serialize molecule")

    monkeypatch.setattr(ob.OBConversion, "SetOutFormat", lambda self, fmt: True)
    monkeypatch.setattr(type(source[0].omol), "write", fail_write)
    with pytest.raises(ValueError, match="cannot serialize molecule"):
        source[0].format_transform("cml", engine="openbabel")


@pytest.mark.parametrize("output", [None, "", "  ", b"<molecule />"])
def test_cml_writer_rejects_missing_or_non_text_output(output) -> None:
    writer = CMLFrameWriter(format_id="cml", required_level=StructureLevel.GRAPH, priority=100)
    omol = type("DummyOMol", (), {"write": lambda self, fmt: output})()
    with pytest.raises(ValueError, match="No CML text"):
        writer.write(DummyFrame(0, omol=omol), engine="openbabel")


def test_cml_writer_requires_frames() -> None:
    writer = CMLWriter(format_id="cml", required_level=StructureLevel.GRAPH, priority=100)

    with pytest.raises(TypeError, match="BaseChemFile-compatible"):
        writer.write(object())


def test_cml_frame_writer_renders_single_frame(monkeypatch: pytest.MonkeyPatch) -> None:
    writer = CMLFrameWriter(format_id="cml", required_level=StructureLevel.GRAPH, priority=100)
    monkeypatch.setattr("molop.io.codecs.cml_codec.Chem.MolToMrvBlock", lambda mol: f"cml:{mol}")

    rendered = writer.write(DummyFrame(0, rdmol="frame"), engine="rdkit")

    assert rendered == "cml:frame"


def test_cml_frame_writer_rejects_unknown_engine() -> None:
    writer = CMLFrameWriter(format_id="cml", required_level=StructureLevel.GRAPH, priority=100)

    with pytest.raises(ValueError, match="Unsupported engine"):
        writer.write(DummyFrame(0, rdmol="frame"), engine="not-a-real-engine")
