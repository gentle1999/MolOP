"""Smoke checks for automatic format detection and conversion through the registry."""

from pathlib import Path

import pytest
from rdkit import Chem

from molop.io import AutoParser


DATA = Path(__file__).parent / "test_files"
XYZ = DATA / "xyz" / "dsgdb9nsd_004015-7.xyz"


@pytest.mark.parametrize(
    "source,format_id,count",
    [
        ("xyz/dsgdb9nsd_130336-5.xyz", "xyz", 13),
        ("g16log/dsgdb9nsd_131941-4+.log", "g16log", 14),
    ],
)
def test_autoparser_last_geometry(source, format_id, count):
    (model,) = AutoParser(str(DATA / source))
    assert model.detected_format_id == format_id
    assert len(model[-1].atoms) == count
    assert model[-1].coords.shape == (count, 3)


@pytest.mark.parametrize("suffix", ["sdf", "smi"])
def test_autoparser_ethanol(tmp_path, suffix):
    path = tmp_path / f"example.{suffix}"
    text = "CCO\n"
    if suffix == "sdf":
        text = Chem.MolToMolBlock(Chem.MolFromSmiles("CCO")) + "\n$$$$\n"
    path.write_text(text, encoding="utf-8")
    (model,) = AutoParser(str(path))
    assert model.detected_format_id == suffix
    assert model[-1].atoms == [6, 6, 8]
    assert model[-1].coords.shape == (3, 3)


def _convert(model, target, **options):
    text = model.format_transform(target, graph_policy="prefer", **options)
    assert isinstance(text, str) and text.strip()
    return text.strip()


def test_registry_convert_xyz_smoke():
    (model,) = AutoParser(str(XYZ))
    assert model.detected_format_id == "xyz"
    assert "M  END" in _convert(model, "sdf")
    assert "\n" not in _convert(model, "smi")
    _convert(
        model, "gjf", options="%mem=1GB", route="#p hf/3-21g", title_card="MolOP", suffix="end"
    )
    _convert(model, "cml")


def test_registry_convert_g16log_smoke():
    (model,) = AutoParser(str(DATA / "g16log/1.log"))
    assert int(_convert(model, "xyz").splitlines()[0]) == len(model[-1].atoms) > 0
    assert "\n" not in _convert(model, "smi")


def test_unknown_extension_fallback_smoke(tmp_path):
    unknown = tmp_path / "fixture.foo"
    unknown.write_bytes(XYZ.read_bytes())
    batch = AutoParser(str(unknown))
    (model,) = batch
    assert model.detected_format_id == "xyz"
    assert len(batch.filter_by_codec_id("xyz")) == 1
    assert int(_convert(model, "xyz").splitlines()[0]) == len(model[-1].atoms) > 0
