"""FakeG frame hooks emit body records, while the registered format emits files."""

from collections import Counter
from pathlib import Path

import numpy as np
import pytest

from molop import AutoFileParser, AutoMemoryParser, AutoParser
from molop.io.base_models.Molecule import Molecule
from molop.io.codec_registry import Registry
from molop.io.logic.gaussian.log.frame_models.G16LogFileFrame import (
    G16LogFileFrameMemory,
    G16LogFileFrameMixin,
)
from molop.io.logic.gaussian.log.parsers.G16LogFileParser import G16LogFileParserMemory
from molop.unit import atom_ureg


WATER = Path(__file__).parent / "test_files/g16log/water_raman_hf_sto3g.log"


@pytest.mark.parametrize("in_memory", [False, True])
def test_frame_hooks_render_the_component_body_without_touching_the_source(monkeypatch, in_memory):
    source = (
        G16LogFileParserMemory().parse(WATER.read_text(encoding="utf-8"))
        if in_memory
        else AutoFileParser(WATER)
    )
    frame = source[-1]
    coords, standard, vibrations = frame.coords, frame.standard_coords, frame.vibrations
    expected = frame.render_fakeg()
    assert "Frequencies --" in expected and "Symbolic Z-matrix:" not in expected

    def reject_smiles(self):
        pytest.fail("A Gaussian log record must not request a molecular graph")

    monkeypatch.setattr(Molecule, "to_canonical_SMILES", reject_smiles)
    assert frame._render() == frame._prepare_export().render() == expected
    assert source.render_fakeg(frame=-1, embed_in_one_file=False) == [expected]
    checked = frame.check_export("fakeg")
    assert checked.ok
    document = frame.format_transform(checked)
    assert document == frame.format_transform("fakeg") == source.format_transform("fakeg")
    assert "Symbolic Z-matrix:" in document and expected in document
    assert frame.coords is coords and frame.standard_coords is standard
    assert frame.vibrations is vibrations


def test_empty_log_record_fails_before_body_rendering():
    frame = G16LogFileFrameMemory()
    for hook in (frame._prepare_export, frame._render, frame.render_fakeg):
        with pytest.raises(ValueError, match="non-empty geometry"):
            hook()


@pytest.mark.parametrize("joined", [True, False])
def test_registered_fakeg_prepares_and_renders_each_changed_body_once(monkeypatch, joined):
    source = AutoMemoryParser("2\nfirst\nH 0 0 0\nH 0 0 0.7\n2\nsecond\nH 0 0 0\nH 0 0 0.8\n")
    calls = Counter()
    prepare = G16LogFileFrameMixin._prepare_export
    render = G16LogFileFrameMixin._render

    def watch_prepare(self, **kwargs):
        calls["prepare"] += 1
        return prepare(self, **kwargs)

    def watch_render(self, **kwargs):
        calls["render"] += 1
        return render(self, **kwargs)

    monkeypatch.setattr(G16LogFileFrameMixin, "_prepare_export", watch_prepare)
    monkeypatch.setattr(G16LogFileFrameMixin, "_render", watch_render)
    options = {"frame": [0, -1, 0], "embed_in_one_file": joined}
    plan = source.check_export("fakeg", **options)
    assert plan.ok and calls == {"prepare": 2}
    initial = source.format_transform(plan)
    assert calls == {"prepare": 2, "render": 2}
    if joined:
        assert initial.count("Symbolic Z-matrix:") == 3
        assert initial.count("Link1:") == 2
    else:
        assert len(initial) == 3 and initial[0] == initial[2] != initial[1]
        assert all("Symbolic Z-matrix:" in document for document in initial)
    source[1].coords.m[1, 2] += 0.1
    updated = source.format_transform(plan)
    assert calls == {"prepare": 3, "render": 3}
    assert updated != initial and updated == source.format_transform("fakeg", **options)


@pytest.mark.parametrize("joined", [True, False])
def test_worker_cached_body_can_supply_a_standard_only_header(tmp_path, joined):
    paths = [tmp_path / f"water{i}.log" for i in range(2)]
    for path in paths:
        path.write_bytes(WATER.read_bytes())
    batch = AutoParser(paths, n_jobs=1)
    for index, source in enumerate(batch):
        first = source[0]
        first.standard_coords = first.coords.copy()
        if index:
            matrix = np.eye(4)
            matrix[0, 3] = 0.7
            first.standard_orientation_transformation_matrix = matrix
        first.coords = np.empty((0, 3)) * atom_ureg.angstrom

    options = {"frame": [0, 1], "embed_in_one_file": joined}
    checked = batch.check_export("fakeg", n_jobs=2, **options)
    initial = batch.format_transform(checked)
    assert len(initial) == 2
    # The first body's cached text survived the process boundary. The coordinates
    # reconstructed in that worker did not, and the next edit needs another header.
    for source in batch:
        source[1].coords.m[0, 0] += 0.13
    updated = batch.format_transform(checked)
    assert updated != initial and updated == batch.format_transform("fakeg", n_jobs=1, **options)
    assert all(len(source[0].coords) == 0 for source in batch)


@pytest.mark.parametrize("fmt", ["orcaout", "xtbout", "gxtbout"])
def test_read_only_log_formats_are_discovered_through_their_parsers(fmt):
    registry = Registry()
    assert registry.select_reader("job.out", fmt)[0].format_id == fmt
    assert registry.select_memory_reader(fmt)[0].format_id == fmt
    assert fmt not in registry.get_supported_writer_formats()
