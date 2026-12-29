"""Missing geometry advice belongs to the source that can load the companion."""

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from _helpers_export import File, watch_preparations

from molop import AutoFileParser, AutoMemoryParser
from molop.io.codec_exceptions import MissingExportData
from molop.io.codecs._shared.export_diagnostics import StoredFields
from molop.io.export_report import export_failure
from molop.unit import atom_ureg


DATA = Path(__file__).parent / "test_files"


@pytest.mark.parametrize(
    "path, count",
    [("xtbout/6-6-1-hess.out", 14), ("xtbaux/standalone/stdout.out", 3)],
)
def test_missing_geometry_hint_survives_disk_and_memory_parsing(path, count):
    log = DATA / path
    for job in (AutoFileParser(log), AutoMemoryParser(log.read_bytes())):
        for source in (job, job[0]):
            for target in ("xyz", "smi", "poscar"):
                result = source.check_export(target)
                assert result.failure.code == "missing_data"
                assert f"identifies {count} atoms" in result.failure.hint
                assert "sidecars=True" in result.failure.hint
                if target == "poscar":
                    assert "cell=" in result.failure.hint


def test_shared_field_names_do_not_imply_support_for_xtb_companions():
    other = SimpleNamespace(source_atomic_numbers=[8, 1, 1])
    error = MissingExportData("No geometry", "coords", hint="Supply positions.")
    assert export_failure(error, frames=(other,)).hint == error.hint
    graph = export_failure(MissingExportData("No bonds", "graph"), frames=(other,))
    assert "matching coordinates" in graph.hint
    assert "sidecars" not in graph.hint


def test_geometry_advice_cannot_trigger_a_lazy_lookup_or_override_complete_frames():
    class Source:
        @property
        def coords(self):
            raise AssertionError("Do not evaluate dynamic coordinates in a diagnostic")

        @staticmethod
        def missing_geometry_hint(frame):
            assert isinstance(frame, StoredFields)
            assert getattr(frame, "coords", None) is None
            return "Provide the second record."

    class Complete(Source):
        atoms = [2]
        coords = [[0, 0, 0]]

    error = MissingExportData("No geometry", "coords", hint="Supply positions.")
    assert export_failure(error, frames=(Source(),)).hint == "Provide the second record."
    assert export_failure(error, frames=(Complete(),)).hint == error.hint


def test_failed_graph_diagnostic_uses_stored_axes_without_evaluating_the_cell():
    class Cell:
        @property
        def pbc(self):
            raise AssertionError("Diagnostics must not load periodicity from a property")

    frame = SimpleNamespace(
        atoms=[2], coords=[[0, 0, 0]], cell=Cell(), topology_reconstruction_status="failed"
    )
    error = MissingExportData("No bonds", "graph", hint="Supply bonds.")
    assert export_failure(error, frames=(frame,)).hint == error.hint
    frame.pbc = (True, False, False)
    assert "periodic structure" in export_failure(error, frames=(frame,)).hint
    frame.cell = SimpleNamespace(pbc=(False, False, False))
    assert export_failure(error, frames=(frame,)).hint == error.hint


@pytest.mark.parametrize("domain", ["frame", "file"])
@pytest.mark.parametrize("target", ["xyz", "poscar", "smi"])
def test_failed_plan_watches_the_advice_not_the_full_element_table(domain, target):
    job = AutoFileParser(DATA / "xtbaux/standalone/stdout.out")
    source = job if domain == "file" else job[0]
    numbers = job[0].source_atomic_numbers
    with watch_preparations() as calls:
        checked = source.check_export(target, strict=True)
        assert "identifies 3 atoms" in checked.failure.hint
        numbers.reverse()
        assert source.format_transform(checked, return_report=True).failure == checked.failure
        assert calls.call_count == 1
        numbers.clear()
        changed = source.format_transform(checked, return_report=True)
        assert "sidecars=True" not in (changed.failure.hint or "")
        assert calls.call_count == 2
        numbers.extend((8, 1, 1))
        assert source.format_transform(checked, return_report=True).failure == checked.failure
        assert calls.call_count == 3


def test_geometry_advice_stops_after_repair_and_resumes_if_coordinates_disappear():
    log = DATA / "xtbaux/standalone/stdout.out"
    frame = AutoFileParser(log)[0]
    full = AutoFileParser(log, sidecars=True)[0]
    with watch_preparations() as calls:
        check = frame.check_export("xyz")
        frame.atoms = list(full.atoms)
        frame.coords = full.coords
        first = frame.format_transform(check)
        assert first and calls.call_count == 2
        frame.source_atomic_numbers.clear()
        assert frame.format_transform(check) == first and calls.call_count == 2
        frame.coords = np.empty((0, 3)) * atom_ureg.angstrom
        failed = frame.format_transform(check, return_report=True)
        assert not failed.ok and "sidecars=True" not in (failed.failure.hint or "")
        frame.source_atomic_numbers.extend(full.atoms)
        assert (
            "identifies 3 atoms" in frame.format_transform(check, return_report=True).failure.hint
        )
        assert calls.call_count == 4


def test_only_the_first_applicable_failure_hint_is_observed():
    frames = [
        AutoFileParser(DATA / "xtbout/6-6-1-hess.out")[0],
        AutoFileParser(DATA / "xtbaux/standalone/stdout.out")[0],
    ]
    source = File(frames=frames)
    with watch_preparations() as calls:
        check = source.check_export("xyz", frame=[1, 0, 1])
        assert "identifies 3 atoms" in check.failure.hint
        first = frames[0].source_atomic_numbers.pop()
        assert source.format_transform(check, return_report=True).failure == check.failure
        assert calls.call_count == 1
        frames[0].source_atomic_numbers.append(first)
        frames[1].source_atomic_numbers.clear()
        assert (
            "identifies 14 atoms" in source.format_transform(check, return_report=True).failure.hint
        )
        frames[1].source_atomic_numbers.extend((8, 1, 1))
        assert source.format_transform(check, return_report=True).failure == check.failure
        assert calls.call_count == 3


def test_unrelated_failure_does_not_observe_a_geometry_hint():
    frame = AutoFileParser(DATA / "xtbaux/standalone/stdout.out")[0]
    with watch_preparations() as calls:
        checked = frame.check_export("incar")
        assert not checked.ok and checked.failure.missing == ("incar",)
        frame.source_atomic_numbers.clear()
        assert frame.format_transform(checked, return_report=True).failure == checked.failure
        assert calls.call_count == 1
