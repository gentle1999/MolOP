"""Reuse individual writer operations without bypassing whole-file semantics."""

from __future__ import annotations

import gc
import importlib
import weakref
from collections import Counter
from contextlib import nullcontext
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from _helpers_export import File
from joblib.externals import cloudpickle
from rdkit import Chem

from molop import AutoFileParser, AutoMemoryParser
from molop.io import codec_registry
from molop.io.codec_exceptions import ConversionError
from molop.io.codec_registry import prepare_writer
from molop.io.codec_types import ConversionWarning, StructureLevel, WriterPlan
from molop.io.codecs._export.prepared import (
    note_array_view,
    render_immediately,
    writer_preparation,
)
from molop.io.codecs._export.records import RecordCache, prepare_record, render_records
from molop.io.codecs._shared.export_diagnostics import ExportProfile
from molop.io.codecs.writer_requirements import WriterMode
from molop.io.export_report import (
    collect_writer_diagnostics,
    declare_writer_modes,
    record_writer_mode,
    warn_on_export,
)


DATA = Path(__file__).parent / "test_files"
JOB = {"method": "HF", "basis_set": "sto-3g"}
TASKS = [
    ("xyz", True, {}),
    ("smi", True, {}),
    ("sdf", True, {}),
    ("cml", True, {}),
    ("cml", False, {}),
    ("gjf", True, JOB),
    ("orcainp", True, JOB),
    ("psi4inp", True, JOB),
    ("qcheminp", True, JOB),
    ("fakeg", True, {}),
    ("fakeg", False, {}),
    ("cp2kinp", True, {"structure_only": True}),
    ("cp2kinp", False, {"structure_only": True}),
    ("poscar", False, {}),
    ("xdatcar", True, {}),
    ("xdatcar", False, {}),
    ("incar", False, {}),
    ("kpoints", False, {}),
    ("vaspinp", False, {}),
    ("molden", True, {"structure_only": True}),
    ("molden", False, {}),
    ("wfn", False, {}),
    ("cube", False, {}),
]


class Frames(list):
    def __init__(self, items):
        super().__init__(items)
        self.reads = []

    def __getitem__(self, index):
        self.reads.append(index)
        return super().__getitem__(index)


def _sites(z=0.74):
    return SimpleNamespace(
        atoms=[1, 1],
        coords=np.array([[0, 0, 0], [0, 0, z]], dtype=float),
        charge=0,
        multiplicity=1,
        cell=np.eye(3) * 5,
        pbc=(True,) * 3,
        incar={"ENCUT": 450},
        kpoints=(1, 1, 1),
    )


def _record(target, options):
    if target in {"smi", "sdf", "cml"}:
        return SimpleNamespace(rdmol=Chem.MolFromSmiles("CO"))
    if target == "cube":
        return AutoFileParser(DATA / "pyscf/water_cube.cube")[0]
    if target in {"wfn", "molden"} and not options:
        return AutoFileParser(DATA / "pyscf/water.wfn")[0]
    return _sites()


@pytest.mark.parametrize("target,embed,options", TASKS)
def test_direct_file_writers_project_each_selected_index_once(target, embed, options):
    frames = Frames([_record(target, options), None, _record(target, options)])
    source = File(frames=frames)
    selection = dict(frame=[-1, 0, 2], embed_in_one_file=embed, **options)
    # Exercise the non-retaining path, including negative aliases of the same index.
    with (
        pytest.warns(RuntimeWarning, match="Supply a local POTCAR")
        if target == "vaspinp"
        else nullcontext()
    ):
        direct = source.format_transform(target, **selection)
    assert frames.reads == [2, 0]
    checked = source.check_export(target, **selection)
    assert checked.ok and checked.frame_indices == (2, 0, 2)
    assert direct == source.format_transform(checked, return_report=True).value


@pytest.mark.parametrize("indices", [(4, 3, 4), (1, 1), (3, 0)])
def test_render_records_replays_each_result_in_selection_order(indices):
    calls = []

    def render(index):
        calls.append(index)
        return f"record {index}"

    plans = {i: WriterPlan(lambda i=i: render(i)) for i in dict.fromkeys(indices)}
    assert list(render_records(indices, plans)) == [f"record {i}" for i in indices]
    assert calls == list(dict.fromkeys(indices))


@pytest.mark.parametrize("target,embed,options", TASKS)
def test_all_file_writers_reprepare_only_changed_absolute_indices(target, embed, options):
    frames = Frames([_record(target, options), None, _record(target, options)])
    source = File(frames=frames)
    cache = RecordCache()
    selection = dict(frame=[-1, 0, 2], embed_in_one_file=embed, **options)

    def run(changed, expected_reads):
        frames.reads.clear()
        cache.discard(changed)
        with (
            writer_preparation(),
            collect_writer_diagnostics(reporting=True) as notes,
            cache.preparing(),
        ):
            work, _ = prepare_writer(target, source, domain="file", **selection)
            assert frames.reads == expected_reads
            assert not work.in_process
            worker = cloudpickle.loads(cloudpickle.dumps(work))
            value = render_immediately(work, "file")
            assert render_immediately(worker, "file") == value
            assert frames.reads == expected_reads
            return value, notes.modes, notes.warnings, notes.unreported

    first = run(None, [2, 0])
    assert run({0}, [0]) == first
    assert run(set(), []) == first
    assert run(None, [2, 0]) == first


def test_reuse_replays_diagnostics_and_worker_requirements(tmp_path):
    modes = WriterMode("one", ()), WriterMode("two", ())
    cache = RecordCache()
    builds = Counter()
    renders = Counter()
    array = np.memmap(tmp_path / "map", dtype=np.float64, mode="w+", shape=(4,))

    def build(index):
        builds[index] += 1
        if index == 1:
            note_array_view(array[::-1])
        mode = modes[index]
        record_writer_mode(mode)
        warn_on_export(ConversionWarning("pre", "preflight"), only_unreported=True)

        def render():
            renders[index] += 1
            warn_on_export(ConversionWarning("post", "output"), only_unreported=True)
            return str(index)

        return WriterPlan(render)

    for changed in (None, {0}, set()):
        with writer_preparation() as inputs, collect_writer_diagnostics(reporting=True) as notes:
            declare_writer_modes(modes)
            cache.discard(changed)
            with cache.preparing():
                plans = [prepare_record(i, build) for i in [0, 1, 0]]
            assert inputs.in_process and notes.modes == list(modes)
            assert [p.render() for p in plans] == ["0", "1", "0"]
            assert [w.code for w in notes.warnings] == ["pre", "post"]
            assert notes.unreported == notes.warnings
    assert builds == renders == {0: 2, 1: 1}


def test_profile_merges_independent_frame_findings_and_releases_frames():
    cache = RecordCache()
    hits = Counter()

    def inspect(result, view):
        hits[view.name] += 1
        result.omitted.add(view.name)
        result.placeholders.add("count")
        result.note("same", view.name, (view.name,))

    profile = ExportProfile((inspect,))
    a, b = File(name="a"), File(name="b")
    ref = weakref.ref(a)
    notes = cache.warnings(profile, [3, 1, 3], [a, b, a], {}, ())
    assert hits == {"a": 1, "b": 1}
    assert [note.fields for note in notes] == [("a",), ("a", "b"), ("count",)]
    del a
    gc.collect()
    assert ref() is None
    cache.discard({1})
    notes = cache.warnings(profile, [3, 1], [None, File(name="c")], {}, ())
    assert notes[1].fields == ("a", "c")
    assert hits == {"a": 1, "b": 1, "c": 1}


def test_recovered_file_reuses_unchanged_record_after_invalid_first_edit(monkeypatch):
    module = importlib.import_module("molop.io.logic.coords.frame_models.XYZFileFrame")
    plan, render = module._xyz_plan, module.render_xyz_frame
    calls = Counter()

    def build(*args, **kwargs):
        calls["build"] += 1
        return plan(*args, **kwargs)

    def emit(*args, **kwargs):
        calls["emit"] += 1
        return render(*args, **kwargs)

    monkeypatch.setattr(module, "_xyz_plan", build)
    monkeypatch.setattr(module, "render_xyz_frame", emit)
    job = File(frames=[_sites(), _sites(), _sites()])
    checked = job.check_export("xyz", frame=[2, 0, 1, 2], strict=True)
    assert checked.ok
    prior = job.format_transform(checked)
    assert calls == {"build": 3, "emit": 3}
    job.frames[2].coords[1, 2] = np.inf
    job.frames[1].coords[1, 2] = 1.25
    assert not job.format_transform(checked, return_report=True).ok
    job.frames[2].coords[1, 2] = 1.75
    before = calls.copy()
    updated = job.format_transform(checked)
    assert calls - before == {"build": 2, "emit": 2}
    assert updated != prior and updated.count("1.75000") == 2 and "1.25000" in updated


def test_psi4_reuses_geometry_but_updates_later_activation(monkeypatch):
    from molop.io.logic.psi4.input import renderer

    source = AutoMemoryParser(
        "molecule h2 {\n0 1\nH 0 0 0\nH 0 0 1.05\n}\n"
        "set basis sto-3g\noptimize('hf')\nset basis cc-pvdz\nenergy('mp2')\n"
    )
    prepare = renderer.prepare_geometry
    calls = Counter()

    def checked_geometry(*args, **kwargs):
        plan = prepare(*args, **kwargs)
        calls["prepare"] += 1

        def render():
            calls["render"] += 1
            return plan.render()

        return WriterPlan(render)

    monkeypatch.setattr(renderer, "prepare_geometry", checked_geometry)
    checked = source.check_export("psi4inp", frame="all")
    assert "activate(h2)" in source.format_transform(checked)
    source[0].coords.m[1, 2] = 1.25
    edited = source.format_transform(checked)
    assert edited.count("molecule h2") == 2 and "activate(" not in edited
    assert calls == {"prepare": 3, "render": 3}


def test_xdatcar_rechecks_order_and_segment_boundaries():
    source = File(frames=[_sites(), _sites(), _sites()])
    checked = source.check_export("xdatcar", frame="all")
    initial = source.format_transform(checked)
    source.frames[1].atoms[0] = 2
    report = source.format_transform(checked, return_report=True)
    assert report.failure and "same order" in report.failure.message
    source.frames[1].atoms[0] = 1
    source.frames[1].cell[0, 0] = 6
    updated = source.format_transform(checked)
    assert updated != initial
    assert updated == source.format_transform("xdatcar", frame="all")


def test_cp2k_rechecks_shared_sections():
    source = File(frames=[_sites(), _sites()])
    checked = source.check_export("cp2kinp", frame="all", structure_only=True)
    initial = source.format_transform(checked)
    source.frames[0].project_name = "updated"
    failed = source.format_transform(checked, return_report=True)
    assert failed.failure and "shared sections" in failed.failure.message
    source.frames[1].project_name = "updated"
    updated = source.format_transform(checked)
    assert updated != initial and updated.count("&FORCE_EVAL") == 2


def test_changed_writer_candidate_cannot_receive_the_previous_candidates_records(monkeypatch):
    registry = codec_registry.Registry(autoload_defaults=False)
    monkeypatch.setattr(codec_registry, "default_registry", registry)
    cache = RecordCache()
    calls = Counter()
    skip = True

    class Plugin:
        format_id = "candidate"
        priority = 10

        def __init__(self, level):
            self.required_level = level

        def prepare(self, value, **kwargs):
            label = self.required_level.name

            def build(_index):
                calls[label] += 1
                return WriterPlan(lambda: label)

            planned = prepare_record(0, build)
            if skip and self.required_level is StructureLevel.GRAPH:
                raise ConversionError("Fallback after preparing the first record")
            return planned

    for level in (StructureLevel.GRAPH, StructureLevel.COORDS):
        registry.register_writer_factory(
            lambda level=level: Plugin(level),
            format_id="candidate",
            required_level=level,
            domain="file",
            default_graph_policy="prefer",
            priority=10,
        )

    def run():
        with collect_writer_diagnostics(reporting=True), cache.preparing():
            work, _ = prepare_writer("candidate", object(), domain="file")
        return work.render()

    assert run() == "COORDS"
    skip = False
    assert run() == run() == "GRAPH"
    assert calls == {"COORDS": 1, "GRAPH": 2}


def test_nested_conversion_does_not_replace_outer_records():
    outer = File(frames=Frames([_sites(), _sites()]))
    inner = File(frames=[_sites(5.5), _sites(6.6)])
    cache = RecordCache()
    with collect_writer_diagnostics(reporting=True), cache.preparing():
        first, _ = prepare_writer("xyz", outer, domain="file", frame="all")
        inner_text = inner.format_transform("xyz", frame="all")
        outer.frames.reads.clear()
        second, _ = prepare_writer("xyz", outer, domain="file", frame="all")
        assert not outer.frames.reads
    assert first.render() == second.render() != inner_text


@pytest.mark.parametrize("target,options", [("xyz", {}), ("fakeg", {}), ("psi4inp", JOB)])
def test_checked_file_does_not_own_the_source_or_linked_frames(target, options):
    source = AutoMemoryParser("2\nfirst\nH 0 0 0\nH 0 0 0.7\n2\nsecond\nH 0 0 0\nH 0 0 0.8\n")
    refs = [weakref.ref(source), weakref.ref(source[0]), weakref.ref(source[1])]
    checked = source.check_export(target, frame="all", **options)
    assert checked.ok
    del source
    gc.collect()
    assert all(ref() is None for ref in refs)


def test_fakeg_updates_link1_headers_without_rebuilding_unchanged_components(monkeypatch):
    from molop.io.logic.gaussian.log.frame_models.G16LogFileFrame import G16LogFileFrameMixin

    source = File(frames=[_sites(0.78), _sites(0.81)])
    calls = Counter()
    render = G16LogFileFrameMixin.render_fakeg

    def body(self, **kwargs):
        calls["body"] += 1
        return render(self, **kwargs)

    monkeypatch.setattr(G16LogFileFrameMixin, "render_fakeg", body)
    checked = source.check_export("fakeg", frame="all")
    initial = source.format_transform(checked)
    source.frames[1].title_card = "Second state"
    edited = source.format_transform(checked)
    assert calls["body"] == 3
    assert "Second state" in edited and edited != initial
    assert edited == source.format_transform("fakeg", frame="all")


@pytest.mark.parametrize("domain", ["frame", "file"])
@pytest.mark.parametrize("target", ["sdf", "cml"])
def test_graph_record_refreshes_selected_nmr_dependencies(target, domain):
    def frame():
        return AutoFileParser(DATA / "g16log/test_nmr.log", only_last_frame=True)[0]

    selected = frame()
    source = selected if domain == "frame" else File(frames=[frame(), selected])
    options = {"embed_nmr": True} if target == "sdf" else {}
    if domain == "file":
        options["frame"] = "all"
    checked = source.check_export(target, **options)
    initial = source.format_transform(checked, return_report=True)
    assert initial.ok
    shielding = selected.nmr.shielding_tensors[0]
    original = shielding.atom_symbol
    shielding.atom_symbol = "Ne"
    invalid = source.format_transform(checked, return_report=True)
    assert invalid.failure and "NMR shielding atom symbol" in invalid.failure.message
    shielding.atom_symbol = original
    assert source.format_transform(checked, return_report=True) == initial
