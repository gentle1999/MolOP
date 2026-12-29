"""Dependency signatures for native and third-party export inputs."""

from __future__ import annotations

import gc
import weakref
from collections import OrderedDict, UserDict
from dataclasses import dataclass, replace
from functools import cached_property
from pathlib import Path
from types import MappingProxyType, SimpleNamespace

import numpy as np
import pytest
from _helpers_export import Frame as _Frame
from _helpers_export import watch_preparations
from rdkit import Chem

from molop import AutoFileParser, AutoMemoryParser
from molop.io import codec_registry
from molop.io.base_models._export_tracking import revision_of
from molop.io.base_models._format_transform import FrameFormatTransformMixin
from molop.io.base_models.Molecule import Molecule
from molop.io.codec_registry import Registry
from molop.io.codecs._export import revision as revisions
from molop.io.codecs._export.refresh import ExportDependencies
from molop.io.codecs._export.revision import frame_revision, options_revision
from molop.io.codecs._shared.export_diagnostics import StoredFields
from molop.io.codecs.catalog import load_builtin_codecs
from molop.io.codecs.writer_requirements import (
    ATOMS,
    COORDS,
    GRAPH,
    STATE,
    VIBRATIONS,
    WriterField,
    WriterMode,
)
from molop.unit import atom_ureg


_GEOMETRY = (WriterMode("geometry", (ATOMS, COORDS), (STATE,)),)
_DATA = Path(__file__).parent / "test_files"


def _signature(frame, *, modes=_GEOMETRY, strict=False):
    return frame_revision(frame, modes, strict=strict)


def test_every_builtin_mode_tracks_all_alternatives_and_optional_fields():
    registry = Registry(autoload_defaults=False)
    load_builtin_codecs(registry)
    for target in registry.get_supported_writer_formats():
        modes = registry.get_writer_requirements(target)
        paths = {
            path
            for mode in modes
            for field in (*mode.required, *mode.optional)
            for group in (field.attributes, *field.alternatives)
            for path in group
        }
        for path in sorted(paths):
            data = np.zeros(1000)
            frame: object = data
            for key in reversed(path.split(".")):
                frame = SimpleNamespace(**{key: frame})
            before = _signature(frame, modes=modes, strict=True)
            data[-1] = 1
            assert before != _signature(frame, modes=modes, strict=True), (target, path)


def test_strict_follows_arrays_used_by_projected_native_geometry():
    frame = AutoFileParser(_DATA / "qcheminp/umbrella.inp")[0]
    checked = frame.check_export("qcheminp", strict=True)
    original = frame.format_transform(checked)
    np.asarray(frame.product_coords.m)[-1, 1] += 0.1
    assert frame.format_transform(checked) == frame.format_transform("qcheminp") != original


def test_secondary_native_coordinates_follow_edits_to_variables():
    frame = AutoMemoryParser(
        "$molecule\n0 1\nH\nH 1 r\nr = 0.74\n$end\n"
        "$rem\njobtype sp\nmethod hf\nbasis sto-3g\n$end\n",
        parser_detection="qcheminp",
    )[0]
    checked = frame.check_export("qcheminp")
    original = frame.format_transform(checked)
    frame.input_geometry.variables["r"] = 0.8
    assert frame.format_transform(checked) == frame.format_transform("qcheminp") != original


def test_strict_follows_projected_orientation_transform():
    matrix = np.eye(4)
    source = _Frame(
        atoms=[1, 1],
        coords=np.array([[0, 0, 0], [0, 0, 0.74]]),
        charge=0,
        multiplicity=1,
        standard_orientation_transformation_matrix=matrix,
    )
    checked = source.check_export("fakeg", strict=True)
    original = source.format_transform(checked)
    matrix[0, 3] = 1.0
    assert source.format_transform(checked) == source.format_transform("fakeg") != original


@pytest.mark.parametrize("strict", [False, True])
def test_editing_unrelated_results_does_not_invalidate_a_geometry_writer(strict):
    frame = AutoFileParser(_DATA / "g16fchk/water_raman_hf_sto3g.fchk")[0]
    checked = frame.check_export("xyz", strict=strict)
    before = _signature(frame, strict=strict)
    with watch_preparations() as calls:
        frame.method = "B3LYP"
        frame.forces = frame.forces.copy()
        frame.wavefunction = frame.wavefunction.model_copy()
        original = frame.format_transform(checked, return_report=True)
        assert original.ok and any("forces" in warning.fields for warning in original.warnings)
        frame.forces.m[0, 0] += 1
        frame.wavefunction.coefficients[0, 0] += 1
        assert _signature(frame, strict=strict) == before
        assert frame.format_transform(checked, return_report=True) == original
        assert not calls.called

        frame.forces = None
        changed = frame.format_transform(checked, return_report=True)
        assert changed.value == original.value and changed.warnings != original.warnings
        assert not any("forces" in warning.fields for warning in changed.warnings)
        assert calls.call_count == 1
        frame.coords.m[0, 0] += 1
        assert frame.format_transform(checked) != original.value
        assert calls.call_count == 2


def test_partial_and_aliased_overrides_share_the_missing_field_rules():
    state = STATE.accepting("charge", "multiplicity")
    mode = WriterMode("example", (state,), aliases=(("spin", "multiplicity"),))
    source = StoredFields(_Frame())
    for options, expected in (
        ({}, ("charge", "multiplicity")),
        ({"charge": 0}, ("multiplicity",)),
        ({"spin": 1}, ("charge",)),
        ({"charge": 0, "spin": 1}, ()),
        ({"spin": None}, ("charge", "multiplicity")),
    ):
        assert mode.missing_fields({}, options) == expected
        assert mode.dependency_paths(source, options) == frozenset(expected)


@pytest.mark.parametrize("mapping", [dict, UserDict, MappingProxyType])
def test_projected_nested_data_observes_missing_fields_and_ignores_siblings(mapping):
    mode = WriterMode(
        "record",
        (WriterField("settings", ("settings.rows.value",)),),
        dependencies=lambda source, options, paths: "settings.rows.value",
    )
    row = {"other": 123}
    frame = _Frame(settings=mapping({"rows": [mapping(row)]}))

    def revision():
        return frame_revision(frame, (mode,), strict=True, options={})

    initial = revision()
    frame.settings = mapping({"rows": [mapping({"other": 456})]})
    assert revision() == initial
    frame.settings = mapping({"rows": [mapping({"value": 0})]})
    assert revision() != initial


@pytest.mark.parametrize("mapping", [dict, OrderedDict, UserDict, MappingProxyType])
@pytest.mark.parametrize("strict", [False, True])
def test_mapping_projection_preserves_order_and_ignores_unselected_columns(
    monkeypatch, mapping, strict
):
    mode = WriterMode("table", (WriterField("data", ("rows.*.values",)),))
    values = np.ones(3)
    unused = np.zeros(100_000)
    first = SimpleNamespace(values=values, metadata=unused)
    last = {"values": 5, "other": unused}
    table = OrderedDict([("key.with.dots", first), ("0", last)])
    source = _Frame(rows=mapping(table))
    raw = table if mapping is MappingProxyType else source.rows
    chunks = revisions.iter_array_chunks

    def inspect(data):
        assert not np.shares_memory(data, unused)
        yield from chunks(data)

    monkeypatch.setattr(revisions, "iter_array_chunks", inspect)

    def capture():
        return frame_revision(source, (mode,), strict=strict, options={})

    initial = capture()
    first.metadata = "irrelevant"
    del last["other"]
    assert capture() == initial
    if isinstance(raw, OrderedDict):
        raw.move_to_end("key.with.dots")
    else:
        raw["key.with.dots"] = raw.pop("key.with.dots")
    moved = capture()
    assert moved != initial
    values[0] = 2
    edited = capture()
    assert edited != moved
    raw["*"] = raw.pop("key.with.dots")
    renamed = capture()
    assert renamed != edited
    del last["values"]
    assert capture() != renamed


def test_legacy_diagnostic_cannot_disable_a_declared_class_attribute(monkeypatch):
    class Frame(FrameFormatTransformMixin):
        atoms = [2]
        coords = [[0.0, 0.0, 0.0]]

    def legacy_loss(analysis, frame):
        if getattr(frame, "custom_label", None):
            analysis.omitted.add("custom_label")

    registry = codec_registry.default_registry
    monkeypatch.setattr(registry, "export_metadata", (*registry.export_metadata, legacy_loss))
    frame = Frame()
    check = frame.check_export("xyz", strict=True)
    initial = frame.format_transform(check, return_report=True)
    frame.coords[0][0] = 1
    assert frame.format_transform(check) != initial.value
    frame.custom_label = "extra"
    changed = frame.format_transform(check, return_report=True)
    assert any("custom_label" in warning.fields for warning in changed.warnings)


def test_default_uses_native_revisions_and_strict_catches_untracked_aliases(monkeypatch):
    source = Molecule(atoms=[1, 1], coords=np.zeros((2, 3)) * atom_ureg.angstrom)
    assert revision_of(source.coords) is not None and revision_of(source.atoms) is not None
    with monkeypatch.context() as patch:
        patch.setattr(revisions, "iter_array_chunks", lambda a: pytest.fail("content read"))
        before = _signature(source)
        source.atoms.reverse()
        assert _signature(source) != before
        first = _signature(source)
        source.coords.m[:, 0][1] = 0.74
        assert _signature(source) != first
        versioned = _signature(source)
    checked = _signature(source, strict=True)
    np.asarray(source.coords.m)[1, 0] = 0.84
    assert _signature(source) == versioned
    assert _signature(source, strict=True) != checked


@pytest.mark.parametrize("strict", [False, True])
def test_units_replacement_layout_and_appearance_are_visible(strict):
    positions = np.zeros((50, 3))
    source = SimpleNamespace(atoms=[1] * 50, coords=atom_ureg.Quantity(positions, "bohr"))

    def check():
        return _signature(source, strict=strict)

    initial = check()
    assert initial == check()
    source.coords.ito("angstrom")
    assert check() != initial
    converted = check()
    source.coords = source.coords.copy()
    assert check() != converted
    # Same allocation, shape, type and strides at first, then layout only.
    replaced = check()
    source.coords.m.shape = (3, 50)
    assert check() != replaced
    reshaped = check()
    source.coords.m.dtype = np.int64
    assert check() != reshaped
    changed = check()
    source.multiplicity = None
    assert check() != changed
    del source.multiplicity
    assert check() == changed


@pytest.mark.parametrize("layout", ["c", "f", "reverse", "stride", "transpose", "broadcast"])
def test_strict_checks_the_last_value_in_bounded_blocks(monkeypatch, layout):
    raw = np.zeros((800, 1200), dtype=np.float64, order="F" if layout == "f" else "C")
    data = {
        "c": raw,
        "f": raw,
        "reverse": raw[::-1, ::-1],
        "stride": raw[::2, ::3],
        "transpose": raw.T,
        "broadcast": np.broadcast_to(raw[:, :1], raw.shape),
    }[layout]
    frame = SimpleNamespace(coords=data)
    as_contiguous = np.ascontiguousarray
    sizes = []

    def bounded(array, *args, **kwargs):
        assert array.ndim == 1 and array.size <= 65536
        sizes.append(array.size)
        return as_contiguous(array, *args, **kwargs)

    monkeypatch.setattr(np, "ascontiguousarray", bounded)
    default = _signature(frame)
    assert not sizes
    before = _signature(frame, strict=True)
    assert sum(sizes) == data.size
    if layout == "broadcast":
        raw[-1, 0] = 1
    else:
        data[-1, -1] = 1
    assert _signature(frame) == default
    assert _signature(frame, strict=True) != before


def test_strict_only_reads_content_from_declared_alternatives_and_optional_paths(monkeypatch):
    nested = WriterField("result", ("data.axes",), alternatives=(("data.values",),))
    modes = (*_GEOMETRY, WriterMode("other", (), (nested, VIBRATIONS)))
    ignored = np.zeros(100_000)
    grid = np.zeros(100_000)
    displacement = np.zeros((10_000, 3))
    source = SimpleNamespace(
        unrelated=ignored,
        data=SimpleNamespace(values=grid, scratch=ignored),
        vibrations={"vibration_modes": [displacement * atom_ureg.angstrom]},
    )
    original = revisions.iter_array_chunks

    def verify(array):
        assert not np.shares_memory(array, ignored)
        yield from original(array)

    monkeypatch.setattr(revisions, "iter_array_chunks", verify)

    def check():
        return _signature(source, modes=modes, strict=True)

    initial = check()
    ignored[0] += 1
    assert check() == initial
    grid[-1] = 3.5
    assert check() != initial
    edited = check()
    source.vibrations["vibration_modes"][0].m[-1, -1] = 1
    assert check() != edited
    modified = check()
    source.data.axes = [1, 2]
    assert check() != modified


def test_graph_inference_includes_periodic_contact_inputs():
    modes = (WriterMode("finite", (GRAPH,)),)
    frame = SimpleNamespace(periodic_bonds=[{"image_shift": [0, 0, 0]}])
    previous = _signature(frame, modes=modes)
    frame.periodic_bonds[0]["image_shift"][2] = 1
    assert _signature(frame, modes=modes) != previous


@pytest.mark.parametrize("edit", ["element", "charge", "bond", "position", "property"])
def test_strict_recognizes_in_place_rdkit_graph_edits(edit):
    graph = Chem.MolFromSmiles("CC")
    graph.AddConformer(Chem.Conformer(2))
    graph.GetConformer().SetAtomPosition(1, (1.54, 0, 0))
    source = _Frame(rdmol=graph)
    checked = source.check_export("sdf", strict=True)
    original = source.format_transform(checked)
    assert source.format_transform(checked) == original
    if edit == "element":
        graph.GetAtomWithIdx(1).SetAtomicNum(8)
    elif edit == "charge":
        graph.GetAtomWithIdx(1).SetFormalCharge(1)
    elif edit == "bond":
        graph.GetBondWithIdx(0).SetBondType(Chem.BondType.DOUBLE)
    elif edit == "position":
        graph.GetConformer().SetAtomPosition(1, (1.5, 0.2, 0.1))
    else:
        graph.SetProp("annotated", "new")
    updated = source.format_transform(checked)
    assert updated == source.format_transform("sdf") != original
    assert source.format_transform(checked) == updated


@pytest.mark.parametrize("target", ["sdf", "cml"])
@pytest.mark.parametrize("edit", ["stereo", "substance"])
def test_strict_recognizes_in_place_rdkit_group_edits(target, edit):
    graph = Chem.RWMol(Chem.MolFromSmiles("C[C@H](N)C[C@@H](O)C |o1:1,4|"))
    source = _Frame(rdmol=graph)
    checked = source.check_export(target, strict=True)
    original = source.format_transform(checked)
    if edit == "stereo":
        graph.SetStereoGroups([])
    else:
        Chem.CreateMolDataSubstanceGroup(graph, "code", "ABC").AddAtomWithIdx(0)
    updated = source.format_transform(checked)
    assert updated == source.format_transform(target) != original
    assert source.format_transform(checked) == updated


def test_strict_checks_rdkit_records_without_calculating_or_serializing(monkeypatch):
    graph = Chem.MolFromSmiles("CC")
    graph.AddConformer(Chem.Conformer(2))
    frame = _Frame(rdmol=graph)
    modes = (WriterMode("graph", (GRAPH,)),)
    initial = graph.ToBinary(Chem.PropertyPickleOptions.AllProps)

    def forbidden(*args, **kwargs):
        pytest.fail("The revision check copied or recalculated the graph")

    with monkeypatch.context() as patch:
        patch.setattr(Chem.Mol, "ToBinary", forbidden)
        patch.setattr(Chem.Mol, "UpdatePropertyCache", forbidden)
        patch.setattr(Chem.Conformer, "GetPositions", forbidden)
        before = _signature(frame, modes=modes, strict=True)
        assert before == _signature(frame, modes=modes, strict=True)
        patch.setattr(Chem.Mol, "GetAtoms", forbidden)
        patch.setattr(Chem.Mol, "GetBonds", forbidden)
        _signature(frame, modes=modes)
    assert graph.ToBinary(Chem.PropertyPickleOptions.AllProps) == initial


def test_strict_reads_current_openbabel_records_without_perceiving_chemistry():
    from openbabel import pybel

    molecule = pybel.readstring("smi", "CC")
    graph = molecule.OBMol
    modes = (WriterMode("graph", (GRAPH,)),)
    source = _Frame(omol=molecule)
    flags = graph.GetFlags()

    def check():
        return _signature(source, modes=modes, strict=True)

    original = check()
    assert check() == original and graph.GetFlags() == flags
    graph.GetAtom(2).SetAtomicNum(8)
    element = check()
    assert element != original
    graph.GetAtom(2).SetFormalCharge(-1)
    charge = check()
    assert charge != element
    graph.GetAtom(2).SetVector(1.3, 0.0, 0.0)
    position = check()
    assert position != charge
    graph.GetBond(0).SetBondOrder(2)
    assert check() != position


@pytest.mark.parametrize("strict", [False, True])
def test_skip_descriptors_dynamic_getters_and_private_or_memoized_state(strict):
    class Lazy:
        atoms = [1, 1]
        _private = [1]
        _cache: np.ndarray

        def __getattr__(self, name):
            pytest.fail(f"Unexpected dynamic lookup {name}")

        @property
        def coords(self):
            pytest.fail("loaded positions")

        @property
        def revision(self):
            pytest.fail("calculated a revision")

        @cached_property
        def extra(self):
            return 1

    source = Lazy()
    before = _signature(source, strict=strict)
    assert source.extra == 1
    source._private.append(1)
    source._cache = np.zeros(500_000)
    assert _signature(source, strict=strict) == before
    source.atoms[0] = 8
    assert _signature(source, strict=strict) != before


def test_reads_instance_fields_even_when_a_property_masks_the_coordinate_attribute(monkeypatch):
    source = Molecule(atoms=[1], coords=np.zeros((1, 3)) * atom_ureg.angstrom)
    before = _signature(source, strict=True)
    monkeypatch.setattr(
        Molecule,
        "coords",
        property(lambda self: pytest.fail("dynamic coordinate getter called")),
        raising=False,
    )
    assert _signature(source, strict=True) == before
    np.asarray(vars(source)["coords"].m)[0, 0] = 1
    assert _signature(source, strict=True) != before


@pytest.mark.parametrize("revision", ["revision", "__molop_revision__"])
def test_external_revision_applies_to_slot_providers(revision):
    class Provider:
        __slots__ = (revision, "_data")
        _data: np.ndarray

        @property
        def coords(self):
            pytest.fail("dynamic coordinates were requested")

    source = Provider()
    source._data = np.array([0])
    setattr(source, revision, 0)
    initial = _signature(source)
    source._data[0] = 1
    assert _signature(source) == initial
    setattr(source, revision, 1)
    assert _signature(source) != initial


def test_options_and_undeclared_writers_follow_shared_nested_data_and_cycles():
    @dataclass(slots=True)
    class Row:
        values: list[float]

    row = Row([np.nan, 0.0])
    inner: dict[str, object] = {"records": [(row,)]}
    options = {"data": MappingProxyType(inner)}
    inner["loop"] = inner
    source = SimpleNamespace(payload=inner)
    frame_before = _signature(source, modes=())
    before = options_revision(options, strict=False)
    assert options_revision(dict(options), strict=False) == before
    row.values[-1] = -0.0
    assert options_revision(options, strict=False) != before
    assert _signature(source, modes=()) != frame_before


def test_mutable_option_buffers_and_small_arrays_are_checked_in_place():
    source = {"buffer": bytearray(b"abc"), "values": np.ones((3, 3))}
    initial = options_revision(source, strict=False)
    source["buffer"][0] = 33
    assert options_revision(source, strict=False) != initial
    changed = options_revision(source, strict=False)
    source["values"][2, 2] = 3
    assert options_revision(source, strict=False) != changed


@pytest.mark.parametrize("strict", [False, True])
def test_memoryviews_do_not_track_the_identity_of_temporary_numpy_wrappers(strict):
    data = bytearray(b"abc" * 25_000)
    options = {"data": memoryview(data)[::-2]}
    original = options_revision(options, strict=strict)
    assert options_revision(dict(options), strict=strict) == original
    data[-1] = 1
    assert (options_revision(options, strict=strict) != original) is strict


@pytest.mark.parametrize("kind", ["text", "bytes"])
def test_long_immutable_options_are_stable_and_detect_replacement(kind):
    long_value = "带单位 Å " * 100_000 if kind == "text" else b"\x00\x01" * 500_000
    original = options_revision({"header": long_value}, strict=False)
    assert options_revision({"header": long_value}, strict=False) == original
    assert options_revision({"header": long_value[:-1]}, strict=False) != original


def test_strict_options_cover_mask_and_object_contents_in_strided_records():
    masked = np.ma.masked_array(np.zeros(80_000), mask=False)
    objects = np.zeros(10, dtype=[("id", ">i4"), ("entry", object)])
    objects[0]["entry"] = {"nested": [1, 2]}
    options = {"mask": masked, "table": objects[8::-2]}
    original = options_revision(options, strict=True)
    assert options_revision(options, strict=True) == original
    masked.mask[-1] = True
    assert options_revision(options, strict=True) != original
    changed = options_revision(options, strict=True)
    objects[0]["entry"]["nested"].append(3)
    assert options_revision(options, strict=True) != changed


def test_signatures_do_not_retain_their_inputs():
    class Frame:
        coords: np.ndarray

    source = Frame()
    source.coords = np.arange(10_000, dtype=np.int32)
    refs = weakref.ref(source), weakref.ref(source.coords)
    signed = _signature(source, strict=True), options_revision({"frame": source}, strict=True)
    del source
    gc.collect()
    assert all(ref() is None for ref in refs)
    # Model a subsequent allocation recycling all of the recorded addresses.
    new = Frame()
    new.coords = np.arange(10_000, dtype=np.int32)
    current = _signature(new, strict=True)
    assert replace(current, _digest=signed[0]._digest) != signed[0]


@pytest.mark.parametrize("strict", [False, True])
def test_positional_column_selection_tracks_all_rows_and_explicit_exceptions(strict):
    mode = WriterMode("table", (WriterField("data", ("rows.*.0", "rows.1")),))
    frame = _Frame(rows=[("A", "note"), ("UNIT", "angstrom"), ("B", "note")])

    def capture():
        return frame_revision(frame, (mode,), strict=strict, options={})

    initial = capture()
    frame.rows[0] = ("A", "edited")
    frame.rows[2] = ("B",)
    assert capture() == initial
    frame.rows[1] = ("UNIT", "bohr")
    edited = capture()
    assert edited != initial
    frame.rows[2] = ("C",)
    assert capture() != edited
    frame.rows.pop()
    assert capture() != edited


def test_all_candidate_modes_must_agree_on_skipping_part_of_a_shared_option():
    calls = []
    options = {"table": {"data": 1, "metadata": "hidden"}, "label": "sample"}

    def table(options):
        calls.append(options)
        return ("table.data",)

    primary = WriterMode("primary", (), option_dependencies=table)
    alias = replace(primary, name="alias")
    fallback = WriterMode("fallback", (), option_dependencies=lambda options: "label")
    deps = ExportDependencies(modes=(primary, alias, fallback))
    assert deps.option_paths(options) == {"table.data", "label"}
    assert calls == [options]

    deps.modes += (WriterMode("legacy", ()),)
    assert deps.option_paths(options) is None
    deps.modes = (WriterMode("broken", (), option_dependencies=lambda options: options["bad"]),)
    assert deps.option_paths(options) is None
