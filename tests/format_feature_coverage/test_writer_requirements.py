"""The reference table describes the data a mode needs and the arguments it accepts."""

import ast
import re
from dataclasses import replace
from types import SimpleNamespace

import pytest

from molop import AutoMemoryParser, FileBundle
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_registry import (
    get_writer_option_specs,
    get_writer_requirements,
    write,
    write_frame,
)

from .conversion_matrix import PROFILES, _File, _Frame, profile_frame
from .support_matrix import BUILTIN_WRITER_FORMATS
from .writer_requirements import LABELS, REQUIREMENTS, arguments, writer_matrix


MATRIX = writer_matrix()
MODES = list(MATRIX["modes"].values())


def test_download_matches_the_writer_declarations():
    assert REQUIREMENTS.read_text(encoding="utf-8") == MATRIX["csv"], (
        "Run uv run python tests/format_feature_coverage/writer_requirements.py"
    )


@pytest.mark.parametrize("lang", ["zh", "en"])
def test_localized_writer_notes_have_one_generated_cell_per_target(lang):
    doc = REQUIREMENTS.parents[1] / lang / "reference/conversion_matrix.md"
    anchors = re.findall(r"#to-(\w+) \} \| <!-- writer:(\w+) -->", doc.read_text(encoding="utf-8"))
    assert sorted(anchors) == sorted((key, key) for key in BUILTIN_WRITER_FORMATS)


def test_declarations_reject_ambiguous_fields_and_options():
    from molop.io.codecs.writer_requirements import ATOMS, CELL, WriterMode

    with pytest.raises(ValueError, match="Invalid alternative"):
        CELL.accepting()
    with pytest.raises(ValueError, match="Duplicate field"):
        WriterMode("ambiguous", (ATOMS,), (ATOMS,))
    with pytest.raises(ValueError, match="Conflicting arguments"):
        WriterMode("ambiguous", (ATOMS,), required_args=("label",), extra_args=("label",))
    with pytest.raises(ValueError, match="Duplicate argument alias"):
        WriterMode("aliases", (), extra_args=("a", "b"), aliases=(("old", "a"), ("old", "b")))
    with pytest.raises(ValueError, match="Invalid writer alias"):
        WriterMode("aliases", (), aliases=(("old", "unknown"),))
    mode = WriterMode("aliases", (), required_args=("label",), aliases=(("old", "label"),))
    assert mode.missing_args({"old": False}) == ()
    assert mode.missing_args({"old": None}) == ("label",)


def test_writer_matrix_covers_all_public_format_arguments():
    stubs = REQUIREMENTS.parents[2] / "src/molop/io/base_models/_format_transform.pyi"
    tree = ast.parse(stubs.read_text(encoding="utf-8"))
    overloads = {}
    for node in ast.walk(tree):
        if not isinstance(node, ast.FunctionDef) or node.name != "format_transform":
            continue
        fmt = node.args.args[1].annotation
        if isinstance(fmt, ast.Subscript):
            key = ast.literal_eval(fmt.slice)
            overloads[key] = {arg.arg for arg in node.args.kwonlyargs} - {
                "return_report",
                "frame",
                "embed_in_one_file",
                "graph_policy",
                "file_path",
                "write_to_disk",
            }
    assert set(overloads) == {r["target"] for r in MODES} == BUILTIN_WRITER_FORMATS
    assert len({(r["target"], r["mode"]) for r in MODES}) == len(MODES)
    assert all(any(row[key] for row in MODES) for key in LABELS)
    declared = {target: set() for target in overloads}
    for row in MODES:
        assert row["label_zh"] and row["label_en"] and row["profile"] in PROFILES
        mandatory = set(row["required_args"].split())
        optional = set(row["optional_args"].split())
        assert not (mandatory & optional)
        assert mandatory <= arguments(row).keys() <= mandatory | optional
        declared[row["target"]].update(mandatory | optional)
        target = row["target"]
        mode = next(m for m in get_writer_requirements(target) if m.name == row["mode"])
        assert mandatory == set(mode.required_args)
        assert optional == set(mode.optional_args)
        for field in (*mode.required, *mode.optional):
            level = "required" if field in mode.required else "optional"
            assert row[field.name] == level + ("+" if field.arguments else "")
            assert set(field.arguments) <= mandatory | optional
            assert row["sources"][field.name] or field.arguments
    assert declared == overloads
    for target, names in declared.items():
        assert {spec.name for spec in get_writer_option_specs(target)} == names | {"graph_policy"}


@pytest.mark.parametrize("row", MODES, ids=lambda r: f"{r['target']}-{r['mode']}")
def test_documented_writer_mode_works_with_just_the_listed_attributes(row):
    target = row["target"]
    options = arguments(row)
    frame = profile_frame(row["profile"])
    mode = next(m for m in get_writer_requirements(target) if m.name == row["mode"])
    data = dict(vars(frame))
    for name in ("wavefunction", "vibrations", "cell"):
        record = data.get(name)
        if hasattr(record, "__dict__"):
            data.update({f"{name}.{k}": v for k, v in vars(record).items()})
    assert not mode.missing_fields(data, options)
    assert not mode.missing_args(options)
    rendered = write_frame(target, frame, **options)
    assert rendered if isinstance(rendered, FileBundle) else rendered.strip()
    assert write(target, SimpleNamespace(frames=[frame]), **options) == rendered
    for source in (frame, _File(frames=[frame])):
        check = source.check_export(target, **options)
        assert check.ok and check.value is None
        report = source.format_transform(target, return_report=True, **options)
        assert report.value == rendered and report.warnings == check.warnings
        assert source.format_transform(check, return_report=True) == report
        assert report.writer_modes == check.writer_modes == (row["mode"],)
        assert report.writer_requirements == check.writer_requirements
        assert check.writer_requirements[0] in get_writer_requirements(target)
        assert check.to_dict()["writer_modes"] == check.writer_modes
        bad = dict(options, unlisted_keyword=1)
        failed = source.check_export(target, **bad)
        assert not failed.ok and "unlisted_keyword" in failed.failure.message
        assert failed == source.format_transform(target, return_report=True, **bad)
        assert source.format_transform(failed, return_report=True) == failed

    # A declared required field must actually be needed for this path.
    for field, key in [
        ("atom_symbols", "atoms"),
        ("coords", "coords"),
        ("charge", "state"),
        ("multiplicity", "state"),
        ("rdmol", "graph"),
        ("wavefunction", "orbitals"),
        ("grid", "grid"),
        ("vibrations", "vibrations"),
        ("cp2k_sections", "settings"),
    ]:
        if field not in vars(frame) or not row[key].startswith("required"):
            continue
        reduced = _Frame(**{k: v for k, v in vars(frame).items() if k != field})
        with pytest.raises(MissingExportData) as error:
            write_frame(target, reduced, **options)
        assert reduced.check_export(target, **options).missing == error.value.fields
    if row["occupations"] == "required":
        reduced = SimpleNamespace(**vars(frame))
        reduced.wavefunction = frame.wavefunction.model_copy(update={"occupations": None})
        with pytest.raises(MissingExportData) as exc:
            write_frame(target, reduced, **options)
        assert "wavefunction.occupations" in exc.value.fields


@pytest.mark.parametrize("row", MODES, ids=lambda r: f"{r['target']}-{r['mode']}")
def test_minimal_export_does_not_load_other_results_to_generate_a_report(row):
    target = row["target"]
    mode = next(m for m in get_writer_requirements(target) if m.name == row["mode"])
    required_roots = {
        path.split(".")[0]
        for field in mode.required
        for group in (field.attributes, *field.alternatives)
        for path in group
    }
    allowed = set(mode.required_args).union(*(f.arguments for f in mode.required))
    options = {k: v for k, v in arguments(row).items() if k in allowed}
    data = {k: v for k, v in vars(profile_frame(row["profile"])).items() if k in required_roots}

    class LazyFrame(_Frame):
        @property
        def hessian(self):
            raise AssertionError("A diagnostic tried to load a Hessian")

        def __getattr__(self, name):
            if name in {"stress", "forces", "site_properties", "fermi_energy", "grid"}:
                raise AssertionError(f"Unexpected read of {name}")
            # Molden uses the presence of an expansion to select a mode.
            if name == "wavefunction" and target not in {"molden", "cube", "wfn"}:
                raise AssertionError("Unexpected wavefunction read")
            raise AttributeError(name)

    frame = LazyFrame(**data)
    text = write_frame(target, frame, **options)
    assert text if isinstance(text, FileBundle) else text.strip()
    for source in (frame, _File(frames=[frame])):
        preview = source.check_export(target, **options)
        export = source.format_transform(target, return_report=True, **options)
        assert preview.ok and export.ok, (preview.failure, export.failure)
        assert export.value == text and preview.warnings == export.warnings
        assert preview.writer_requirements == export.writer_requirements == (mode,)
        assert source.format_transform(preview, return_report=True) == export


def test_reports_keep_materialized_slots_and_class_fields_without_reading_properties():
    class Source:
        __slots__ = ("forces",)
        atoms = [2]
        coords = [[0, 0, 0]]
        grid = object()

        @property
        def wavefunction(self):
            raise AssertionError("Unavailable sidecar")

    frame = Source()
    frame.forces = [[0, 0, 0]]
    check = _File(frames=[frame]).check_export("xyz")
    assert check.ok
    assert {k for w in check.warnings for k in w.fields} == {"forces", "grid"}


def test_supplementing_an_external_grid_does_not_require_it_on_the_frame():
    frame = profile_frame("grid")
    expected = write_frame("cube", frame)
    grid = frame.grid
    del frame.grid
    assert write_frame("cube", frame, grid=grid) == expected


def test_explicit_gaussian_molecule_supplies_geometry_and_state():
    for mode in get_writer_requirements("gjf"):
        for field in mode.required:
            if field.name in ("atoms", "coords", "state"):
                assert "molecule_specifications" in field.arguments
    opts = {"molecule_specifications": "1 2\nH 0 0 0\nH 0 0 .74", "route": "#p HF/STO-3G"}
    frame = _Frame()
    job, template = get_writer_requirements("gjf")
    assert not job.missing_fields({}, opts)
    assert not template.missing_fields({}, opts)
    assert frame.check_export("gjf", **opts).ok
    restored = AutoMemoryParser(frame.format_transform("gjf", **opts), parser_detection="gjf")[0]
    assert (restored.atoms, restored.charge, restored.multiplicity) == ([1, 1], 1, 2)
    assert not vars(frame)


@pytest.mark.parametrize("target", ["gjf", "orcainp", "qcheminp", "psi4inp"])
def test_calculation_settings_can_be_supplied_as_a_pair(target):
    job = next(m for m in get_writer_requirements(target) if m.name == "job")
    data = vars(profile_frame("geometry"))
    opts = {"method": "HF", "charge": 0}
    assert job.missing_fields(data, opts, groups=("state",)) == ("multiplicity",)
    assert job.missing_fields(data, opts, groups=("settings",))
    opts.update(basis_set="sto-3g", multiplicity=1)
    assert job.missing_fields(data, opts) == ()
    row = MATRIX["modes"][f"{target}-job"]
    assert "method, basis_set" in row["overrides"]["settings"].split(" / ")


def test_matrix_and_preflight_follow_a_changed_declaration(monkeypatch):
    from molop.io.codecs.writer_requirements import STATE
    from molop.io.logic.coords.frame_models.XYZFileFrame import XYZFileFrameMixin

    frame = profile_frame("geometry")
    (mode,) = get_writer_requirements("xyz")
    assert frame.check_export("xyz", comment="ok").ok
    stricter = replace(
        mode,
        required=(*mode.required, STATE),
        optional=tuple(field for field in mode.optional if field.name not in {"state", "metadata"}),
        extra_args=(),
    )
    monkeypatch.setattr(XYZFileFrameMixin, "writer_requirements", (stricter,))
    new_row = writer_matrix()["modes"]["xyz-geometry"]
    assert new_row["state"] == "required" and not new_row["optional_args"]
    failed = []
    for source in (frame, _File(frames=[frame])):
        check = source.check_export("xyz")
        assert check.missing == ("charge", "multiplicity")
        failed.append((source, check))
        assert not source.check_export("xyz", comment="no longer allowed").ok
        with pytest.raises(MissingExportData):
            source.format_transform("xyz")
    frame.charge, frame.multiplicity = 0, 1
    for source, check in failed:
        repaired = source.format_transform(check, return_report=True)
        assert repaired.ok and repaired.writer_requirements == (stricter,)
        assert repaired == source.format_transform("xyz", return_report=True)


@pytest.mark.parametrize(
    "target,profiles,modes",
    [
        ("molden", ("modes", "wavefunction"), ("modes", "orbitals")),
        ("smi", ("graph", "state"), ("graph", "infer")),
        ("sdf", ("graph", "state"), ("graph", "infer")),
        ("cml", ("graph", "state"), ("graph", "infer")),
        ("cp2kinp", ("sections", "boxed"), ("reuse", "quickstep")),
        ("gjf", ("state", "route"), ("template", "job")),
    ],
)
def test_writer_modes_follow_selected_frames_and_deduplicate_in_order(target, profiles, modes):
    job = _File(frames=[profile_frame(key) for key in profiles])
    options = {"frame": [1, 0, 1], "embed_in_one_file": False}
    if target == "cp2kinp":
        options.update(method="PBE", basis_set="DZVP-MOLOPT-SR-GTH", potential="GTH-PBE")
    check = job.check_export(target, **options)
    assert check.ok, check.failure
    assert check.writer_modes == modes[::-1]
    report = job.format_transform(target, return_report=True, **options)
    assert report.writer_modes == check.writer_modes
    assert job.format_transform(check, return_report=True) == report
    assert job.check_export(target, frame=0).writer_modes == modes[:1]


def test_shared_graph_and_grid_helpers_do_not_leak_modes_to_the_outer_writer():
    frame = profile_frame("state")
    result = frame.check_export("gjf", add_gjf_connectivity=True)
    assert result.ok and result.writer_modes == ("template",)
    wf = profile_frame("coefficients")
    missing = wf.check_export("cube", field="orbital")
    assert missing.writer_modes == ("orbital",) and missing.missing == ("orbitals",)
    assert wf.check_export("cube", orbitals=0).missing == ("field",)
    assert wf.check_export("cube", field="electron_density").missing == (
        "wavefunction.occupations",
    )
    assert wf.check_export("cube", field="orbital", orbitals=0, spacing=1).writer_modes == (
        "orbital",
    )


@pytest.mark.parametrize("target", ["sdf", "cml", "smi"])
def test_graph_declares_and_accepts_symbols_and_a_bond_table(target):
    frame = _Frame(atom_symbols=["H", "H"], bonds=[(0, 1, 1, 0)])
    assert frame.check_export(target).missing == ("formal_charges", "formal_num_radicals")
    frame.formal_num_radicals = [0, 0]
    assert frame.check_export(target).missing == ("formal_charges",)
    frame.formal_charges = [0, 0]
    result = frame.check_export(target)
    assert result.ok and result.writer_modes == ("graph",)
    (field,) = result.writer_requirements[0].required
    assert not field.missing(vars(frame))
    sources = MATRIX["modes"][f"{target}-graph"]["sources"]["graph"]
    assert "atom_symbols, bonds, formal_charges, formal_num_radicals" in sources
    frame.formal_num_radicals = []
    assert frame.check_export(target).missing == ("formal_num_radicals",)


@pytest.mark.parametrize("target", ["sdf", "cml", "smi"])
def test_native_and_plain_frames_distinguish_an_empty_graph_from_unknown_bonds(target):
    from molop.io.logic.coords.frame_models.XYZFileFrame import XYZFileFrameMemory

    for cls in (_Frame, XYZFileFrameMemory):
        single = cls(atoms=[2], bonds=[], formal_charges=[0], formal_num_radicals=[0])
        check = single.check_export(target)
        assert check.ok and check.writer_modes == ("graph",)
        table = cls(atoms=[1, 1], bonds=[(0, 1, 1, 0)])
        check = table.check_export(target)
        assert check.writer_modes == ("graph",)
        assert check.missing == ("formal_charges", "formal_num_radicals")
    frame = profile_frame("state")
    frame.bonds, frame.formal_charges, frame.formal_num_radicals = [], [], []
    check = frame.check_export(target)
    assert check.ok and check.writer_modes == ("infer",)


@pytest.mark.parametrize("domain", ["frame", "file"])
@pytest.mark.parametrize("row", MODES, ids=lambda r: f"{r['target']}-{r['mode']}")
def test_each_built_in_mode_validates_once_and_only_renders_on_demand(row, domain, monkeypatch):
    from molop.io import codec_registry

    target = row["target"]
    frame = profile_frame(row["profile"])
    source = frame if domain == "frame" else _File(frames=[frame])
    codec = codec_registry.default_registry.resolve_writer(target, domain=domain)
    writer = type(codec)
    write = codec.write
    prepare = writer.prepare
    validate = codec_registry._check_writer_options
    events = []

    def checked_options(*args, **kwargs):
        events.append("options")
        return validate(*args, **kwargs)

    def checked_writer(*args, **kwargs):
        events.append("prepare")
        planned = prepare(*args, **kwargs)

        def render():
            events.append("render")
            return planned.render()

        return replace(planned, render=render)

    def unexpected(*args, **kwargs):
        pytest.fail("A built-in preflight must never invoke the immediate write path")

    monkeypatch.setattr(codec_registry, "_check_writer_options", checked_options)
    monkeypatch.setattr(writer, "prepare", checked_writer)
    monkeypatch.setattr(writer, "write", unexpected)
    plan = source.check_export(target, **arguments(row))
    assert plan.ok and plan.writer_modes == (row["mode"],)
    assert events == ["options", "prepare"]
    once = source.format_transform(plan, return_report=True)
    assert once.ok and once.value and once.writer_modes == plan.writer_modes
    assert source.format_transform(plan) == once.value
    assert events == ["options", "prepare", "render"]

    for report in (False, True):
        events.clear()
        fresh = profile_frame(row["profile"])
        direct = fresh if domain == "frame" else _File(frames=[fresh])
        result = direct.format_transform(target, return_report=report, **arguments(row))
        assert (result.value if report else result) == once.value
        assert events == ["options", "prepare", "render"]

    # The legacy codec method also consumes the same checked projection.
    events.clear()
    fresh = profile_frame(row["profile"])
    direct = fresh if domain == "frame" else _File(frames=[fresh])
    assert write(direct, **arguments(row)) == once.value
    assert events == ["prepare", "render"]
