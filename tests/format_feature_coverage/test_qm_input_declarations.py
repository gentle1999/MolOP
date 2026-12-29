"""Exercise molecular writer declarations through the public file and frame interfaces."""

import numpy as np
import pytest
from rdkit import Chem

from molop import AutoMemoryParser, AutoParser, molopconfig
from molop.io.codec_registry import (
    get_writer_requirements,
    write,
    write_frame,
    writer_requires_graph,
)
from molop.io.logic.gaussian.input.GaussianInput import GJFRouteSection
from molop.io.logic.gaussian.input.GaussianLink0 import GaussianLink0Commands
from molop.unit import atom_ureg

from .conversion_matrix import _File, _Frame


GEOMETRY = {"atom_symbols": ("H", "H"), "coords": [[0, 0, 0], [0, 0, 0.74]]}
STATE = {"charge": 0, "multiplicity": 1}
REQUEST = {"method": "HF", "basis_set": "sto-3g"}
# Per-mode records let us remove each optional attribute in isolation.
CASES = {
    ("gjf", "job"): (
        {"route_section": "#p HF/STO-3G"},
        {
            "title_card": "hydrogen",
            "link0_commands": {"mem": "2GB"},
            "rdmol": Chem.MolFromSmiles("[H][H]"),
        },
    ),
    ("gjf", "template"): (
        {},
        {
            "title_card": "hydrogen",
            "link0_commands": "%mem=2GB",
            "rdmol": Chem.MolFromSmiles("[H][H]"),
        },
    ),
    ("orcainp", "job"): (
        {"keyword_lines": [{"text": "HF STO-3G"}]},
        {
            "blocks": [{"name": "pal", "raw_text": "%pal nprocs 2 end"}],
            "comment_lines": [{"text": "hydrogen"}],
        },
    ),
    ("qcheminp", "job"): (
        {"rem": {"method": "HF", "basis": "STO-3G"}},
        {"sections": {"comment": "hydrogen"}},
    ),
    ("psi4inp", "job"): (
        {"drivers": [{"name": "energy", "method": "hf/sto-3g"}]},
        {"psi4_options": {"e_convergence": 8}, "molecule_name": "hydrogen"},
    ),
    ("fakeg", "log"): (
        {},
        {
            "keywords": "#p HF/STO-3G",
            "link0_commands": {"mem": "2GB"},
            "energies": {"reference_energy": -1.1 * atom_ureg.hartree},
            "vibrations": {"frequencies": np.array([4400.0]) * atom_ureg.Unit("1/cm")},
            "title_card": "hydrogen",
        },
    ),
}
WRITERS = tuple(dict.fromkeys(target for target, _ in CASES if target != "fakeg"))


def _mode(target, name):
    return next(mode for mode in get_writer_requirements(target) if mode.name == name)


def _check_and_render(target, name, frame, **options):
    job = _File(frames=[frame])
    text = write_frame(target, frame, **options)
    assert write(target, job, **options) == text
    for obj in (frame, job):
        check = obj.check_export(target, **options)
        report = obj.format_transform(target, return_report=True, **options)
        assert report.ok and check.ok and report.value == text
        assert check.writer_requirements == report.writer_requirements == (_mode(target, name),)
    return text


def _read(target, text):
    return AutoMemoryParser(text, parser_detection="g16log" if target == "fakeg" else target)[0]


@pytest.mark.parametrize("target,name", CASES)
def test_only_required_attributes_and_each_optional_omission(target, name):
    required, optional = CASES[target, name]
    data = {**GEOMETRY, **STATE, **required}
    mode = _mode(target, name)
    assert not mode.missing_fields(data)
    assert set(required) == {
        path for field in mode.required if field.name == "settings" for path in field.attributes
    }
    for field in mode.optional:
        assert any(
            path.split(".")[0] in optional
            for group in (field.attributes, *field.alternatives)
            for path in group
        )
    for extra in (
        {},
        optional,
        *({k: v for k, v in optional.items() if k != omit} for omit in optional),
    ):
        text = _check_and_render(target, name, _Frame(**data, **extra))
        restored = _read(target, text)
        assert (restored.atoms, restored.charge, restored.multiplicity) == ([1, 1], 0, 1)
        np.testing.assert_allclose(restored.coords.m_as("angstrom"), GEOMETRY["coords"])
        if "link0_commands" in extra:
            assert "%mem=2GB" in text
        if "vibrations" in extra:
            assert "Frequencies" in text and "4400.0000" in text
        if "energies" in extra:
            assert "SCF Done:" in text and "-1.100000000" in text
        if "psi4_options" in extra:
            assert "set e_convergence 8" in text
        if "blocks" in extra:
            assert "%pal nprocs 2 end" in text
        if {"comment_lines", "title_card", "sections", "molecule_name"}.intersection(extra):
            assert "hydrogen" in text


@pytest.mark.parametrize("target,name", CASES)
@pytest.mark.parametrize("missing", STATE)
def test_supplement_one_state_value_only_where_declared(target, name, missing):
    mode = _mode(target, name)
    required, _ = CASES[target, name]
    data = {**GEOMETRY, **STATE, **required}
    value = data.pop(missing)
    assert mode.missing_fields(data) == (missing,)
    frame = _Frame(**data)
    options = {missing: value}
    for obj in (frame, _File(frames=[frame])):
        assert obj.check_export(target).missing == (missing,)
    if target == "fakeg":
        assert mode.missing_fields(data, options) == (missing,)
        assert missing not in mode.allowed_args
        assert not frame.check_export(target, **options).ok
        return
    assert not mode.missing_fields(data, options)
    restored = _read(target, _check_and_render(target, name, frame, **options))
    assert (restored.charge, restored.multiplicity) == (0, 1)
    assert not hasattr(frame, missing)


@pytest.mark.parametrize("target", WRITERS)
@pytest.mark.parametrize("key", STATE)
def test_explicit_state_has_priority_over_an_obsolete_frame_value(target, key):
    data = {**GEOMETRY, **STATE, key: "invalid"}
    frame = _Frame(**data)
    assert frame.check_export(target, **REQUEST).failure.code == "writer_error"
    text = _check_and_render(target, "job", frame, **REQUEST, **{key: STATE[key]})
    restored = _read(target, text)
    assert (restored.charge, restored.multiplicity) == (0, 1)
    assert getattr(frame, key) == "invalid"


@pytest.mark.parametrize("target", WRITERS)
def test_supplying_both_state_values_does_not_access_lazy_frame_state(target):
    class NoState(_Frame):
        @property
        def charge(self):
            raise AssertionError("charge already supplied")

        @property
        def multiplicity(self):
            raise AssertionError("multiplicity already supplied")

    options = {"add_gjf_connectivity": True} if target == "gjf" else {}
    text = _check_and_render(target, "job", NoState(**GEOMETRY), **REQUEST, **STATE, **options)
    assert _read(target, text).charge == 0


@pytest.mark.parametrize("target", WRITERS)
def test_new_requests_require_both_method_and_basis_even_with_existing_settings(target):
    saved, _ = CASES[target, "job"]
    frame = _Frame(**GEOMETRY, **STATE, **saved)
    mode = _mode(target, "job")
    for key in REQUEST:
        partial = {name: value for name, value in REQUEST.items() if name != key}
        assert mode.missing_fields({**GEOMETRY, **STATE}, partial, groups=("settings",))
        assert frame.check_export(target, **partial).missing == (key,)
        invalid = {**REQUEST, key: False}
        assert frame.check_export(target, **invalid).failure.code == "writer_error"
    result = _read(target, _check_and_render(target, "job", frame, **REQUEST, task="opt"))
    assert [request.task_type for request in result.task_requests] == ["opt"]


@pytest.mark.parametrize(
    "target,stale",
    [
        ("gjf", {"route_section": 17, "link0_commands": "bad", "additional_sections": 17}),
        ("orcainp", {"keyword_lines": 17, "blocks": 17}),
        ("qcheminp", {"rem": 17, "sections": 17}),
        ("psi4inp", {"drivers": 17, "psi4_options": 17}),
    ],
)
def test_new_request_skips_only_the_sections_it_replaces(target, stale):
    frame = _Frame(**GEOMETRY, **STATE, **stale)
    assert frame.check_export(target).failure.code == "writer_error"
    result = _read(target, _check_and_render(target, "job", frame, **REQUEST))
    assert result.atoms == [1, 1] and result.basis_set.lower() == "sto-3g"


@pytest.mark.parametrize("target", WRITERS)
def test_native_molecule_supplies_the_declared_positions_and_state(target):
    saved, _ = CASES[target, "job"]
    frame = _Frame(**GEOMETRY, **STATE, **saved)
    native = _read(target, write_frame(target, frame))
    attribute = {"gjf": "molecule_specifications", "orcainp": "geometry"}.get(
        target, "input_geometry"
    )
    record = getattr(native, attribute)
    source = _Frame(**saved, **{attribute: record})
    paths = {**saved, **{f"{attribute}.{k}": v for k, v in vars(record).items()}}
    assert not _mode(target, "job").missing_fields(paths)
    restored = _read(target, _check_and_render(target, "job", source, charge=1, multiplicity=2))
    assert (restored.atoms, restored.charge, restored.multiplicity) == ([1, 1], 1, 2)


@pytest.mark.parametrize("route", ["", "#", "#P", "# n", "#t"])
def test_gaussian_empty_route_roundtrips_as_a_template(route):
    frame = _Frame(**GEOMETRY, **STATE)
    result = _check_and_render("gjf", "template", frame, route=route)
    assert _read("gjf", result).check_export("gjf").writer_modes == ("template",)


@pytest.mark.parametrize("route", ["#p Opt", "# HF/STO-3G", "#B3LYP/6-31G(d)", "#T SCF=Tight"])
def test_gaussian_route_alias_with_a_request_selects_job(route):
    opts = {
        "route": route,
        "options": "%mem=2GB",
        "suffix": "one",
        "molecule_specifications": "0 1\nH 0 0 0\nH 0 0 .74",
    }
    assert not _mode("gjf", "job").missing_fields({}, opts)
    text = _check_and_render("gjf", "job", _Frame(), **opts)
    assert text.startswith("%mem=2GB\n" + route) and text.endswith("one\n\n")


def test_explicit_empty_route_cannot_inherit_state_from_a_shadowed_alias():
    frame = _Frame(**GEOMETRY)
    check = frame.check_export("gjf", route_section="", route="#p Geom=AllCheck")
    assert check.missing == ("charge", "multiplicity")


def test_gaussian_replacement_does_not_validate_obsolete_sections_or_coordinates():
    source = _Frame(
        atoms=[1],
        coords=[0, 1],
        charge="missing",
        multiplicity=-1,
        input_geometry={"dialect": "qcheminp", "read": ""},
        molecule_specifications="old",
        title_card=17,
        route_section=17,
        link0_commands="bad",
        additional_sections=17,
    )
    text = _check_and_render(
        "gjf",
        "job",
        source,
        molecule_specifications="0 1\nHe 0 0 0",
        title_card="replacement",
        route="#p HF/STO-3G",
        options="%mem=1GB",
        suffix="",
    )
    result = _read("gjf", text)
    assert (result.atoms, result.charge, result.multiplicity) == ([2], 0, 1)
    assert "replacement" in text and "%mem=1GB" in text
    assert source.molecule_specifications == "old"


@pytest.mark.parametrize("mode", ["Check", "AllCheck", "Checkpoint"])
def test_gaussian_explicit_molecule_replaces_stored_but_not_explicit_checkpoint(mode):
    route = f"#p HF/STO-3G Geom={mode}"
    replacement = {"molecule_specifications": "0 1\nHe 0 0 0"}
    source = _Frame(route_section=route)
    text = _check_and_render("gjf", "job", source, **replacement)
    assert "Geom=" not in text and _read("gjf", text).atoms == [2]
    assert source.check_export("gjf", route=route, **replacement).failure.code == "writer_error"


def test_gaussian_override_preserves_units_of_a_reused_raw_molecule():
    frame = _Frame(route_section="#p HF Units=Bohr", molecule_specifications="0 1\nHe 1 0 0")
    for options in (REQUEST, {"route": "#p HF/STO-3G"}):
        result = _read("gjf", _check_and_render("gjf", "job", frame, **options))
        np.testing.assert_allclose(result.coords.m_as("bohr"), [[1, 0, 0]])


@pytest.mark.parametrize("empty", ["", "   ", "! no state"])
def test_gaussian_empty_molecule_cannot_supply_a_checkpoint_state(empty):
    source = _Frame()
    options = {"route": "#p HF Geom=Check", "molecule_specifications": empty}
    assert source.check_export("gjf", **options).missing == ("charge", "multiplicity")
    assert source.check_export("gjf", **options, charge=1).missing == ("multiplicity",)
    text = _check_and_render("gjf", "job", source, **options, charge=1, multiplicity=2)
    assert text.endswith("\n1 2\n\n")
    options["route"] = "#p HF Geom=AllCheck"
    assert _check_and_render("gjf", "job", source, **options).strip() == options["route"]


def test_gaussian_checkpoint_can_read_just_the_state_line():
    options = {"route_section": "#p HF Geom=Check", "molecule_specifications": "1 2 ! ion"}
    for source, kwargs in ((_Frame(), options), (_Frame(**options), {})):
        text = _check_and_render("gjf", "job", source, **kwargs)
        assert text.endswith("\n1 2\n\n")
    options["molecule_specifications"] += "\nnot a state line"
    assert _Frame().check_export("gjf", **options).failure.code == "writer_error"


@pytest.mark.parametrize("mode", ["Check", "Checkpoint", "AllCheck"])
def test_checkpoint_cannot_silently_drop_requested_connectivity(mode):
    route = f"# HF Geom={mode}"
    for fields, options in (({}, {"route": route}), ({"route_section": route}, {})):
        source = _Frame(**fields, **STATE)
        assert source.check_export("gjf", **options).ok
        opts = dict(options, add_gjf_connectivity=True)
        for obj in (source, _File(frames=[source])):
            failed = obj.check_export("gjf", **opts)
            assert failed == obj.format_transform("gjf", return_report=True, **opts)
            assert failed.failure.code == "writer_error" and not failed.missing
            assert (
                "connectivity" in failed.failure.message and "checkpoint" in failed.failure.message
            )
        with pytest.raises(ValueError, match="connectivity"):
            write_frame("gjf", source, **opts)


def test_native_molecule_block_alone_supplies_connectivity_inputs():
    spec = "0 1\nH 0 0 0\nH 0 0 0.74\n"
    frame = _Frame(molecule_specifications=spec)
    rendered = _check_and_render("gjf", "template", frame, add_gjf_connectivity=True)
    assert "\n1 2 1.0\n2\n" in rendered
    frame.rdmol = Chem.MolFromSmiles("O")
    check = frame.check_export("gjf", add_gjf_connectivity=True)
    assert check.failure.code == "writer_error" and "rendered atoms" in check.failure.message


@pytest.mark.parametrize(
    "options",
    [
        {"suffix": "X"},
        {"additional_sections": "X"},
        {"route_section": GJFRouteSection(), "suffix": "X"},
    ],
)
def test_an_additional_section_cannot_replace_the_molecule(options):
    for obj in (_Frame(), _File(frames=[_Frame()])):
        report = obj.format_transform("gjf", return_report=True, **options)
        assert report.missing == ("coords",) and report.value is None


@pytest.mark.parametrize("target", ["gjf", "fakeg"])
@pytest.mark.parametrize(
    "record", ["%mem=1GB", {"mem": "1GB"}, GaussianLink0Commands.from_str("%mem=1GB")]
)
def test_optional_link0_is_preserved_without_raw_resource_text(target, record):
    frame = _Frame(**GEOMETRY, **STATE, link0_commands=record)
    text = _check_and_render(target, "template" if target == "gjf" else "log", frame)
    assert text.count("%mem=1GB") == 1


@pytest.mark.parametrize("missing", [("charge",), ("multiplicity",), ("charge", "multiplicity")])
def test_supplemented_state_can_also_be_used_for_gaussian_connectivity(missing):
    data = {**GEOMETRY, **STATE}
    options = {key: data.pop(key) for key in missing}
    frame = _Frame(**data)
    text = _check_and_render("gjf", "template", frame, add_gjf_connectivity=True, **options)
    assert "\n1 2 1.0\n2\n" in text
    assert all(not hasattr(frame, key) for key in missing)


@pytest.mark.parametrize(
    "old", [{"charge": 1, "multiplicity": 2}, {"charge": "bad", "multiplicity": -1}]
)
def test_gaussian_connectivity_uses_the_overridden_electronic_state(old):
    frame = _Frame(**GEOMETRY, **old)
    text = _check_and_render("gjf", "template", frame, add_gjf_connectivity=True, **STATE)
    assert "\n1 2 1.0\n2\n" in text and "\n0 1\n" in text


@pytest.mark.parametrize("cached", [False, True])
@pytest.mark.parametrize("old_spin,new_spin", [(2, 1), (1, 2)])
def test_native_connectivity_only_uses_a_cache_for_the_requested_state(cached, old_spin, new_spin):
    job = AutoMemoryParser(f"2\ncharge 0 multiplicity {old_spin}\nH 0 0 0\nH 0 0 .74\n")
    frame = job[0]
    if cached:
        assert frame.check_export("gjf", add_gjf_connectivity=True).ok == (old_spin == 1)
    previous = frame.topology_reconstruction_status
    graph = frame._rdmol
    diagnostics = frame.topology_reconstruction_diagnostics
    options = {"add_gjf_connectivity": True, "multiplicity": new_spin}
    for obj, writer in ((frame, write_frame), (job, write)):
        check = obj.check_export("gjf", **options)
        rendered = obj.format_transform("gjf", return_report=True, **options)
        assert check.ok == rendered.ok == (new_spin == 1)
        if check.ok:
            assert rendered.value == writer("gjf", obj, **options)
            assert "\n1 2 1.0\n2\n" in rendered.value and "\n0 1\n" in rendered.value
        else:
            assert check.missing == rendered.missing == ("graph",)
            with pytest.raises(ValueError, match="INVALID_ELECTRONIC_TARGET"):
                writer("gjf", obj, **options)
    assert frame.multiplicity == old_spin and frame.topology_reconstruction_status == previous
    assert frame._rdmol is graph and frame.topology_reconstruction_diagnostics is diagnostics


def test_connectivity_respects_explicit_topology_or_replacement_molecule():
    job = AutoMemoryParser("2\nhydrogen\nH 0 0 0\nH 0 0 .74\n")
    supplied = AutoMemoryParser(job.format_transform("sdf"), parser_detection="sdf")[0]
    options = {"add_gjf_connectivity": True, "multiplicity": 3}
    assert writer_requires_graph("gjf", options=options)
    result = supplied.format_transform("gjf", **options)
    assert "\n0 3\n" in result and "\n1 2 1.0\n2\n" in result
    assert supplied.topology_reconstruction_status == "provided" and supplied.multiplicity == 1
    options["molecule_specifications"] = "0 1\nH 0 0 0\nH 0 0 0.74\n"
    assert not writer_requires_graph("gjf", options=options)


@pytest.mark.parametrize("prewarm", [False, True])
def test_batch_connectivity_prewarm_and_render_use_the_same_state(monkeypatch, tmp_path, prewarm):
    monkeypatch.setattr(molopconfig, "prewarm_topologies", prewarm)
    paths = [tmp_path / f"job-{count}.xyz" for count in (1, 2, 3)]
    for count, path in enumerate(paths, 1):
        path.write_text("2\ncharge 1 multiplicity 2\nH 0 0 0\nH 0 0 .74\n" * count)
    batch = AutoParser(paths, n_jobs=1)
    options = dict(
        frame=[1, 1], embed_in_one_file=False, add_gjf_connectivity=True, n_jobs=2, **STATE
    )
    check = batch.check_export("gjf", **options)
    rendered = batch.format_transform("gjf", return_report=True, **options)
    assert len(check.failures) == 1 and check.failures == rendered.failures
    assert check.failures[0].failure.code == "invalid_frame"
    assert len(check.succeeded) == len(rendered.succeeded) == 2
    for outcome in rendered.succeeded:
        first, second = outcome.value
        assert first == second and "\n1 2 1.0\n2\n" in first and "\n0 1\n" in first
    for job in batch:
        for frame in job:
            assert (frame.charge, frame.multiplicity) == (1, 2)
            assert frame.topology_reconstruction_status is None


@pytest.mark.parametrize(
    "target, opts",
    [
        ("gjf", {"route": "#p HF/STO-3G"}),
        ("orcainp", {"keywords": "! HF STO-3G"}),
        ("qcheminp", {"rem": {"method": "HF", "basis": "STO-3G"}}),
    ],
)
def test_program_arguments_can_supply_an_entire_request(target, opts):
    mode = _mode(target, "job")
    data = {**GEOMETRY, **STATE}
    assert mode.missing_fields(data, groups=("settings",))
    assert not mode.missing_fields(data, opts)
    result = _read(target, _check_and_render(target, "job", _Frame(**data), **opts))
    assert result.basis_set.lower() == "sto-3g"


@pytest.mark.parametrize("name,text", [("pal", "%pal nprocs 2 end"), ("maxcore", "%maxcore 500")])
def test_orca_resources_alone_do_not_define_a_new_job(name, text):
    source = _Frame(**GEOMETRY, **STATE)
    assert source.check_export("orcainp", blocks=text).missing == ("keywords",)
    source.blocks = [{"name": name, "raw_text": text}]
    assert source.check_export("orcainp").missing == ("keywords",)
    assert text in _check_and_render("orcainp", "job", source, keywords="HF STO-3G")


def test_orca_native_coords_block_and_explicit_compound_can_omit_keywords():
    source = _read(
        "orcainp", "%coords\n CTyp xyz\n Charge 0\n Mult 1\n coords\n He 0 0 0\n end\nend\n"
    )
    assert not source.keyword_lines
    assert _read("orcainp", _check_and_render("orcainp", "job", source)).atoms == [2]
    compound = "%compound\nnew_step\n! HF STO-3G\nstep_end\nend"
    text = _check_and_render("orcainp", "job", _Frame(**GEOMETRY, **STATE), blocks=compound)
    assert _read("orcainp", text).blocks[0].name == "compound"


@pytest.mark.parametrize("missing,key", [("basis_set", "basis"), ("method", "method")])
def test_partial_rem_can_be_completed_by_the_matching_argument(missing, key):
    settings = {"method": "HF", "basis": "STO-3G"}
    value = settings.pop(key)
    source = _Frame(**GEOMETRY, **STATE, rem=settings)
    assert source.check_export("qcheminp").missing == (missing,)
    result = _read("qcheminp", _check_and_render("qcheminp", "job", source, rem={key: value}))
    assert result.rem[key] == value


def test_psi4_can_set_the_basis_in_the_driver_or_a_separate_option():
    source = _Frame(**GEOMETRY, **STATE, drivers=[{"name": "energy", "method": "hf"}])
    text = _check_and_render("psi4inp", "job", source, options={"basis": "sto-3g"})
    assert "set basis sto-3g" in text
    assert "energy('hf')" in text
    source.drivers[0]["method"] = "hf/sto-3g"
    conflict = source.check_export("psi4inp", options={"basis": "cc-pvdz"})
    assert conflict.failure.code == "writer_error"


def test_fakeg_standard_geometry_is_sufficient_without_input_coordinates():
    source = _Frame(
        atom_symbols=GEOMETRY["atom_symbols"], standard_coords=GEOMETRY["coords"], **STATE
    )
    assert not _mode("fakeg", "log").missing_fields(vars(source))
    result = _read("fakeg", _check_and_render("fakeg", "log", source))
    np.testing.assert_allclose(result.standard_coords.m_as("angstrom"), GEOMETRY["coords"])


@pytest.mark.parametrize("target", ["gjf", "fakeg"])
@pytest.mark.parametrize(
    "record", ["bad directive", "%mem=1GB\nbad directive", {"link0_keywords": [], "mem": "1GB"}]
)
def test_invalid_link0_cannot_be_silently_dropped(target, record):
    source = _Frame(**GEOMETRY, **STATE, link0_commands=record)
    for obj in (source, _File(frames=[source])):
        assert obj.check_export(target).failure.code == "writer_error"


def test_fakeg_frequency_displacements_cannot_have_the_wrong_atom_count():
    source = _Frame(
        **GEOMETRY,
        **STATE,
        vibrations={
            "frequencies": np.array([4400.0]) * atom_ureg.Unit("1/cm"),
            "vibration_modes": [np.zeros((1, 3)) * atom_ureg.angstrom],
        },
    )
    assert source.check_export("fakeg").failure.code == "writer_error"
