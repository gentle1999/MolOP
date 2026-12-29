"""Selected site data and overridden control fields in a reusable periodic export."""

from collections import OrderedDict, UserDict
from pathlib import Path
from types import MappingProxyType, SimpleNamespace

import numpy as np
import pytest
from _helpers_export import File, watch_preparations
from _helpers_export import Frame as _Frame

from molop import AutoFileParser, AutoMemoryParser, PeriodicCell
from molop.io.codecs._export import revision
from molop.io.logic.vasp.structure import _requirements, renderer


def _forbid_scan(monkeypatch, unused):
    chunks = revision.iter_array_chunks

    def inspect(values):
        assert not np.shares_memory(values, unused)
        yield from chunks(values)

    monkeypatch.setattr(revision, "iter_array_chunks", inspect)


def _sites(**values):
    return _Frame(
        atoms=[2],
        atom_symbols=["Ne"],
        coords=np.zeros((1, 3)),
        cell=PeriodicCell(vectors=np.eye(3) * 8, pbc=(True,) * 3),
        pbc=(False,) * 3,
        **values,
    )


@pytest.fixture
def checks():
    with watch_preparations() as calls:
        yield calls


def test_xdatcar_flag_helper_keeps_frame_arguments_and_respects_explicit_overrides():
    class LazyFrame:
        @property
        def configuration_index(self):
            raise AssertionError("Explicit flags do not need the trajectory index")

    assert renderer.structure_paths is _requirements.structure_paths
    assert renderer.use_xdatcar_flags(SimpleNamespace(configuration_index=0), None)
    assert not renderer.use_xdatcar_flags(SimpleNamespace(), None)
    assert renderer.use_xdatcar_flags(LazyFrame(), True)
    assert not renderer.use_xdatcar_flags(LazyFrame(), False)


@pytest.mark.parametrize("target", ["poscar", "xdatcar", "vaspinp"])
def test_structures_use_selected_headers_boundaries_and_axes(checks, target):
    frame = _sites(
        coordinate_mode="cartesian",
        configuration_index=7,
        comments="native",
        selective_dynamics=[[True, False, True]],
    )
    options = {"coordinate_mode": "direct", "title": "fixed"}
    if target == "vaspinp":
        options["incar"] = {"KSPACING": 0.3}
    checked = frame.check_export(target, **options)
    original = frame.format_transform(checked, return_report=True)
    assert original.ok
    frame.coordinate_mode = "invalid"
    frame.atom_symbols[0] = "H"
    frame.comments = "ignored"
    frame.pbc = None
    assert frame.format_transform(checked, return_report=True) == original
    assert checks.call_count == 1
    frame.cell.vectors.m[1, 1] = 7.5
    after = frame.format_transform(checked, return_report=True)
    assert checks.call_count == 2
    assert after == frame.format_transform(target, return_report=True, **options)
    assert after.value != original.value


@pytest.mark.parametrize("target", ["poscar", "xdatcar", "vaspinp", "cp2kinp"])
@pytest.mark.parametrize("bare", [True, False])
def test_replacing_cell_observes_only_effective_vector_and_boundary_losses(target, bare, checks):
    frame = _sites()
    replacement = np.eye(3) * 12
    if bare:
        frame.cell = frame.cell.vectors
        frame.pbc = (True,) * 3
    options = {"cell": replacement if bare else PeriodicCell(vectors=replacement, pbc=(True,) * 3)}
    if target == "vaspinp":
        options["incar"] = {"KSPACING": 0.3}
    elif target == "cp2kinp":
        options.update(structure_only=True, pbc=(True,) * 3)
    vectors = frame.cell.m if bare else frame.cell.vectors.m
    plan = frame.check_export(target, strict=True, **options)
    original = frame.format_transform(plan, return_report=True)
    assert original.ok and any("cell" in note.fields for note in original.warnings)
    vectors[0, 0] += 1
    assert frame.format_transform(plan, return_report=True) == original
    assert checks.call_count == 1
    vectors[:] = replacement
    matching = frame.format_transform(plan, return_report=True)
    assert matching.value == original.value and matching.warnings != original.warnings
    assert not any("cell" in note.fields for note in matching.warnings)
    assert checks.call_count == 2
    source = frame if bare else frame.cell
    source.pbc = (True, False, True)
    partial = frame.format_transform(plan, return_report=True)
    assert partial.value == matching.value and any(
        "pbc" in note.fields for note in partial.warnings
    )
    source.pbc = (True, False, False)
    assert frame.format_transform(plan, return_report=True) == partial
    assert partial == frame.format_transform(target, return_report=True, **options)
    assert checks.call_count == 3
    source.pbc = (True,) * 3
    assert frame.format_transform(plan, return_report=True) == matching
    assert checks.call_count == 4


@pytest.mark.parametrize("target", ["poscar", "xdatcar", "vaspinp", "cp2kinp"])
def test_early_missing_fields_do_not_read_unused_arrays(target, checks, monkeypatch):
    unused = np.ones((50_000, 3))
    frame = _Frame(coords=unused, kpoints={"points": unused})
    _forbid_scan(monkeypatch, unused)
    checked = frame.check_export(target, strict=True)
    assert not checked.ok
    unused[0, 1] = 19
    assert frame.format_transform(checked, return_report=True) == checked
    assert checks.call_count == 1
    ready = _sites()
    if target == "cp2kinp":
        text = ready.format_transform(
            "cp2kinp", method="PBE", basis_set="DZVP", potential="GTH-PBE"
        )
        ready.cp2k_sections = AutoMemoryParser(text, parser_detection="cp2kinp")[0].cp2k_sections
    vars(frame).update(vars(ready))
    if target == "vaspinp":
        missing = frame.format_transform(checked, return_report=True)
        assert missing.missing == ("incar",)
        unused[1, 0] += 1
        assert frame.format_transform(checked, return_report=True) == missing
        frame.incar = {"KSPACING": 0.3}
    repaired = frame.format_transform(checked, return_report=True)
    assert repaired.ok and repaired == frame.format_transform(target, return_report=True)
    assert checks.call_count == (3 if target == "vaspinp" else 2)


def test_trajectory_distinguishes_omitted_flags_from_a_mode_switch(checks):
    frame = _sites(selective_dynamics=[[True] * 3])
    check = frame.check_export("xdatcar", strict=True)
    first = frame.format_transform(check, return_report=True)
    assert "selective_dynamics" in first.warnings[0].fields
    frame.selective_dynamics = [[False] * 3]
    assert frame.format_transform(check, return_report=True) == first
    assert checks.call_count == 1
    frame.configuration_index = 4
    changed = frame.format_transform(check, return_report=True)
    assert "F F F" in changed.value and not changed.warnings
    frame.selective_dynamics[0][2] = True
    assert "F F T" in frame.format_transform(check)
    assert checks.call_count == 3


@pytest.mark.parametrize("include", [None, True, False])
def test_trajectory_reports_the_decision_made_with_a_lazy_configuration(checks, include):
    reads = []

    class Trajectory(_Frame):
        @property
        def configuration_index(self):
            reads.append(9)
            return 9

    frame = Trajectory(**vars(_sites(coordinate_mode="direct", selective_dynamics=[[True] * 3])))
    options = {"include_selective_dynamics": include}
    plan = frame.check_export("xdatcar", **options)
    original = frame.format_transform(plan, return_report=True)
    assert original.ok and reads == [9]
    keep = include is not False
    assert ("T T T" in original.value) == keep
    assert any("selective_dynamics" in w.fields for w in original.warnings) != keep
    frame.selective_dynamics[0][1] = False
    edited = frame.format_transform(plan, return_report=True)
    assert ("T F T" in edited.value) == keep
    assert checks.call_count == len(reads) == 1 + keep
    frame.coordinate_mode = "cartesian"
    changed = frame.format_transform(plan, return_report=True)
    assert "Cartesian configuration= 9" in changed.value
    assert checks.call_count == len(reads) == 2 + keep
    assert changed == frame.format_transform("xdatcar", return_report=True, **options)


@pytest.mark.parametrize(
    "control",
    [{"kspacing": 0.5}, 'SYSTEM = "test" ; kspacing = 0.5 # NSKIP\n'],
)
def test_vasp_sampling_switch_uses_current_mesh_and_handles_invalid_input(checks, control):
    frame = _sites(incar=control, kpoints=[1, 1, 1])
    check = frame.check_export("vaspinp")
    first = frame.format_transform(check, return_report=True)
    assert first.writer_modes == ("spacing",)
    frame.kpoints = [0, 3, 3]
    assert frame.format_transform(check, return_report=True) == first
    assert checks.call_count == 1
    frame.incar = 'SYSTEM = "KSPACING=0.5" # KSPACING=0.5\n'
    invalid = frame.format_transform(check, return_report=True)
    assert not invalid.ok and invalid.writer_modes == ("mesh",)
    assert frame.format_transform(check, return_report=True) == invalid
    assert checks.call_count == 2
    frame.kpoints[0] = 2
    current = frame.format_transform(check, return_report=True)
    assert current.ok and current.writer_modes == ("mesh",)
    assert current == frame.format_transform("vaspinp", return_report=True)
    assert checks.call_count == 3
    frame.incar = control
    assert frame.format_transform(check, return_report=True) == first
    assert checks.call_count == 4


@pytest.mark.parametrize("target", ["vaspinp", "incar", "kpoints"])
def test_control_options_skip_overridden_columns_even_in_strict_mode(target, monkeypatch, checks):
    unused = np.ones(100_000)
    frame = _sites(incar={"MAGMOM": unused}, kpoints={"points": unused})
    options = {"incar": {"NSW": 0}, "kpoints": [1, 1, 1]}
    if target != "vaspinp":
        options = {target: options[target]}
    original = revision.iter_array_chunks

    def inspect(values):
        assert not np.shares_memory(values, unused)
        yield from original(values)

    monkeypatch.setattr(revision, "iter_array_chunks", inspect)
    check = frame.check_export(target, strict=True, **options)
    result = frame.format_transform(check, return_report=True)
    assert result.ok
    frame.incar = {"MAGMOM": unused[::-1]}
    frame.kpoints = {}
    if target != "vaspinp":
        frame.coords = unused
    assert frame.format_transform(check, return_report=True) == result
    assert checks.call_count == 1
    if target == "incar":
        options["incar"]["NSW"] += 1
    else:
        options["kpoints"][0] = 4
    assert frame.format_transform(check, return_report=True).value != result.value
    assert checks.call_count == 2


def test_kpoints_replaced_title_ignores_only_the_title(checks):
    frame = _sites(kpoints={"title": "stored", "mesh": [1, 1, 1]})
    check = frame.check_export("kpoints", title="requested")
    original = frame.format_transform(check)
    del frame.kpoints["title"]
    assert frame.format_transform(check) == original and checks.call_count == 1
    frame.kpoints["bad"] = 3
    assert not frame.format_transform(check, return_report=True).ok
    assert checks.call_count == 2


@pytest.mark.parametrize("target", ["kpoints", "vaspinp"])
@pytest.mark.parametrize("explicit", [True, False])
@pytest.mark.parametrize("mapping", [dict, UserDict, MappingProxyType, OrderedDict])
def test_sampling_tracks_only_read_columns_and_rechecks_after_keys_are_fixed(
    checks, target, explicit, mapping, monkeypatch
):
    unused = np.ones(100_000)
    values = {"mesh": [2, 3, 4], "title": unused}
    data = mapping(values)
    if mapping is not MappingProxyType:
        values = data
    frame = _sites(incar={"NSW": 0})
    options = {"title" if target == "kpoints" else "kpoints_title": "custom"}
    if explicit:
        options["kpoints"] = data
    else:
        frame.kpoints = data
    _forbid_scan(monkeypatch, unused)
    checked = frame.check_export(target, strict=True, **options)
    original = frame.format_transform(checked, return_report=True)
    assert original.ok
    values["title"] = unused[::-1]
    values["mesh"] = values.pop("mesh")
    assert frame.format_transform(checked, return_report=True) == original
    assert checks.call_count == 1
    values["unexpected"] = unused
    invalid = frame.format_transform(checked, return_report=True)
    assert not invalid.ok and "unexpected" in invalid.failure.message
    values["mesh"] = unused
    assert frame.format_transform(checked, return_report=True) == invalid
    assert checks.call_count == 2
    values["mesh"] = [5, 3, 4]
    del values["unexpected"]
    current = frame.format_transform(checked, return_report=True)
    assert current.ok and current.value != original.value
    values["mesh"][0] = 2
    assert frame.format_transform(checked, return_report=True) == original
    assert checks.call_count == 4


@pytest.mark.parametrize("target", ["incar", "vaspinp"])
def test_incar_retains_requested_tag_order_after_reuse(checks, target):
    frame = _sites(incar=OrderedDict(ENCUT=250, SIGMA=0.001, KSPACING=0.3))
    check = frame.check_export(target, strict=True)
    initial = frame.format_transform(check, return_report=True)
    assert initial.ok
    frame.incar.move_to_end("ENCUT")
    current = frame.format_transform(check, return_report=True)
    assert current.ok and current.value != initial.value
    assert current == frame.format_transform(target, return_report=True)
    assert checks.call_count == 2


@pytest.mark.parametrize("structure_only", [True, False])
def test_cp2k_overrides_watch_control_losses_and_not_old_values(structure_only, checks):
    frame = _sites(charge=0, multiplicity=1, project_name="old", model_chemistry={"method": "PBE"})
    options = {
        "charge": 1,
        "multiplicity": 2,
        "project_name": "example",
        "structure_only": structure_only,
    }
    if not structure_only:
        options.update(method="PBE", basis_set="DZVP", potential="GTH-PBE")
    check = frame.check_export("cp2kinp", **options)
    first = frame.format_transform(check, return_report=True)
    assert first.ok and "charge" in next(
        w.fields for w in first.warnings if w.code == "information_loss"
    )
    frame.charge = 2
    frame.project_name = "unused"
    frame.model_chemistry = {"other": "value"}
    frame.pbc = None
    assert frame.format_transform(check, return_report=True) == first
    assert checks.call_count == 1
    frame.charge = 1
    current = frame.format_transform(check, return_report=True)
    assert current.value == first.value and current.warnings != first.warnings
    assert current == frame.format_transform("cp2kinp", return_report=True, **options)
    assert checks.call_count == 2


def test_cp2k_saved_sections_can_replace_a_failed_new_calculation(checks):
    sites = _sites()
    valid = sites.format_transform("cp2kinp", method="PBE", basis_set="DZVP", potential="GTH-PBE")
    control = AutoMemoryParser(valid, parser_detection="cp2kinp")[0]
    checked = sites.check_export("cp2kinp")
    assert not checked.ok and checked.writer_modes == ("quickstep",)
    sites.cp2k_sections = control.cp2k_sections
    result = sites.format_transform(checked, return_report=True)
    assert result.ok and result.writer_modes == ("reuse",)
    assert result == sites.format_transform("cp2kinp", return_report=True)
    sites.cp2k_sections = []
    assert sites.format_transform(checked, return_report=True) == checked
    assert checks.call_count == 3


def test_saved_cp2k_kind_only_tracks_the_fields_used_for_edits(checks, monkeypatch):
    frame = AutoFileParser(Path(__file__).parent / "test_files/cp2kinp/water.inp")[0]
    entry = frame.model_chemistry.basis_sets[0]
    unused = np.arange(100_000)
    _forbid_scan(monkeypatch, unused)
    check = frame.check_export("cp2kinp", strict=True)
    initial = frame.format_transform(check)
    entry.atom_indices.append(72)
    entry.options["annotation"] = unused
    kind = entry.options["kind"]
    entry.options["kind"] = "Missing"
    assert frame.format_transform(check) == initial and checks.call_count == 1
    entry.options["kind"] = kind
    entry.name = "NEW-BASIS"
    changed = frame.format_transform(check)
    assert "NEW-BASIS" in changed and changed == frame.format_transform("cp2kinp")
    entry.options["kind"] = "Missing"
    assert not frame.format_transform(check, return_report=True).ok
    assert checks.call_count == 3


@pytest.mark.parametrize("fallback", [False, True])
def test_lazy_cp2k_sections_select_reuse_and_keep_its_controls(checks, fallback):
    native = AutoFileParser(Path(__file__).parent / "test_files/cp2kinp/water.inp")[0]
    reads = []

    def sections(self):
        reads.append(1)
        return native.cp2k_sections

    class Frame(_Frame):
        if fallback:

            def __getattr__(self, name):
                if name == "cp2k_sections":
                    return sections(self)
                raise AttributeError(name)
        else:
            cp2k_sections = property(sections)

    frame = Frame(
        atoms=native.atoms,
        coords=native.coords,
        cell=native.cell,
        pbc=native.pbc,
        model_chemistry=native.model_chemistry,
        run_type="ENERGY",
    )
    plan = frame.check_export("cp2kinp")
    first = frame.format_transform(plan, return_report=True)
    assert first.writer_modes == ("reuse",) and not first.warnings
    assert "RUN_TYPE ENERGY\n" in first.value
    assert len(reads) == checks.call_count == 1
    frame.run_type = "GEO_OPT"
    assert "RUN_TYPE GEO_OPT" in frame.format_transform(plan)
    frame.model_chemistry.functional = "PADE"
    current = frame.format_transform(plan, return_report=True)
    assert "PADE" in current.value and not current.warnings
    assert len(reads) == checks.call_count == 3
    assert current == frame.format_transform("cp2kinp", return_report=True)
    template = frame.check_export("cp2kinp", structure_only=True)
    assert any("cp2k_sections" in w.fields for w in template.warnings)


def test_cp2k_geometry_template_observes_only_borrowed_controls(checks):
    native = AutoFileParser(Path(__file__).parent / "test_files/cp2kinp/water.inp")[0]
    frame = _Frame(atoms=native.atoms, coords=native.coords, cp2k_sections=native.cp2k_sections)
    saved = frame.cp2k_sections
    evaluation = next(s for s in saved if s.name == "FORCE_EVAL")
    dft = evaluation.section("DFT")
    cell = evaluation.section("SUBSYS").section("CELL")
    plan = frame.check_export("cp2kinp", structure_only=True)
    initial = frame.format_transform(plan, return_report=True)
    assert initial.ok
    dft.section("SCF").records.append(("EPS_DEFAULT", "0.00001"))
    assert frame.format_transform(plan, return_report=True) == initial and checks.call_count == 1
    cell.records[0] = ("ABC", "11", "12", "13")
    changed = frame.format_transform(plan, return_report=True)
    assert changed.ok and initial.value != changed.value
    assert changed == frame.format_transform("cp2kinp", structure_only=True, return_report=True)
    dft.records.append(("CHARGE", "invalid"))
    assert not frame.format_transform(plan, return_report=True).ok
    dft.records.pop()
    assert frame.format_transform(plan, return_report=True) == changed
    saved.append(evaluation)
    assert not frame.format_transform(plan, return_report=True).ok
    saved.pop()
    assert frame.format_transform(plan, return_report=True) == changed
    assert checks.call_count == 6


@pytest.mark.parametrize(
    "options",
    [{"method": "PBE", "basis_set": "DZVP", "potential": "GTH-PBE"}, {"structure_only": True}, {}],
)
def test_cp2k_checks_even_empty_values_with_an_invalid_section_type(checks, options):
    frame = _sites(cp2k_sections=[])
    check = frame.check_export("cp2kinp", **options)
    first = frame.format_transform(check, return_report=True)
    assert first.ok is bool(options)
    frame.cp2k_sections = None
    assert frame.format_transform(check, return_report=True) == first
    assert checks.call_count == 1
    for invalid in ({}, ""):
        frame.cp2k_sections = invalid
        broken = frame.format_transform(check, return_report=True)
        assert not broken.ok and broken != first
        assert broken == frame.format_transform("cp2kinp", return_report=True, **options)
    frame.cp2k_sections = ()
    assert frame.format_transform(check, return_report=True) == first
    assert checks.call_count == 4


@pytest.mark.parametrize("strict", [False, True])
def test_cp2k_shared_controls_ignore_source_offsets_but_keep_real_conflicts(checks, strict):
    text = (Path(__file__).parent / "test_files/cp2kinp/water.inp").read_text()
    frames = [
        AutoMemoryParser(prefix + text, parser_detection="cp2kinp")[0]
        for prefix in ("", "# file header\n\n")
    ]
    common = frames[1].cp2k_sections[0]
    offset = common.start
    assert offset != frames[0].cp2k_sections[0].start
    source = File(frames=frames)
    check = source.check_export("cp2kinp", frame=[0, 1, 0], strict=strict)
    assert check.ok
    first = source.format_transform(check)
    assert first.count("&FORCE_EVAL") == 3 and first.count("&GLOBAL") == 1
    assert common.start == offset
    common.start += 13
    common.records.append(("RUN_TYPE", "GEO_OPT"))
    assert source.format_transform(check) == first and checks.call_count == 1
    common.records.append(("SOMETHING_NEW", "TRUE"))
    failure = source.format_transform(check, return_report=True)
    assert not failure.ok and "shared sections" in failure.failure.message
    assert checks.call_count == 2
    common.records.pop()
    assert source.format_transform(check) == first and checks.call_count == 3


@pytest.mark.parametrize("strict", [False, True])
def test_cp2k_supplied_site_tags_replace_saved_tags_but_preserve_kind_checks(checks, strict):
    frame = AutoFileParser(Path(__file__).parent / "test_files/cp2kinp/water.inp")[0]
    control = next(c for c in frame.cp2k_sections if c.name == "FORCE_EVAL")
    records = control.section("SUBSYS").section("COORD").records
    checked = frame.check_export("cp2kinp", strict=strict)
    first = frame.format_transform(checked)
    records[-1] = ("H", "MOLECULE")
    assert frame.format_transform(checked) == first and checks.call_count == 1
    records.append(("UNIT", "bohr"))
    edited = frame.format_transform(checked)
    assert "UNIT bohr" in edited and checks.call_count == 2
    records.pop(0)
    assert not frame.format_transform(checked, return_report=True).ok
    assert checks.call_count == 3
    records.insert(0, ("O",))
    assert frame.format_transform(checked) == edited and checks.call_count == 4

    inherited = _Frame(atoms=frame.atoms, coords=frame.coords, cp2k_sections=frame.cp2k_sections)
    saved = inherited.check_export("cp2kinp", strict=strict)
    assert "MOLECULE" in inherited.format_transform(saved)
    records[-2] = ("H", "NEW_TAG")
    assert "NEW_TAG" in inherited.format_transform(saved)
    assert checks.call_count == 6
