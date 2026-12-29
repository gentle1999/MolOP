"""Check the five periodic writer declarations against actual frame and file exports."""

from copy import deepcopy
from dataclasses import asdict
from types import SimpleNamespace

import numpy as np
import pytest

from molop import AutoTextParser, PeriodicCell
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_registry import get_writer_requirements, write, write_frame

from .conversion_matrix import _File, _Frame


SITES = {"atom_symbols": ("H", "H"), "coords": [[0.25, 0, 0], [1, 0, 0]]}
BOX = np.diag([5.0, 6.0, 7.0])
XYZ = (True, True, True)
XZ = (True, False, True)
NONE = (False, False, False)
KNOWN = PeriodicCell(vectors=BOX, pbc=XZ)
UNKNOWN = PeriodicCell(vectors=BOX, pbc=None)
DFT = {"method": "PBE", "basis_set": "DZVP-MOLOPT-SR-GTH", "potential": "GTH-PBE"}
TEMPLATE = {"structure_only": True}
VASP = ("poscar", "xdatcar")
CASES = (
    ("poscar", "cell", {}),
    ("xdatcar", "cell", {}),
    ("cp2kinp", "quickstep", DFT),
    ("cp2kinp", "reuse", {}),
    ("cp2kinp", "template", TEMPLATE),
)


@pytest.fixture
def saved():
    """Two different KIND records for one element cannot be rebuilt from atomic numbers."""
    return AutoTextParser("""&GLOBAL
  PROJECT pair
  RUN_TYPE GEO_OPT
&END
&FORCE_EVAL
  METHOD Quickstep
  &DFT
    CHARGE -1
    MULTIPLICITY 2
    UKS TRUE
    &XC
      &XC_FUNCTIONAL PBE
      &END
    &END
  &END
  &SUBSYS
    &CELL
      ABC 5 6 7
      PERIODIC XZ
    &END
    &COORD
      left 0.25 0 0 mol
      right 1 0 0 mol
    &END
    &KIND left
      ELEMENT H
      BASIS_SET DZVP
    &END
    &KIND right
      ELEMENT H
      BASIS_SET TZVP
    &END
  &END
&END
""")[0]


def _mode(target, name):
    return next(mode for mode in get_writer_requirements(target) if mode.name == name)


def _roundtrip(target, name, frame, **options):
    file = _File(frames=[frame])
    text = write_frame(target, frame, **options)
    assert write(target, file, **options) == text
    for source in (frame, file):
        check = source.check_export(target, **options)
        result = source.format_transform(target, return_report=True, **options)
        assert check.ok and result.ok, (check.failure, result.failure)
        assert check.value is None and result.value == text
        assert result.warnings == check.warnings
        assert result.writer_requirements == check.writer_requirements == (_mode(target, name),)
    parsed = AutoTextParser(text)
    assert parsed.source_format == target
    restored = parsed[0]
    assert restored.atoms == [1, 1]
    np.testing.assert_allclose(restored.coords.m_as("angstrom"), SITES["coords"], atol=1e-14)
    return restored


def _losses(frame, target, **options):
    report = frame.check_export(target, **options)
    assert report.ok, report.failure
    return {k for w in report.warnings if w.code == "information_loss" for k in w.fields}


def _missing(frame, target, expected, **options):
    with pytest.raises(MissingExportData) as error:
        write_frame(target, frame, **options)
    assert error.value.fields == expected
    for source in (frame, _File(frames=[frame])):
        check = source.check_export(target, **options)
        assert not check.ok and check.missing == expected
        assert source.format_transform(target, return_report=True, **options) == check


@pytest.mark.parametrize("target,name,options", CASES)
def test_minimum_and_omitting_each_optional_periodic_attribute(target, name, options, saved):
    mode = _mode(target, name)
    data = SITES.copy()
    if name in {"quickstep", "cell"}:
        data["cell"] = KNOWN
    if name == "reuse":
        data["cp2k_sections"] = saved.cp2k_sections
    optional = {
        "comments": "pair",
        "coordinate_mode": "cartesian",
        "selective_dynamics": [XYZ, XZ],
        "configuration_index": 7,
        "frame_id": 6,
        "cell": BOX,
        "pbc": XZ,
        "charge": -1 if name == "reuse" else 0,
        "multiplicity": 2 if name == "reuse" else 1,
        "kind_labels": ["left", "right"],
        "coordinate_suffixes": [("mol",), ("mol",)],
        "run_type": "GEO_OPT",
        "project_name": "pair",
        "model_chemistry": saved.model_chemistry,
    }
    names = {p.partition(".")[0] for field in mode.optional for p in field.attributes}
    assert names and names <= optional.keys()
    assert not mode.missing_fields(data, options) and not mode.missing_args(options)
    _roundtrip(target, name, _Frame(**data), **options)
    for omitted in sorted(names):
        frame = _Frame(**data, **{k: optional[k] for k in names - {omitted}})
        assert frame.check_export(target, **options).ok, omitted
        assert write_frame(target, frame, **options).strip()
    for attr, missing in (("atom_symbols", "atoms"), ("coords", "coords")):
        reduced = {key: value for key, value in data.items() if key != attr}
        assert mode.missing_fields(reduced, options) == (missing,)
        _missing(_Frame(**reduced), target, (missing,), **options)


@pytest.mark.parametrize("target", VASP)
def test_vasp_explicit_cell_and_title_fallback(target):
    frame = _Frame(**SITES, comments=SimpleNamespace(first_text=lambda *, kind: None))
    mode = _mode(target, "cell")
    assert mode.missing_fields(vars(frame)) == ("cell",)
    _missing(frame, target, ("cell",))
    assert not mode.missing_fields(vars(frame), {"cell": KNOWN})
    restored = _roundtrip(target, "cell", frame, cell=KNOWN)
    assert restored.comments.first_text(kind="title") == "MolOP"
    assert restored.pbc == XYZ and "pbc" in _losses(frame, target, cell=KNOWN)
    np.testing.assert_allclose(restored.cell.m_as("angstrom"), BOX)


@pytest.mark.parametrize("target", VASP)
def test_vasp_title_and_coordinate_mode_are_independent(target):
    mode = _mode(target, "cell")
    metadata = next(item for item in mode.optional if item.name == "metadata")
    assert metadata.argument_groups == (("coordinate_mode",), ("title",))
    frame = _Frame(**SITES, cell=BOX)
    title = _roundtrip(target, "cell", frame, title="Pair")
    assert title.comments.first_text(kind="title") == "Pair" and title.coordinate_mode == "direct"
    cart = _roundtrip(target, "cell", frame, coordinate_mode="cartesian")
    assert cart.coordinate_mode == "cartesian" and cart.comments.first_text(kind="title") == "MolOP"


@pytest.mark.parametrize(
    "data,overrides,axes",
    [
        ({}, {}, None),
        ({"cell": BOX}, {}, None),
        ({"cell": KNOWN}, {}, XZ),
        ({"cell": UNKNOWN}, {}, None),
        ({"cell": UNKNOWN, "pbc": XZ}, {}, XZ),
        ({"cell": BOX, "pbc": NONE}, {}, NONE),
        ({}, {"cell": BOX}, XYZ),
        ({}, {"cell": KNOWN}, XZ),
        ({}, {"cell": UNKNOWN}, None),
        ({"cell": KNOWN}, {"cell": 2 * BOX}, XZ),
        ({"cell": UNKNOWN}, {"cell": 2 * BOX}, None),
        ({"cell": BOX, "pbc": None}, {"cell": 2 * BOX}, None),
        ({"cell": UNKNOWN}, {"cell": KNOWN}, XZ),
        ({"cell": BOX, "pbc": XZ}, {"cell": UNKNOWN}, None),
        ({"cell": KNOWN}, {"cell": UNKNOWN, "pbc": NONE}, NONE),
        ({"cell": KNOWN}, {"pbc": XYZ}, XYZ),
    ],
)
def test_quickstep_declaration_and_renderer_resolve_the_same_cell_axes(data, overrides, axes):
    mode = _mode("cp2kinp", "quickstep")
    frame = _Frame(**SITES, **data)
    options = {**DFT, **overrides}
    expected = ()
    if axes is None:
        expected = ("pbc",) if data or overrides else ("cell",)
    assert mode.missing_fields(vars(frame), options) == expected
    if isinstance(data.get("cell"), PeriodicCell):
        cell = data["cell"]
        flat = {**vars(frame), "cell": cell.vectors, "cell.pbc": cell.pbc}
        assert mode.missing_fields(flat, options) == expected
    if expected:
        _missing(frame, "cp2kinp", expected, **options)
    else:
        restored = _roundtrip("cp2kinp", "quickstep", frame, **options)
        assert restored.pbc == axes
        cell = options.get("cell", data.get("cell"))
        np.testing.assert_allclose(
            restored.cell.m_as("angstrom"),
            cell.vectors.m_as("angstrom") if isinstance(cell, PeriodicCell) else cell,
        )


@pytest.mark.parametrize("absent", DFT)
def test_quickstep_requires_the_declared_calculation_options(absent):
    frame = _Frame(**SITES, cell=KNOWN)
    options = {name: value for name, value in DFT.items() if name != absent}
    assert _mode("cp2kinp", "quickstep").missing_args(options) == (absent,)
    _missing(frame, "cp2kinp", (absent,), **options)


@pytest.mark.parametrize("labels", [None, []])
@pytest.mark.parametrize("serialized", [False, True])
def test_saved_sections_supply_missing_controls_and_kind_labels(saved, labels, serialized):
    controls = (
        [asdict(section) for section in saved.cp2k_sections] if serialized else saved.cp2k_sections
    )
    before = deepcopy(controls)
    frame = _Frame(
        **SITES, cp2k_sections=controls, kind_labels=labels, run_type=None, project_name=None
    )
    assert _mode("cp2kinp", "reuse").missing_fields(SITES) == ("cp2k_sections",)
    assert not _mode("cp2kinp", "reuse").missing_fields(vars(frame))
    restored = _roundtrip("cp2kinp", "reuse", frame)
    assert (restored.project_name, restored.run_type) == ("pair", "GEO_OPT")
    assert restored.model_chemistry.functional == "PBE"
    assert (restored.charge, restored.multiplicity, restored.pbc) == (-1, 2, XZ)
    assert restored.kind_labels == ["left", "right"]
    assert restored.coordinate_suffixes == saved.coordinate_suffixes == [("mol",), ("mol",)]
    template = _roundtrip("cp2kinp", "template", frame, **TEMPLATE)
    assert template.kind_labels == restored.kind_labels and template.pbc == XZ
    assert template.coordinate_suffixes == saved.coordinate_suffixes
    assert {"cp2k_sections", "run_type"} <= _losses(frame, "cp2kinp", **TEMPLATE)
    assert controls == before and frame.run_type is None and frame.kind_labels is labels


@pytest.mark.parametrize("suffixes", [None, [], [("fragment1",), ("fragment2",)]])
def test_cp2k_suffixes_can_be_restored_edited_or_explicitly_cleared(saved, suffixes):
    frame = _Frame(**SITES, cp2k_sections=saved.cp2k_sections, coordinate_suffixes=suffixes)
    restored = _roundtrip("cp2kinp", "reuse", frame)
    assert restored.coordinate_suffixes == (
        saved.coordinate_suffixes if suffixes is None else suffixes
    )
    assert frame.coordinate_suffixes is suffixes


@pytest.mark.parametrize(
    "key,value", [("charge", -1), ("multiplicity", 2), ("cell", BOX), ("pbc", XZ)]
)
def test_explicit_unknowns_are_not_recovered_from_saved_controls(saved, key, value):
    frame = _Frame(**SITES, cp2k_sections=saved.cp2k_sections, **{key: None})
    _missing(frame, "cp2kinp", (key,))
    restored = _roundtrip("cp2kinp", "reuse", frame, **{key: value})
    assert (restored.charge, restored.multiplicity, restored.pbc) == (-1, 2, XZ)
    np.testing.assert_allclose(restored.cell.m_as("angstrom"), BOX)
    assert getattr(frame, key) is None


def test_incomplete_cp2k_sections_do_not_silently_create_a_different_job(saved):
    frame = _Frame(
        **SITES, cp2k_sections=[s for s in saved.cp2k_sections if s.name != "FORCE_EVAL"]
    )
    assert frame.cp2k_sections
    with pytest.raises(MissingExportData, match="FORCE_EVAL"):
        write_frame("cp2kinp", frame)
    report = frame.check_export("cp2kinp")
    assert report.missing == ("cp2k_sections",) and "FORCE_EVAL" in report.failure.message


def test_unknown_template_axes_are_distinct_from_a_missing_cell():
    frame = _Frame(**SITES, cell=UNKNOWN, pbc=XZ)
    original = _roundtrip("cp2kinp", "template", frame, **TEMPLATE)
    assert original.pbc == XZ and "pbc" not in _losses(frame, "cp2kinp", **TEMPLATE)
    options = {**TEMPLATE, "cell": UNKNOWN}
    replaced = _roundtrip("cp2kinp", "template", frame, **options)
    assert replaced.pbc == XYZ and "pbc" in _losses(frame, "cp2kinp", **options)
    assert "default_periodicity" in {
        w.code for w in frame.check_export("cp2kinp", **options).warnings
    }
    supplied = _roundtrip("cp2kinp", "template", frame, pbc=NONE, **options)
    assert supplied.pbc == NONE


@pytest.mark.parametrize("target,name,options", CASES)
def test_replacing_invalid_source_boundaries_does_not_fail_diagnostics(
    target, name, options, saved
):
    frame = _Frame(**SITES, cell=[[1, 2]], pbc="XYZ")
    if name == "reuse":
        frame.cp2k_sections = saved.cp2k_sections
    replacement = {"cell": BOX} if target in VASP else {"cell": BOX, "pbc": XZ}
    restored = _roundtrip(target, name, frame, **replacement, **options)
    np.testing.assert_allclose(restored.cell.m_as("angstrom"), BOX)
    assert restored.pbc == (XYZ if target in VASP else XZ)
    assert {"cell", "pbc"} <= _losses(frame, target, **replacement, **options)
    assert frame.cell == [[1, 2]] and frame.pbc == "XYZ"


@pytest.mark.parametrize("target,name,options", CASES)
def test_unselected_or_irrelevant_periodic_site_data_is_never_loaded(target, name, options, saved):
    class SparseFrame(_Frame):
        def __getattr__(self, name):
            if name in skipped:
                raise AssertionError(f"Unexpected read of {name}")
            raise AttributeError(name)

    skipped = {"kind_labels"} if target in VASP else {"selective_dynamics"}
    if target == "xdatcar":
        skipped.add("selective_dynamics")
    frame = SparseFrame(**SITES, cell=KNOWN)
    if name == "reuse":
        frame.cp2k_sections = saved.cp2k_sections
    _roundtrip(target, name, frame, **options)
    # A full replacement supplies both vectors and axes. Reading either
    # discarded property can unnecessarily load an external geometry.
    del frame.cell
    skipped.update(("cell", "pbc"))
    _roundtrip(target, name, frame, cell=KNOWN, **options)


@pytest.mark.parametrize("target", VASP)
def test_only_selected_vasp_columns_are_validated(target):
    frame = _Frame(**SITES, cell=KNOWN, kind_labels=["one_label"], periodic_bonds=np.ones((2, 3)))
    _roundtrip(target, "cell", frame)
    assert {"kind_labels", "periodic_bonds"} <= _losses(frame, target)
    frame.selective_dynamics = [XZ]
    if target == "xdatcar":
        _roundtrip(target, "cell", frame)
        frame.configuration_index = 7
        _roundtrip(target, "cell", frame, include_selective_dynamics=False)
        assert "selective_dynamics" in _losses(frame, target, include_selective_dynamics=False)
    with pytest.raises(ValueError, match="selective"):
        write_frame(target, frame)
    assert frame.check_export(target).failure.code == "writer_error"


@pytest.mark.parametrize("target", VASP)
@pytest.mark.parametrize(
    "name,value",
    [
        ("kind_labels", 1),
        ("kind_labels", np.array([["left", "a"], ["right", "b"]])),
        ("coordinate_suffixes", np.array(0)),
        ("coordinate_suffixes", np.array([["mol", "a"], ["mol", "b"]])),
    ],
)
def test_vasp_reports_unused_cp2k_metadata_without_validating_it(target, name, value):
    frame = _Frame(**SITES, cell=KNOWN, **{name: value})
    _roundtrip(target, "cell", frame)
    assert name in _losses(frame, target)


@pytest.mark.parametrize(
    "name,options", [("quickstep", DFT), ("reuse", {}), ("template", TEMPLATE)]
)
def test_cp2k_ignores_selective_dynamics_but_requires_one_kind_per_site(name, options, saved):
    frame = _Frame(**SITES, cell=KNOWN, selective_dynamics=[XZ])
    if name == "reuse":
        frame.cp2k_sections = saved.cp2k_sections
    _roundtrip("cp2kinp", name, frame, **options)
    assert "selective_dynamics" in _losses(frame, "cp2kinp", **options)
    frame.kind_labels = ["left"]
    with pytest.raises(ValueError, match="kind"):
        write_frame("cp2kinp", frame, **options)
    assert frame.check_export("cp2kinp", **options).failure.code == "writer_error"
