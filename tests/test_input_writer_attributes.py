"""Molecular writers use the selected structure and target-specific input records."""

from types import SimpleNamespace

import numpy as np
import pytest
from _helpers_export import Frame

from molop import AutoMemoryParser
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_registry import write, write_frame


TARGETS = ("gjf", "orcainp", "qcheminp", "psi4inp")
REQUEST = {"method": "HF", "basis_set": "sto-3g"}
ION = {"charge": 1, "multiplicity": 2}
INPUTS = {
    "gjf": "%mem=1GB\n#p HF/sto-3g Opt\n\nion\n\n1 2\nH 0 0 0\nH 0 0 0.74\n\n",
    "orcainp": "! HF STO-3G Opt\n%pal nprocs 2 end\n* xyz 1 2\nH 0 0 0\nH 0 0 0.74\n*\n",
    "qcheminp": "$molecule\n1 2\nH 0 0 0\nH 0 0 0.74\n$end\n$rem\njobtype opt\nmethod HF\nbasis STO-3G\n$end\n",
    "psi4inp": 'molecule h2 {\n1 2\nH 0 0 0\nH 0 0 0.74\n}\nset basis sto-3g\noptimize("hf")\n',
}
RECORDS = {
    "gjf": ("molecule_specifications", "route_section", "link0_commands"),
    "orcainp": ("geometry", "keyword_lines", "blocks"),
    "qcheminp": ("input_geometry", "rem"),
    "psi4inp": ("input_geometry", "psi4_options", "drivers"),
}


def _attributes(**kwargs):
    return SimpleNamespace(atoms=(1, 1), coords=[[0.0, 0.0, 0.0], [0.0, 0.0, 0.74]], **kwargs)


def _read(text, target):
    return AutoMemoryParser(text, parser_detection=target)[0]


def _check_ion(text, target):
    frame = _read(text, target)
    assert frame.atoms == [1, 1]
    np.testing.assert_allclose(frame.coords.m_as("angstrom"), [[0, 0, 0], [0, 0, 0.74]])
    assert (frame.charge, frame.multiplicity) == (1, 2)
    return frame


@pytest.mark.parametrize("target", TARGETS)
def test_unrelated_data_is_not_accessed_or_serialized(target):
    class Molecule:
        atoms = (1, 1)
        coords = np.array([[0, 0, 0], [0, 0, 0.74]])
        charge = 1
        multiplicity = 2

        def model_dump(self, **kwargs):
            pytest.fail("Requested a complete source dump")

        @property
        def wavefunction(self):
            pytest.fail("An input writer does not need MO coefficients")

        @property
        def grid(self):
            pytest.fail("An input writer does not need a volume grid")

    source = Molecule()
    _check_ion(write_frame(target, source, **REQUEST), target)
    _check_ion(write(target, SimpleNamespace(frames=[source]), **REQUEST), target)


@pytest.mark.parametrize("target", TARGETS)
@pytest.mark.parametrize("as_dict", [False, True])
def test_writer_accepts_native_records_without_source_metadata(target, as_dict):
    original = _read(INPUTS[target], target)
    records = original.model_dump(round_trip=True) if as_dict else vars(original)
    # Include only the target records. The native molecule supplies the
    # coordinates and spin state independently of the common frame fields.
    source = SimpleNamespace(
        qm_software="unrelated",
        source_format="unknown",
        keywords="unrelated keywords",
        **{name: records[name] for name in RECORDS[target]},
    )
    text = write_frame(target, source)
    result = _check_ion(text, target)
    assert [t.task_type for t in result.task_requests] == ["opt"]
    assert "unrelated" not in text
    if target == "orcainp":
        assert "%pal nprocs 2 end" in text
    if target == "gjf":
        assert "%mem=1GB" in text


@pytest.mark.parametrize("target", TARGETS)
@pytest.mark.parametrize(
    "state", [{}, {"charge": None}, {"multiplicity": None}, dict.fromkeys(ION)]
)
def test_writer_explicit_state_supplies_unknown_values(target, state):
    source = _attributes(**state)
    _check_ion(write_frame(target, source, **REQUEST, **ION), target)
    _check_ion(write(target, SimpleNamespace(frames=[source]), **REQUEST, **ION), target)
    assert not set(ION).intersection(k for k, v in vars(source).items() if v is not None)


@pytest.mark.parametrize("target", TARGETS)
def test_writer_missing_state_gives_precise_diagnostic(target):
    source = _attributes(charge=None, multiplicity=None)
    with pytest.raises(MissingExportData) as error:
        write_frame(target, source, **REQUEST, charge=1)
    assert error.value.fields == ("multiplicity",)


@pytest.mark.parametrize("target", TARGETS)
@pytest.mark.parametrize("missing", ["atoms", "coords"])
def test_partial_cartesian_geometry_has_a_missing_field_report(target, missing):
    source = Frame(**vars(_attributes(**ION)))
    delattr(source, missing)
    check = source.check_export(target, **REQUEST)
    report = source.format_transform(target, return_report=True, **REQUEST)
    assert not check.ok and check.failure == report.failure
    assert check.failure.code == "missing_data"
    assert check.missing == (missing,)


@pytest.mark.parametrize(
    ("target", "keys"),
    [
        ("gjf", ("total_charge", "spin_multiplicity")),
        ("orcainp", ("charge", "multiplicity")),
        ("qcheminp", ("state",)),
    ],
)
def test_native_record_without_required_state_uses_explicit_values_only(target, keys):
    name = RECORDS[target][0]
    raw = _read(INPUTS[target], target).model_dump(round_trip=True)[name]
    for key in keys:
        del raw[key]
    source = SimpleNamespace(**{name: raw})
    with pytest.raises(MissingExportData) as error:
        write_frame(target, source, **REQUEST)
    assert error.value.fields == ("charge", "multiplicity")
    _check_ion(write_frame(target, source, **REQUEST, **ION), target)
    source.charge, source.multiplicity = 1, 2
    _check_ion(write_frame(target, source, **REQUEST), target)
    assert not set(keys).intersection(raw)


@pytest.mark.parametrize("target", TARGETS)
def test_native_state_alone_can_supply_spin_and_charge_for_cartesian_atoms(target):
    state = {
        "gjf": {"total_charge": 1, "spin_multiplicity": 2},
        "orcainp": ION,
        "qcheminp": {"dialect": target, "state": (1, 2)},
        "psi4inp": {"dialect": target, "state": (1, 2)},
    }
    source = _attributes(**{RECORDS[target][0]: state[target]})
    _check_ion(write_frame(target, source, **REQUEST), target)


@pytest.mark.parametrize("spec", [" ", {}])
def test_empty_gaussian_record_does_not_supply_an_implicit_state(spec):
    source = _attributes(molecule_specifications=spec)
    with pytest.raises(MissingExportData) as error:
        write_frame("gjf", source)
    assert error.value.fields == ("charge", "multiplicity")
    _check_ion(write_frame("gjf", source, **REQUEST, **ION), "gjf")


@pytest.mark.parametrize("target", TARGETS)
def test_native_state_is_not_replaced_by_defaults_before_rendering(target):
    original = _read(INPUTS[target], target)
    source = original.model_copy(update={"charge": None, "multiplicity": None})
    _check_ion(source.format_transform(target), target)
    neutral = source.format_transform(target, charge=0, multiplicity=1)
    frame = _read(neutral, target)
    assert (frame.charge, frame.multiplicity) == (0, 1)
    assert source.charge is None and source.multiplicity is None
    _check_ion(original.format_transform(target), target)


@pytest.mark.parametrize("target", TARGETS)
def test_native_requests_work_with_plain_cartesian_geometry(target):
    original = _read(INPUTS[target], target)
    records = {
        name: getattr(original, name)
        for name in RECORDS[target]
        if name not in {"molecule_specifications", "geometry", "input_geometry"}
    }
    source = _attributes(**records, **ION)
    result = _check_ion(write_frame(target, source), target)
    assert [t.task_type for t in result.task_requests] == ["opt"]
    fresh = _check_ion(write_frame(target, source, **REQUEST), target)
    assert [t.task_type for t in fresh.task_requests] == ["sp"]


@pytest.mark.parametrize("software", ["", "unrelated"])
def test_generic_keywords_are_not_portable_input_syntax(software):
    source = _attributes(**ION, qm_software=software, keywords="! B3LYP def2-SVP")
    assert write_frame("gjf", source).startswith("#\n")
    source.keywords = "#p B3LYP/Def2SVP"
    with pytest.raises(MissingExportData) as error:
        write_frame("orcainp", source)
    assert error.value.fields == ("keywords",)


@pytest.mark.parametrize(
    ("target", "fields"),
    [("qcheminp", {"rem": {"SCF_CONVERGENCE": "8"}}), ("psi4inp", {"psi4_options": {}})],
)
def test_settings_alone_cannot_supply_missing_calculation(target, fields):
    with pytest.raises(MissingExportData) as error:
        write_frame(target, _attributes(**ION, **fields))
    assert error.value.fields == ("method", "basis_set")


@pytest.mark.parametrize(
    ("target", "original", "marker"),
    [
        ("gjf", "%chk=ref.chk\n#p HF/STO-3G Geom=AllCheck\n\n", "Geom=AllCheck"),
        ("orcainp", "! HF STO-3G\n* xyzfile 1 2 ion.xyz\n", "xyzfile 1 2 ion.xyz"),
        (
            "qcheminp",
            INPUTS["qcheminp"].replace("1 2\nH 0 0 0\nH 0 0 0.74", "READ ion.xyz"),
            "READ ion.xyz",
        ),
    ],
)
def test_native_references_can_roundtrip_without_fabricating_coordinates(target, original, marker):
    frame = _read(original, target)
    records = {name: getattr(frame, name) for name in RECORDS[target]}
    for partial in ({}, {"atoms": [1]}, {"coords": [[0, 0, 0]]}):
        output = write_frame(target, SimpleNamespace(**records, **partial))
        assert marker in output
        assert _read(output, target).atoms == []


def test_empty_orca_geometry_is_not_an_explicit_template():
    source = SimpleNamespace(geometry={"items": [], **ION})
    with pytest.raises(MissingExportData) as error:
        write_frame("orcainp", source, **REQUEST)
    assert error.value.fields == ("coords",)
    template = _read("! HF\n* xyz 1 2\n... (coordinates)\n*\n", "orcainp")
    source.geometry = template.geometry
    assert "\n...\n*" in write_frame("orcainp", source, **REQUEST)


@pytest.mark.parametrize("route", ["# HF Geom=AllCheck", "# HF Geom=(AllCheck,ModRedundant)"])
def test_allcheck_can_inherit_the_complete_state_even_when_atoms_are_available(route):
    source = _attributes()
    for kwargs in ({"route_section": route}, {"route": route}):
        text = write_frame("gjf", source, chk="ref.chk", **kwargs)
        assert text.strip().splitlines() == ["%chk=ref.chk", route]
    with pytest.raises(MissingExportData) as error:
        write_frame("gjf", source, route_section="#p HF Geom=Check")
    assert error.value.fields == ("charge", "multiplicity")


@pytest.mark.parametrize("mode", ["Check", "Checkpoint"])
def test_checkpoint_geometry_keeps_the_selected_state_without_inline_positions(mode):
    opts = {"route_section": f"#p HF Geom={mode}", "chk": "ref.chk"}
    source = SimpleNamespace(**ION)
    text = write_frame("gjf", source, **opts)
    assert text.endswith("\n1 2\n\n")
    assert _read(text, "gjf").atoms == []
    assert write_frame("gjf", source, **opts, charge=0, multiplicity=1).endswith("\n0 1\n\n")
    with pytest.raises(MissingExportData) as error:
        write_frame("gjf", SimpleNamespace(), **opts)
    assert error.value.fields == ("charge", "multiplicity")
    raw = SimpleNamespace(qm_software="Gaussian", keywords=opts["route_section"])
    with pytest.raises(MissingExportData, match="charge, multiplicity"):
        write_frame("gjf", raw)


def test_read_reference_requires_both_state_values_when_explicitly_overridden():
    source = SimpleNamespace(
        input_geometry={"dialect": "qcheminp", "read": ""},
        rem={"method": "HF", "basis": "STO-3G"},
    )
    assert "$molecule\nREAD\n$end" in write_frame("qcheminp", source)
    with pytest.raises(MissingExportData) as error:
        write_frame("qcheminp", source, charge=1)
    assert error.value.fields == ("multiplicity",)
    assert "\n1 2\nREAD\n" in write_frame("qcheminp", source, **ION)
    with pytest.raises(ValueError, match="special centers or fragments"):
        write_frame("gjf", source, **REQUEST)


@pytest.mark.parametrize(
    ("source", "target", "options"),
    [
        ("gjf", "orcainp", {"keywords": "HF STO-3G"}),
        ("orcainp", "gjf", {}),
        ("orcainp", "gjf", {"route_section": "#p HF/STO-3G"}),
    ],
)
def test_native_keyword_options_cannot_silently_discard_ghost_centers(source, target, options):
    ghost = "H-Bq" if source == "gjf" else "H :"
    frame = _read(INPUTS[source].replace("H 0 0 0.74", ghost + " 0 0 0.74"), source)
    with pytest.raises(ValueError, match="special centers"):
        write_frame(target, frame, **options)
    if target == "gjf":
        assert "Geom=AllCheck" in write_frame(target, frame, route_section="#p HF Geom=AllCheck")
        replaced = write_frame(target, frame, molecule_specifications="0 1\nHe 0 0 0")
        assert _read(replaced, "gjf").atoms == [2]
