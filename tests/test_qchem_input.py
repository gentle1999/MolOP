"""Q-Chem inputs keep job boundaries and unresolved dependencies explicit."""

import re
from pathlib import Path

import numpy as np
import pytest

from molop import AutoFileParser, AutoMemoryParser
from molop.io.codec_exceptions import FormatMismatchError, ParseError


DATA = Path(__file__).parent / "test_files" / "qcheminp"
WATER = DATA / "water.in"
SOLVENT = DATA / "solvent.qcin"
FSM = DATA / "umbrella.inp"


@pytest.mark.parametrize("path", sorted((DATA.parent / "qchem").glob("*out")), ids=lambda p: p.name)
def test_input_matches_requests_in_qchem_output(path):
    echo = re.search(
        r"(?mis)^\s*User input:\s*\n\s*-{12,}\n(.*?)^\s*-{12,}", path.read_text(encoding="utf-8")
    )
    assert echo
    first = AutoMemoryParser(echo[1])[0]
    frame = AutoMemoryParser(first.format_transform("qcheminp"))[0]
    reference = AutoFileParser(path)[0]
    assert frame.task_requests == reference.task_requests
    assert frame.excited_state_requests == reference.excited_state_requests
    assert frame.model_chemistry.method == reference.model_chemistry.method
    if frame.input_geometry.read is None:
        assert frame.atoms == reference.atoms
        assert (frame.charge, frame.multiplicity) == (reference.charge, reference.multiplicity)
    if frame.task_requests[0].scan:
        # The first output is already on the grid. The input still holds the starting geometry.
        assert reference.path_point.values[0] == frame.task_requests[0].scan_coordinates[0].start
        assert not np.allclose(frame.coords.m, reference.coords.m)


def _job(molecule="0 1\nH 0 0 0\nH 0 0 1", rem="method HF\nbasis sto-3g"):
    return f"$molecule\n{molecule}\n$end\n$rem\n{rem}\n$end\n"


@pytest.mark.parametrize("path", [WATER, SOLVENT, FSM])
def test_qchem_input_roundtrip(path):
    disk = AutoFileParser(path)
    text = disk.format_transform("qcheminp", frame="all")
    for job in (
        disk,
        AutoMemoryParser(text),
        AutoMemoryParser(path.read_bytes().replace(b"\n", b"\r\n")),
    ):
        assert job.source_format == "qcheminp" and job.qm_software == "Q-Chem"
        assert len(job) == len(disk)
        for before, after in zip(disk, job, strict=True):
            assert after.atoms == before.atoms
            assert (after.charge, after.multiplicity) == (before.charge, before.multiplicity)
            np.testing.assert_allclose(
                after.coords.m_as("angstrom"), before.coords.m_as("angstrom"), atol=1e-9
            )
            assert after.rem == before.rem
            assert after.sections == before.sections
            assert after.task_requests == before.task_requests
            assert after.model_chemistry.method == before.model_chemistry.method
            assert after.basis_set == before.basis_set
    assert disk.format_transform("qcheminp") == disk[-1].format_transform("qcheminp")
    assert disk.format_transform("qcheminp", frame="all", embed_in_one_file=False) == [
        f.format_transform("qcheminp") for f in disk
    ]


def test_qchem_batch_read_is_a_reference():
    job = AutoFileParser(WATER, capture_source_evidence=True)
    first, second = job
    assert first.coordinate_source == "observed"
    assert first.atoms == [8, 1, 1]
    assert first.model_chemistry.functional == "B3LYP"
    assert first.resource_request.memory.m_as("MB") == pytest.approx(2000)
    assert first.sections["comment"].startswith("Water")
    assert first.task_requests[0].task_type == "opt"
    assert second.task_requests[0].task_type == "freq"
    assert second.rem["scf_guess"] == "READ"
    assert second.input_geometry.read == ""
    assert second.atoms == [] and second.coords.shape == (0, 3)
    assert "coords" in second.check_export("xyz").missing
    second.charge = -1
    second.multiplicity = 2
    assert "-1 2\nREAD" in second.format_transform("qcheminp")
    assert second.input_geometry.state is None
    text = first.format_transform(
        "qcheminp", method="HF", basis_set="cc-pVDZ", task="opt+freq", charge=1, multiplicity=2
    )
    assert text.count("@@@") == 1 and text.count("READ") == 1
    assert "MEM_TOTAL" not in text and "$comment" not in text
    tail = AutoMemoryParser(text + "@@@\n" + _job("read ! no geometry"), only_last_frame=True)
    assert len(tail) == 1 and not tail[0].atoms
    assert (tail[0].charge, tail[0].multiplicity) == (1, 2)
    assert first.charge == 0 and first.rem["method"] == "B3LYP"


@pytest.mark.parametrize("banner", ["Welcome to Q-Chem", "Q-Chem, Inc.", "User input:"])
def test_qchem_banner_in_comment_is_not_an_output_echo(banner):
    text = f"$COMMENT\n{banner}\n$END\n" + _job()
    source = AutoMemoryParser(text, parser_detection="qcheminp")
    assert source[0].sections["comment"] == banner
    assert (
        AutoMemoryParser(source.format_transform("qcheminp"), parser_detection="qcheminp")[
            0
        ].sections["comment"]
        == banner
    )
    with pytest.raises(FormatMismatchError):
        AutoMemoryParser(banner + "\n" + text, parser_detection="qcheminp")


def test_qchem_read_external_path_does_not_load_it(tmp_path):
    external = tmp_path / "H2.xyz"
    external.write_text("2\nH2\nH 0 0 0\nH 0 0 1\n", encoding="utf-8")
    frame = AutoMemoryParser(_job(f"-1 2\nread {external}"))[0]
    assert (frame.charge, frame.multiplicity) == (-1, 2)
    assert frame.input_geometry.read == str(external) and not frame.atoms
    assert f"-1 2\nREAD {external}" in frame.format_transform("qcheminp")
    assert not frame.check_export("psi4inp", method="HF", basis_set="sto-3g").ok


def test_qchem_zmatrix_solvent_excitation_and_coordinate_edits():
    frame = AutoFileParser(SOLVENT, capture_source_evidence=True)[0]
    assert frame.coordinate_source == "derived"
    assert frame.rem["jobtype"] == "SP"
    assert (
        frame.basis_set == "6-31G*" and frame.model_chemistry.auxiliary_basis_set == "rimp2-cc-pVDZ"
    )
    assert frame.solvent.solvent_model == "CPCM" and frame.solvent.solvent_epsilon == 78.4
    (excitation,) = frame.excited_state_requests
    assert (excitation.family, excitation.nroots, excitation.root) == ("TDDFT", 3, 2)
    assert excitation.singlets and not excitation.triplets and "tda" in excitation.properties
    assert frame.task_requests[0].target_state == 2
    a, b, c = frame.coords.m_as("angstrom")
    assert np.linalg.norm(a - b) == pytest.approx(0.96)
    assert (b - a) @ (c - a) == pytest.approx(0.96**2 * np.cos(np.deg2rad(104.5)))
    assert "H 1 r 2 a" in frame.format_transform("qcheminp")
    frame.coords.m[0, 2] = 1.23
    changed = frame.format_transform(
        "qcheminp", rem={"RPA": 2}, sections={"$solvent": "Dielectric 20"}
    )
    assert "r =" not in changed
    edited = AutoMemoryParser(changed)[0]
    np.testing.assert_allclose(edited.coords.m, frame.coords.m, atol=1e-9)
    assert edited.solvent.solvent_epsilon == 20
    assert edited.excited_state_requests[0].options["rpa"] == 2
    assert "rpa" not in frame.rem and frame.solvent.solvent_epsilon == 78.4


def test_qchem_fsm_endpoints_and_validation():
    text = FSM.read_text(encoding="utf-8")
    job = AutoMemoryParser(text.replace("****", "  **** ! product"))
    first = job[0]
    assert first.task_requests[0].transition_state
    assert first.task_requests[0].options["fsm_nnode"] == "7"
    np.testing.assert_allclose(first.product_coords.m[:, 2], -first.coords.m[:, 2])
    restored = AutoMemoryParser(job.format_transform("qcheminp"))[0]
    np.testing.assert_allclose(restored.product_coords.m, first.product_coords.m)
    report = first.format_transform(
        "qcheminp", method="HF", basis_set="cc-pVDZ", return_report=True
    )
    assert "****" not in report.value
    assert any("product_coords" in w.fields for w in report.warnings)
    for invalid in (
        text.replace("****\nN", "****\nC"),
        text.replace("fsm\n", "sp\n"),
        text.split("****")[0] + "$end\n$rem\njobtype fsm\n$end",
    ):
        with pytest.raises(ParseError):
            AutoMemoryParser(invalid)


def test_qchem_rem_and_optional_sections():
    frame = AutoMemoryParser("2\nhydrogen\nH 0 0 0\nH 0 0 1\n")[0]
    rem = {
        "job_type": "pes_scan",
        "exchange": "HF",
        "correlation": "MP2",
        "basis": "cc-pVDZ",
        "frozen_scan": True,
        "input_bohr": True,
    }
    inp = frame.format_transform(
        "qcheminp",
        rem=rem,
        sections={"scan": "stre 1 2 0.7 1.5 0.1", "comment": "literal\n@@@\ntext"},
    )
    job = AutoMemoryParser(inp)
    task = job.calculation.input.task_requests[0]
    assert job[0].input_geometry.unit == "bohr"
    np.testing.assert_allclose(job[0].coords.m, frame.coords.m, atol=1e-9)
    assert job[0].model_chemistry.method == "MP2"
    assert task.task_type == "scan" and task.derivative_order == 0
    (coordinate,) = task.scan_coordinates
    assert coordinate.atom_indices == (0, 1)
    assert coordinate.increment.m_as("angstrom") == 0.1
    irc = job.format_transform(
        "qcheminp", rem={"jobtype": "rpath", "rpath_direction": -1, "input_bohr": False}
    )
    restored = AutoMemoryParser(irc)[0]
    assert restored.task_requests[0].task_type == "irc"
    assert restored.task_requests[0].options["rpath_direction"] == -1
    np.testing.assert_allclose(restored.coords.m, frame.coords.m, atol=1e-9)
    assert job[0].rem["jobtype"] == "pes_scan"


def test_qchem_fragments_special_centers_and_structure_only():
    text = _job("0 1\n--\n0 2\n1 0 0 0\n--\n0 2\nH 0 0 2\n@He 0 0 3\nX1 0 0 4")
    frame = AutoMemoryParser(text, only_extract_structure=True)[0]
    assert frame.atoms == [1, 1] and frame.model_chemistry.method is None
    assert [part.state for part in frame.input_geometry.fragments] == [(0, 2), (0, 2)]
    assert not frame.task_requests
    request = {"method": "HF", "basis_set": "sto-3g"}
    for target in ("gjf", "orcainp", "psi4inp"):
        assert "special centers" in frame.check_export(target, **request).failure.message
    copy = frame.format_transform("qcheminp", **request)
    assert "@He 0 0 3" in copy and "X1 0 0 4" in copy and copy.count("--") == 2
    assert AutoMemoryParser(copy)[0].atoms == [1, 1]
    frame.coords.m[1, 2] += 1
    assert not frame.check_export("qcheminp").ok


@pytest.mark.parametrize("method,spin", [("UHF", "U"), ("ROHF", "RO")])
def test_qchem_open_shell_method(method, spin):
    source = AutoMemoryParser(_job("0 2\nH 0 0 0 ! ****"))
    rendered = source.format_transform("qcheminp", method=method, basis_set="sto-3g")
    model = AutoMemoryParser(rendered)[0].model_chemistry
    assert model.method == "HF" and model.spin_treatment == spin


@pytest.mark.parametrize(
    "bad",
    [
        _job("H 0 0 0"),
        _job("0 0\nH 0 0 0"),
        _job("read\nH 0 0 0"),
        _job("0 1\nH 0 0 missing"),
        _job("0 1\nO\nH 3 1.0"),
        _job("0 1\n--\n0 1\nH 0 0 0\n--\n1 1\nH 0 0 1"),
        _job(rem="METHOD"),
        _job(rem="jobtype sp\njob_type opt"),
        _job(rem=""),
        _job().removesuffix("$end\n"),
        _job() + _job(),
        _job() + "@@@\n",
    ],
)
def test_qchem_invalid_input(bad):
    with pytest.raises(ParseError):
        AutoMemoryParser(bad)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"rem": {"basis": "sto-3g"}},
        {"rem": {"job_type": "opt", "jobtype": "sp"}},
        {"rem": {"x": "v\n$end"}},
        {"rem": {"x": np.nan}},
        {"sections": {"$molecule": "..."}},
        {"sections": {"scan": "a\n$end\n$rem"}},
        {"rem": []},
        {"sections": {"scan": "@@@"}},
        {"typo": 1},
    ],
)
def test_qchem_rejects_conflicts_and_invalid_bodies(kwargs):
    source = AutoFileParser(WATER)[0]
    result = source.check_export("qcheminp", method="HF", basis_set="sto-3g", **kwargs)
    assert not result.ok and result.failure.code == "writer_error"


def test_qchem_mixed_basis_and_element_ecps():
    raw = _job("0 1\nBr 0 0 0\nH 0 0 1.4", rem="METHOD HF\nBASIS MIXED\nECP GEN")
    raw += """$basis
Br 1
LANL2DZ
****
H 2
S 1 1.0
  1.1 1.0
****
$end
$ecp
Br 0
LANL2DZ
****
$end
"""
    frame = AutoMemoryParser(raw)[0]
    bromine, hydrogen, ecp = frame.model_chemistry.basis_sets
    assert (bromine.scope, bromine.atom_indices, bromine.name) == ("atom", [0], "LANL2DZ")
    assert hydrogen.atom_indices == [1] and hydrogen.name == "" and "S 1 1.0" in hydrogen.raw
    assert (ecp.role, ecp.scope, ecp.element_symbols) == ("ecp", "element", ["Br"])
    copied = AutoMemoryParser(frame.format_transform("qcheminp"))[0]
    assert copied.model_chemistry.basis_sets == frame.model_chemistry.basis_sets
    assert copied.sections == frame.sections


def test_qchem_input_bohr_values_are_validated_on_read_and_write():
    text = _job("0 1\nHe 0 0 2", "BASIS sto-3g\nMETHOD hf\nINPUT_BOHR .TRUE.")
    frame = AutoMemoryParser(text)[0]
    assert frame.coords[0, 2].m_as("bohr") == pytest.approx(2)
    changed = frame.format_transform("qcheminp", rem={"input_bohr": False})
    np.testing.assert_allclose(AutoMemoryParser(changed)[0].coords.m, frame.coords.m)
    with pytest.raises(ParseError, match="INPUT_BOHR"):
        AutoMemoryParser(text.replace(".TRUE.", "invalid"))
    assert not frame.check_export("qcheminp", rem={"input_bohr": 2}).ok


def test_qchem_rem_trailing_comments_do_not_require_a_marker():
    frame = AutoMemoryParser(_job(rem="method = hf closed shell\nbasis sto-3g small basis"))[0]
    assert frame.rem == {"method": "hf", "basis": "sto-3g"}
    assert AutoMemoryParser(frame.format_transform("qcheminp"))[0].rem == frame.rem


def test_qchem_writer_requires_readable_section_names():
    frame = AutoMemoryParser(_job())[0]
    for name in ("_invalid", "-invalid", "123", "invalid-"):
        assert not frame.check_export("qcheminp", sections={name: "unreadable"}).ok


@pytest.mark.parametrize(
    "suffix",
    ["$end@@@", "$end $molecule", "$END extra", "$end\n@@@more", "$end\n$basis-\n$end"],
)
def test_qchem_partial_section_and_job_boundaries_cannot_be_ignored(suffix):
    with pytest.raises(ParseError):
        AutoMemoryParser(_job().removesuffix("$end\n") + suffix, parser_detection="qcheminp")


def test_qchem_section_comments_and_bare_read_chain_keep_charge_and_spin():
    comment = "$comment\nliteral\n@@@ including text\n$molecule\n$end\n"
    first = _job("-1 2\nHe 0 +1.0D-01 0")
    read = _job("READ ! inherit")
    text = (comment + first + "@@@ # first\n" + read + "@@@! second\n" + read).replace(
        "$end", "$END\t! done"
    )
    source = AutoMemoryParser(text.replace("\n", "\r\n"))
    assert "@@@ including text" in source[0].sections["comment"]
    for job in (source, AutoMemoryParser(source.format_transform("qcheminp", frame="all"))):
        assert [(f.charge, f.multiplicity) for f in job] == [(-1, 2)] * 3
        assert [f.atoms for f in job] == [[2], [], []]
    last = AutoMemoryParser(text, only_last_frame=True)[0]
    assert last.input_geometry.read == "" and (last.charge, last.multiplicity) == (-1, 2)
