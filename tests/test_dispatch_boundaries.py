"""Cross-format detection must not mistake titles and comments for program output."""

from __future__ import annotations

from hashlib import sha256
from pathlib import Path

import pytest
from rdkit import Chem

from molop import AutoBytesParser, AutoFileParser, AutoParser, AutoTextParser
from molop.io.codec_exceptions import FormatMismatchError, ParseError


_DATA = Path(__file__).parent / "test_files"
_BANNERS = ("Welcome to Q-Chem", "Psi4 started on: Monday", "Entering Gaussian System")
_SCF = "converged SCF energy = -2.0"


@pytest.mark.parametrize(
    ("name", "expected", "marker"),
    [
        ("orca/H2O_hess_orca_broken.hess", "orcahess", "$orca_hessian_file"),
        ("orca/output_files/manifest.json", "orcajson", "orca_2json"),
    ],
)
def test_shared_suffix_preserves_each_reader_mismatch(name, expected, marker):
    path = _DATA / name
    outcome = AutoParser(path, n_jobs=1, return_report=True).outcomes[0]
    assert outcome.status == "mismatch"
    message = outcome.failure.message
    assert expected in message and marker in message and "xtbaux" in message
    with pytest.raises(FormatMismatchError) as caught:
        AutoFileParser(path)
    assert str(caught.value) == message
    with pytest.raises(FormatMismatchError) as explicit:
        AutoFileParser(path, parser_detection=expected)
    assert marker in str(explicit.value) and "xtbaux" not in str(explicit.value)


def test_shared_hessian_suffix_still_accepts_both_headers(tmp_path):
    path = tmp_path / "reused.hess"
    for relative, fmt in (
        ("xtbaux/optimized/hessian", "xtbaux"),
        ("orca/H2O_hess_orca.hess", "orcahess"),
    ):
        path.write_bytes((_DATA / relative).read_bytes())
        parsed = AutoFileParser(path)
        assert parsed.source_format == fmt
        assert parsed[0].hessian is not None


@pytest.mark.parametrize("title", [*_BANNERS, _SCF])
@pytest.mark.parametrize("fmt", ["sdf", "xyz"])
def test_coordinate_title_cannot_replace_geometry_with_an_output_log(title, fmt):
    text = (
        title + Chem.MolToMolBlock(Chem.MolFromSmiles("CO")) + "$$$$\n"
        if fmt == "sdf"
        else f"2\n{title}\nC 1 2 3\nO 2 3 4\n"
    )
    for model in (
        AutoTextParser(text),
        AutoBytesParser(text.replace("\n", "\r").encode("utf-8-sig")),
    ):
        assert model.source_format == fmt
        assert model[0].atoms == [6, 8]


@pytest.mark.parametrize("title", ["Psi4 started on: Monday", "Entering Gaussian System"])
def test_smiles_name_does_not_match_an_empty_log(title):
    model = AutoTextParser(f"C {title}\nO water", only_last_frame=True)
    assert model.source_format == "smi"
    assert model[0].atoms == [8]


@pytest.mark.parametrize("suffix", [".out", ".log"])
@pytest.mark.parametrize("heading", ["Welcome to Q-Chem", "Psi4 started on: Monday", _SCF])
def test_shared_output_suffix_ignores_a_stray_heading(tmp_path, suffix, heading):
    source = heading.encode() + b"\n" + (_DATA / "g16log/H2O.log").read_bytes()
    path = tmp_path / ("calculation" + suffix)
    path.write_bytes(source)
    for parsed in (
        AutoFileParser(path, only_last_frame=True),
        AutoBytesParser(source, only_last_frame=True),
    ):
        assert parsed.source_format == "g16log"
        assert parsed[0].atoms == [8, 1, 1]


def test_empty_and_energy_only_logs_keep_their_original_outcomes(tmp_path):
    path = tmp_path / "trial.out"
    path.write_text(_SCF + "\n")
    for parsed in (AutoFileParser(path), AutoTextParser(path.read_text())):
        assert parsed.source_format == "pyscfout"
        assert parsed[0].atoms == []
        assert parsed[0].energies is not None
    path.write_text("Welcome to Q-Chem\n")
    with pytest.raises(ParseError, match="no frames"):
        AutoTextParser(path.read_text())
    outcome = AutoParser(path, n_jobs=1, return_report=True).outcomes[0]
    assert outcome.status == "empty"
    assert outcome.failure.kind == "empty_result"


@pytest.mark.parametrize("last", [True, False])
def test_quiet_scf_lines_are_not_two_sulfur_carbon_fluorine_records(last):
    source = (_DATA / "pyscf/water_v3bad.out").read_text()
    result = AutoTextParser(source, only_last_frame=last)
    assert result.source_format == "pyscfout"
    assert len(result) == 1
    assert not result[0].atoms
    assert result[0].status.scf_converged is False


@pytest.mark.parametrize("suffix", [".in", ".inp"])
@pytest.mark.parametrize(
    "comment",
    ["molecule water {", "&FORCE_EVAL", "Welcome to Q-Chem", "Psi4 started on: Monday", _SCF],
)
def test_qchem_comment_cannot_select_another_input_or_output_reader(tmp_path, suffix, comment):
    source = (_DATA / "qcheminp/water.in").read_text()
    source = source.replace("Water optimization and harmonic frequencies", comment)
    path = tmp_path / ("calculation" + suffix)
    path.write_bytes(source.replace("\n", "\r\n").encode("utf-8-sig"))
    for parsed in (
        AutoFileParser(path),
        AutoBytesParser(path.read_bytes()),
        AutoTextParser(source),
    ):
        assert parsed.source_format == "qcheminp"
        assert len(parsed) == 2
        assert parsed[0].atoms == [8, 1, 1]


@pytest.mark.parametrize("value", ["bad", "NaN", "1e999"])
@pytest.mark.parametrize("slot", ["energy", "gnorm"])
def test_corrupt_xtb_xyz_metadata_is_not_silently_downgraded(tmp_path, value, slot):
    source = "1\nenergy: -76.0 gnorm: 0.1 xtb: 6.7.1\nC 1 2 3\n"
    source = source.replace("-76.0" if slot == "energy" else "0.1", value)
    path = tmp_path / "calculation.xtbopt.xyz"
    path.write_bytes(source.replace("\n", "\r\n").encode("utf-8-sig"))
    for parse, data in (
        (AutoFileParser, path),
        (AutoTextParser, source),
        (AutoBytesParser, path.read_bytes()),
    ):
        with pytest.raises(ParseError, match="xTB numeric"):
            parse(data)
        explicit = parse(data, parser_detection="xyz")
        assert explicit.source_format == "xyz" and explicit[0].atoms == [6]
        assert parse(data, only_extract_structure=True).source_format == "xtbaux"


def test_ordinary_xyz_remains_an_xyz_input_even_after_a_failed_tagged_record(tmp_path):
    path = tmp_path / "sample.xtbopt.xyz"
    damaged = "1\nenergy: NaN gnorm: 0.1 xtb: 6.7.1\nHe 0 0 0\n"
    path.write_text(damaged)
    with pytest.raises(ParseError):
        AutoFileParser(path)
    with pytest.raises(ParseError):
        AutoTextParser(damaged)
    source = "1\nenergy: NaN gnorm: 0.1\nHe 0 0 0\n"
    path.write_text(source)
    for parsed in (AutoFileParser(path), AutoTextParser(source), AutoBytesParser(source.encode())):
        assert parsed.source_format == "xyz"
        assert parsed[0].atoms == [2]


@pytest.mark.parametrize(
    "suffix,left,right",
    [
        ("inp", ("cp2kinp/water.inp", "cp2kinp"), ("psi4inp/water.dat", "psi4inp")),
        ("in", ("psi4inp/water.dat", "psi4inp"), ("qcheminp/water.in", "qcheminp")),
        ("json", ("wavefunction/ion.json", "orcajson"), ("xtbaux/linear/xtbout.json", "xtbaux")),
        ("log", ("g16log/H2O.log", "g16log"), ("wavefunction/ion.out", "orcaout")),
    ],
)
def test_replacing_shared_paths_does_not_reuse_a_previous_reader(tmp_path, suffix, left, right):
    path = tmp_path / f"reused.{suffix.upper()}"
    for name, expected in (left, right, left):
        data = (_DATA / name).read_bytes()
        path.write_bytes(data)
        disk = AutoFileParser(path, parser_detection=" AUTO ", only_last_frame=True)
        memory = AutoBytesParser(data, only_last_frame=True)
        assert disk.source_format == memory.source_format == expected
        assert disk[0].atoms == memory[0].atoms


def test_utf16_quiet_scf_respects_the_smiles_suffix_and_explicit_reader(tmp_path):
    # Both lines start with SCF, which is also a valid three-atom SMILES.
    text = (_DATA / "pyscf/water_v3bad.out").read_text()
    raw = text.rstrip().replace("\n", "\r\n").encode("utf-16")
    output = tmp_path / "quiet.out"
    smiles = tmp_path / "named.smi"
    output.write_bytes(raw)
    smiles.write_bytes(raw)
    for parsed in (
        AutoFileParser(output, source_encoding="utf-16"),
        AutoBytesParser(raw, source_encoding="utf-16"),
    ):
        assert parsed.source_format == "pyscfout"
        assert len(parsed) == 1 and parsed[0].atoms == []
        assert parsed[0].status.scf_converged is False
    for parsed in (
        AutoFileParser(smiles, source_encoding="utf-16"),
        AutoBytesParser(raw, source_encoding="utf-16", parser_detection="smi"),
    ):
        assert parsed.source_format == "smi"
        assert [frame.atoms for frame in parsed] == [[16, 6, 9], [16, 6, 9]]


def test_utf16_qchem_input_errors_cannot_turn_a_comment_into_an_output_log(tmp_path):
    text = (
        (_DATA / "qcheminp/water.in")
        .read_text()
        .replace(
            "Water optimization and harmonic frequencies",
            "Welcome to Q-Chem\nEntering Gaussian System\nSCF not converged.\nSCF energy = -74.3",
        )
    )
    path = tmp_path / "job.inp"
    raw = text.replace("\n", "\r\n").encode("utf-16")
    path.write_bytes(raw)
    for parsed in (
        AutoFileParser(path, source_encoding="utf-16"),
        AutoBytesParser(raw, source_encoding="utf-16"),
    ):
        assert parsed.source_format == "qcheminp" and len(parsed) == 2
        assert parsed[0].atoms == [8, 1, 1]
    damaged = text.replace("-0.753000", "NaN").replace("\n", "\r\n").encode("utf-16")
    path.write_bytes(damaged)
    for parse, data in ((AutoFileParser, path), (AutoBytesParser, damaged)):
        for reader in ("auto", "qcheminp"):
            with pytest.raises(ParseError, match="coordinate"):
                parse(data, source_encoding="utf-16", parser_detection=reader)


@pytest.mark.parametrize("last", [True, False])
def test_utf16_xtb_trajectory_rejects_bad_final_metadata_unless_xyz_is_requested(tmp_path, last):
    text = (_DATA / "xtbaux/optimized/xtbopt.log").read_text().rstrip().replace("\n", "\r\n")
    path = tmp_path / "run.xtbopt.xyz"
    path.write_bytes(text.encode("utf-16"))
    expected = AutoFileParser(path, source_encoding="utf-16", only_last_frame=last)
    assert expected.source_format == "xtbaux" and len(expected) == (1 if last else 4)
    damaged = text.replace("0.000099810953", "1e900").encode("utf-16")
    path.write_bytes(damaged)
    for parse, data in ((AutoFileParser, path), (AutoBytesParser, damaged)):
        for reader in ("auto", "xtbaux"):
            with pytest.raises(ParseError, match="xTB numeric"):
                parse(data, source_encoding="utf-16", parser_detection=reader, only_last_frame=last)
        plain = parse(data, source_encoding="utf-16", parser_detection="xyz", only_last_frame=last)
        assert plain.source_format == "xyz" and len(plain) == len(expected)
        assert plain[-1].atoms == [8, 1, 1]
        assert plain[-1].coords.m_as("angstrom") == pytest.approx(
            expected[-1].coords.m_as("angstrom")
        )


_CML = """<molecule xmlns="http://www.xml-cml.org/schema">
<atomArray><atom id="a1" elementType="C" x3="1" y3="0" z3="0"/>
<atom id="a2" elementType="O" x3="2" y3="0" z3="0"/></atomArray>
<bondArray><bond atomRefs2="a1 a2" order="2"/></bondArray>
</molecule>"""


@pytest.mark.parametrize("encoding", ["utf-8-sig", "utf-16"])
def test_shared_xml_preserves_vasp_errors_and_molecular_source_bytes(tmp_path, encoding):
    path = tmp_path / "calculation.xml"
    codec = "utf-8" if encoding == "utf-8-sig" else encoding
    text = (_DATA / "vasp_output/vasprun.xml").read_text().replace("UTF-8", codec.upper())
    path.write_bytes(text.replace("\n", "\r\n").encode(encoding))
    parsed = AutoFileParser(path, source_encoding=codec)
    assert parsed.source_format == "vasprun" and parsed[0].atoms == [6, 6]
    # Even a readable molecular subtree cannot rescue invalid VASP positions.
    damaged_xml = text.replace("0.5 0.5 0.5", "0.5 NaN 0.5").replace(
        "</modeling>", _CML + "</modeling>"
    )
    damaged = damaged_xml.replace("\n", "\r\n").encode(encoding)
    path.write_bytes(damaged)
    for parse, data in ((AutoFileParser, path), (AutoBytesParser, damaged)):
        with pytest.raises(ParseError, match="vasprun.xml"):
            parse(data, source_encoding=codec)

    text = f'<?xml version="1.0" encoding="{codec.upper()}"?>\n{_CML}'.replace("\n", "\r\n")
    raw = text.encode(encoding)
    path.write_bytes(raw)
    with pytest.raises(FormatMismatchError):
        AutoFileParser(path, source_encoding=codec, parser_detection="vasprun")
    reserved = tmp_path / "vasprun.xml"
    reserved.write_bytes(raw)
    with pytest.raises(FormatMismatchError):
        AutoFileParser(reserved, source_encoding=codec)
    molecule = AutoFileParser(
        path, source_encoding=codec, capture_source_evidence=True, release_file_content=False
    )
    assert molecule.detected_format_id == "cml" and molecule[0].atoms == [6, 8]
    assert molecule[0].coords.m_as("angstrom")[:, 0] == pytest.approx([1.0, 2.0])
    assert molecule.file_content == text and molecule.source_encoding == encoding
    assert molecule.file_size == molecule.artifact_size_bytes == len(raw)
    assert molecule.artifact_sha256 == sha256(raw).hexdigest()
    assert path.read_bytes() == raw


def test_cml_keeps_record_selection_and_rejects_damaged_input(tmp_path):
    path = tmp_path / "molecules.cml"
    last = _CML.replace('elementType="O"', 'elementType="S"')
    text = f'<?xml version="1.0" encoding="UTF-16"?>\n<cml>\n{_CML}\n{last}\n</cml>'
    path.write_bytes(text.encode("utf-16"))
    with pytest.raises(ParseError):
        AutoFileParser(path, source_encoding="utf-8")
    for only_last, atoms in ((False, [6, 8]), (True, [6, 16])):
        parsed = AutoFileParser(path, source_encoding="utf-16", only_last_frame=only_last)
        assert len(parsed) == 1 and parsed[0].atoms == atoms
    path.write_bytes(text.removesuffix("</cml>").encode("utf-16"))
    with pytest.raises(ParseError):
        AutoFileParser(path, source_encoding="utf-16", only_last_frame=True)


@pytest.mark.parametrize("coords", ['x3="?" y3="0" z3="2"', 'x3="1" z3="2"', 'x2="1" y2="2bad"'])
def test_cml_damaged_coordinate_attributes_cannot_be_read_as_zero(tmp_path, coords):
    path = tmp_path / "bad.xml"
    path.write_text(_CML.replace('x3="1" y3="0" z3="0"', coords), encoding="utf-8")
    with pytest.raises(ParseError, match="CML atom coordinate"):
        AutoFileParser(path)


def test_cml_without_coordinates_keeps_the_requested_decode_policy(tmp_path):
    path = tmp_path / "molecule.cml"
    raw = (
        b"<!-- \xff -->\r\n"
        + _CML.replace('x3="1" y3="0" z3="0"', "").replace('x3="2" y3="0" z3="0"', "").encode()
    )
    path.write_bytes(raw)
    with pytest.raises(ParseError, match="decode"):
        AutoFileParser(path)
    parsed = AutoFileParser(
        path,
        source_decode_errors="surrogateescape",
        capture_source_evidence=True,
        release_file_content=False,
    )
    assert parsed[0].atoms == [6, 8]
    assert parsed.file_content.encode("utf-8", "surrogateescape") == raw
    assert parsed.artifact_sha256 == sha256(raw).hexdigest()
