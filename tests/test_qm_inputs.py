"""Common calculation settings use the same writers as native input syntax."""

from pathlib import Path

import numpy as np
import pytest
from click.testing import CliRunner

from molop import AutoFileParser, AutoMemoryParser, AutoParser
from molop.cli.app import app
from molop.io.codec_registry import get_writer_option_specs


XYZ = "2\nhydrogen\nH 0 0 0\nH 0 0 0.74\n"
GJF = "%chk=source.chk\n#p HF/sto-3g Opt\n\nhydrogen\n\n0 1\nH 0 0 0\nH 0 0 0.74\n\n"
ORCA = """! HF STO-3G Opt
%pal nprocs 2 end
%cpcm
  epsilon 3.0
end
* xyz 0 1
H 0 0 0
H 0 0 0.74
*
"""
TARGETS = ("gjf", "orcainp", "qcheminp", "psi4inp")
REQUEST = {"method": "B3LYP", "basis_set": "def2-TZVP", "task": "freq"}


@pytest.mark.parametrize(
    "name",
    ["wavefunction/ion.out", "wavefunction/ion.fchk", "xtbaux/optimized/stdout.out"],
)
def test_new_input_from_a_completed_calculation(name):
    path = Path(__file__).parent / "test_files" / name
    source = AutoFileParser(path, sidecars=name.startswith("xtbaux"))
    original = source[-1]
    for target in TARGETS:
        text = source.format_transform(target, **REQUEST)
        result = AutoMemoryParser(text)[0]
        assert result.atoms == original.atoms
        assert (result.charge, result.multiplicity) == (original.charge, original.multiplicity)
        np.testing.assert_allclose(
            result.coords.m_as("angstrom"), original.coords.m_as("angstrom"), atol=1e-9
        )
        assert [t.task_type for t in result.task_requests] == ["freq"]


@pytest.mark.parametrize("target", TARGETS)
@pytest.mark.parametrize("source", [XYZ, GJF, ORCA])
def test_common_input_is_a_fresh_non_mutating_request(target, source):
    file = AutoMemoryParser(source)
    frame = file[0]
    native = file.source_format
    previous = frame.format_transform(native)
    report = file.format_transform(target, **REQUEST, return_report=True)
    assert report.ok and file.check_export(target, **REQUEST).warnings == report.warnings
    messages = {w.code: w for w in report.warnings}
    assert "B3LYP" in messages["method_variant"].message
    assert ("B3LYP/G" in messages["method_variant"].message) == (target in {"gjf", "orcainp"})
    if native != "xyz":
        assert "keywords" in messages["information_loss"].fields
    text = report.value
    assert text == frame.format_transform(target, **REQUEST)
    expected = {
        "gjf": "#p B3LYP/Def2TZVP Freq",
        "orcainp": "! B3LYP def2-TZVP Freq",
        "qcheminp": "JOBTYPE   FREQ",
        "psi4inp": "frequency('b3lyp')",
    }
    assert expected[target] in text
    for marker in ("%chk", "%pal", "%cpcm", "Opt", "sto-3g"):
        assert marker.lower() not in text.lower()
    restored = AutoMemoryParser(text)
    request = restored.calculation.input
    assert request.model_chemistry.functional == "B3LYP"
    assert request.model_chemistry.basis_set.lower().replace("-", "") == "def2tzvp"
    assert [t.task_type for t in request.task_requests] == ["freq"]
    np.testing.assert_allclose(request.coords.m_as("angstrom"), frame.coords.m_as("angstrom"))
    assert previous == frame.format_transform(native)
    assert frame.topology_reconstruction_status is None


@pytest.mark.parametrize("target", TARGETS)
@pytest.mark.parametrize("task", ["sp", "gradient", "opt", "freq", "opt+freq"])
def test_task_round_trip_and_charge_override(target, task):
    frame = AutoMemoryParser(XYZ)[0]
    text = frame.format_transform(
        target, method="hf", basis_set="sto-3g", task=task, charge=1, multiplicity=2
    )
    parsed = AutoMemoryParser(text)
    result = parsed[0]
    assert [t.task_type for f in parsed for t in f.task_requests] == task.split("+")
    assert all((f.charge, f.multiplicity) == (1, 2) for f in parsed)
    if task == "gradient":
        keyword = {"gjf": "Force", "orcainp": "EnGrad", "qcheminp": "FORCE", "psi4inp": "gradient"}[
            target
        ]
        assert keyword in text and keyword in result.task_requests[0].source_keywords
    assert (frame.charge, frame.multiplicity) == (0, 1)


@pytest.mark.parametrize(
    ("method", "gaussian", "orca"),
    [
        ("B3LYP/G", "B3LYP", "B3LYP/G"),
        ("PBE", "PBEPBE", "PBE"),
        ("PBE0", "PBE1PBE", "PBE0"),
        ("M06-2X", "M062X", "M06-2X"),
        ("BLYP", "BLYP", "BLYP"),
    ],
)
def test_method_spelling_and_default_single_point(method, gaussian, orca):
    frame = AutoMemoryParser(XYZ)[0]
    for target, token in [("gjf", gaussian), ("orcainp", orca)]:
        report = frame.format_transform(
            target, method=method, basis_set="6-31G(d,p)", return_report=True
        )
        assert report.ok and not report.warnings
        restored = AutoMemoryParser(report.value)[0]
        assert restored.model_chemistry.functional == token
        assert restored.basis_set.lower() == "6-31g(d,p)"
        assert [(t.task_type, t.derivative_order) for t in restored.task_requests] == [("sp", 0)]


def test_explicit_native_resources_remain_available():
    frame = AutoMemoryParser(GJF)[0]
    native = frame.format_transform("gjf", link0_commands="%nprocshared=4", **REQUEST)
    assert "%nprocshared=4" in native and "source.chk" not in native
    other = frame.format_transform("orcainp", nprocs=4, maxcore=800, **REQUEST)
    assert "nprocs 4" in other and "%maxcore 800" in other
    assert "source.chk" in frame.format_transform("gjf")
    assert "! HF STO-3G" in frame.format_transform("orcainp", keywords="HF STO-3G")


@pytest.mark.parametrize("target", TARGETS)
def test_conflicting_or_partial_input_request_is_not_guessed(target, tmp_path):
    file = AutoMemoryParser(GJF)
    for partial, missing in [
        ({"task": "freq"}, ("method", "basis_set")),
        ({"method": "B3LYP"}, ("basis_set",)),
        ({"basis_set": "def2-SVP"}, ("method",)),
    ]:
        checked = file.check_export(target, **partial)
        assert checked.missing == missing
        assert "method" in checked.failure.hint
    for change in [
        {"task": "scan"},
        {"method": "B3LYP\n%pal"},
        {"method": "GFN2-xTB"},
        {"basis_set": "genecp"},
        {"basis_set": "def2-TZVP Opt"},
        {"basis_set": "unknown"},
        {"keywords": "HF"},
        {"route_section": "# HF"},
        {"route": "# HF"},
        {"blocks": {"method": "MP2"}},
        {"additional_sections": "0 1"},
        {"suffix": "0 1"},
        {"charge": True},
        {"multiplicity": 0},
    ]:
        args = {**REQUEST, **change}
        checked = file.check_export(target, file_path=tmp_path / "output", **args)
        assert not checked.ok and checked.failure.code == "writer_error", change
        assert not list(tmp_path.iterdir())
        assert (
            checked.failure == file[0].format_transform(target, return_report=True, **args).failure
        )


@pytest.mark.parametrize(
    ("source", "target", "native"),
    [
        (GJF.replace("H 0 0 0.74", "H-Bq 0 0 0.74"), "orcainp", "gjf"),
        (ORCA.replace("H 0 0 0.74", "H : 0 0 0.74"), "gjf", "orcainp"),
    ],
)
def test_common_request_does_not_drop_special_centers(source, target, native):
    file = AutoMemoryParser(source)
    for value in (file, file[0]):
        failure = value.check_export(target, **REQUEST).failure
        assert "special centers" in failure.message
        assert value.check_export(native, **REQUEST).ok


def test_per_atom_basis_requires_explicit_orca_keywords():
    special = ORCA.replace("H 0 0 0\n", 'H 0 0 0 newgto "def2-TZVP" end\n')
    frame = AutoMemoryParser(special)[0]
    assert frame.has_mixed_basis
    assert "atom-specific" in frame.check_export("orcainp", **REQUEST).failure.message
    assert "newgto" in frame.format_transform("orcainp").lower()


@pytest.mark.parametrize(
    ("target", "extension"),
    [("gjf", "gjf"), ("orcainp", "inp"), ("qcheminp", "in"), ("psi4inp", "dat")],
)
def test_input_settings_batch_and_cli(tmp_path, target, extension):
    source = tmp_path / "mol.xyz"
    source.write_text(XYZ + XYZ, encoding="utf-8")
    batch = AutoParser(source, n_jobs=1)
    result = batch.format_transform(target, frame="all", **REQUEST)
    text = result[str(source)]
    assert len(AutoMemoryParser(text)) == 2
    options = {spec.name: spec for spec in get_writer_option_specs(target)}
    assert set(options) >= {"method", "basis_set", "task"}
    assert "opt+freq" in options["task"].value_candidates
    out = tmp_path / "out"
    cli = CliRunner().invoke(
        app,
        [
            "-q",
            "parse",
            str(source),
            "format-transform",
            "--format",
            target,
            "--method",
            "B3LYP",
            "--basis-set",
            "def2-TZVP",
            "--task",
            "freq",
            "--frame",
            "all",
            "--output-dir",
            str(out),
        ],
    )
    assert cli.exit_code == 0, cli.output
    path = out / f"mol.{extension}"
    assert path.read_text(encoding="utf-8") == text
    assert AutoFileParser(path)[-1].task_requests[0].task_type == "freq"


def test_qm_input_shared_extensions_dispatch_by_content(tmp_path):
    inputs = {
        "orcainp": ORCA,
        **{
            target: AutoMemoryParser(XYZ).format_transform(target, **REQUEST)
            for target in ("qcheminp", "psi4inp")
        },
    }
    for target, text in inputs.items():
        (tmp_path / f"{target}.inp").write_text(text, encoding="utf-8")
    batch = AutoParser(str(tmp_path / "*.inp"), n_jobs=1)
    assert len(batch) == 3
    assert {record.source_format for record in batch} == set(inputs)
    for item in batch:
        for target in ("qcheminp", "psi4inp"):
            text = item.format_transform(target, method="hf", basis_set="cc-pVDZ")
            copy = AutoMemoryParser(text)
            assert copy.source_format == target
            assert copy[0].atoms == [1, 1] and copy[0].basis_set == "cc-pVDZ"


@pytest.mark.parametrize(
    "target,extension,extra",
    [
        (
            "qcheminp",
            "in",
            ["--rem", '{"scf_convergence": 9}', "--sections", '{"comment": "example"}'],
        ),
        ("psi4inp", "dat", ["--options", '{"scf_type":"pk"}', "--memory", "1 GB", "--nprocs", "2"]),
    ],
)
def test_native_input_cli_options_are_json_objects(tmp_path, target, extension, extra):
    source = tmp_path / "mol.xyz"
    source.write_text(XYZ, encoding="utf-8")
    out = tmp_path / "next"
    cmd = [
        "-q",
        "parse",
        str(source),
        "format-transform",
        "--format",
        target,
        "--method",
        "hf",
        "--basis-set",
        "sto-3g",
        "--output-dir",
        str(out),
    ]
    cli = CliRunner()
    invalid = cli.invoke(app, [*cmd, extra[0], "[]"])
    assert invalid.exit_code != 0 and "JSON object" in invalid.output
    result = cli.invoke(app, [*cmd, *extra])
    assert result.exit_code == 0, result.output
    frame = AutoFileParser(out / f"mol.{extension}")[0]
    if target == "qcheminp":
        assert frame.rem["scf_convergence"] == "9" and frame.sections["comment"] == "example"
    else:
        assert frame.psi4_options["scf_type"] == "pk"
        assert frame.resource_request.num_cpu == 2
        assert frame.resource_request.memory.m_as("GB") == pytest.approx(1)


@pytest.mark.parametrize(
    "template",
    [
        "$molecule\n{}\n$end\n$rem\nmethod hf\nbasis sto-3g\n$end",
        "molecule {{\n{}\n}}\nenergy('hf/sto-3g')",
    ],
)
def test_input_geometry_rejects_incomplete_atoms_but_keeps_referenced_variables(template):
    for body in ("0 1\nHe 0 0 0\nH 0", "He 0 0 0\n0 1"):
        with pytest.raises(ValueError):
            AutoMemoryParser(template.format(body))
    frame = AutoMemoryParser(template.format("0 1\nHe 0 0 H\nH 2"))[0]
    assert frame.coords[0, 2].m_as("angstrom") == pytest.approx(2)
