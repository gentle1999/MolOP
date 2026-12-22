"""Export checks exercise the selected writer and never publish its output."""

from __future__ import annotations

import json
from pathlib import Path
from shutil import copyfile

import pytest
from click.testing import CliRunner

from molop import AutoFileParser, AutoMemoryParser, AutoParser, ExportOutcome, ExportReport
from molop.cli.app import app
from molop.config import molopconfig
from molop.io import codec_registry
from molop.unit import atom_ureg


DATA = Path(__file__).parent / "test_files"
WF = DATA / "wavefunction"
XTB = DATA / "xtbaux" / "optimized" / "stdout.out"


@pytest.mark.parametrize("target", ["molden", "wfn"])
@pytest.mark.parametrize(
    ("name", "missing"),
    [
        ("gfprint.log", ("wavefunction.coefficients", "wavefunction.occupations")),
        ("subset.log", ("wavefunction.basis",)),
    ],
)
def test_check_reports_specific_gaps_using_writer_validation(target, name, missing):
    file = AutoFileParser(WF / name)
    for obj in (file, file[-1]):
        checked = obj.check_export(target)
        assert isinstance(checked, ExportOutcome)
        assert not checked.ok and checked.status == "failed"
        assert checked.failure.code == "missing_data"
        assert checked.missing == missing
        assert "sidecars=True" in checked.failure.hint
        actual = obj.format_transform(target, return_report=True)
        assert actual == checked and actual.value is None
        with pytest.raises(ValueError, match="Gaussian basis and MO coefficients"):
            obj.format_transform(target)


def test_check_validates_fixed_width_and_writer_options_without_a_second_render(monkeypatch):
    frame = AutoFileParser(WF / "water.molden")[0]
    writer = codec_registry.write_frame
    calls = []

    def counted(*args, **kwargs):
        calls.append(args[0])
        return writer(*args, **kwargs)

    monkeypatch.setattr(codec_registry, "write_frame", counted)
    actual = frame.format_transform("wfn", return_report=True, occupied_only=True)
    assert calls == ["wfn"]
    assert actual.ok and actual.status == "rendered" and not actual.missing
    assert "GAUSSIAN" in actual.value
    assert "GAUSSIAN" not in json.dumps(actual.to_dict())
    notes = {n.code: n.fields for n in actual.warnings}
    assert "virtual_orbitals" in notes["information_loss"]
    assert "wavefunction.basis.contractions" in notes["information_loss"]
    assert notes["zero_placeholder"] == ("energies.total_energy", "wavefunction.virial_ratio")
    checked = frame.check_export(" WFN ", occupied_only=True)
    assert checked.status == "ready" and checked.value is None
    assert checked.warnings == actual.warnings
    frame.coords[0, 0] = -1000 * atom_ureg.bohr
    failure = frame.check_export("wfn").failure
    assert failure.code == "writer_error" and "WFN F12.8" in failure.message
    assert failure == frame.format_transform("wfn", return_report=True).failure
    assert frame.check_export("molden").ok


def test_check_memory_geometry_graph_and_options(tmp_path):
    source = AutoMemoryParser("1\nexample\nHe 0 0 0\n")
    assert source.check_export("orcainp").missing == ("keywords",)
    assert source.check_export("orcainp", keywords="! SP HF def2-SVP").ok
    assert source.check_export("unknown").failure.code == "unsupported_format"
    assert source.check_export("xyz", write_to_disk=True).failure is not None
    out = source.check_export("xyz", file_path=tmp_path / "新" / "job")
    assert out.ok and out.file_path is None
    assert out.output_paths == (str(tmp_path / "新" / "job.xyz"),)
    assert not list(tmp_path.iterdir())
    bad_graph = AutoFileParser(DATA / "g16log" / "dsgdb9nsd_042726-4+.log")
    assert bad_graph.check_export("xyz", frame=0).ok
    assert bad_graph[0].topology_reconstruction_status is None
    assert bad_graph.check_export("sdf", frame=0).missing == ("graph",)
    assert bad_graph[0].format_transform("sdf", return_report=True).missing == ("graph",)
    assert bad_graph[0].check_export("gjf", add_gjf_connectivity=True).missing == ("graph",)
    assert bad_graph.check_export("gjf", frame=0).ok


def test_check_selected_frames_and_split_paths(tmp_path):
    source = AutoFileParser(WF / "water.molden")
    source.frames.append(AutoFileParser(WF / "angular.molden")[0])
    assert source.check_export("wfn", frame=2).failure.code == "invalid_frame"
    assert source.check_export("wfn", frame=[]).missing == ("frames",)
    assert "embed_in_one_file" in source.check_export("wfn", frame="all").failure.message
    options = {"embed_in_one_file": False, "file_path": tmp_path / "frame"}
    assert source.check_export("wfn", frame=[0, 0], **options).failure.code == "output_conflict"
    check = source.check_export("wfn", frame=[-1, 0], **options)
    assert check.frame_indices == (1, 0)
    assert check.output_paths == tuple(str(tmp_path / f"frame{i:03d}.wfn") for i in (1, 0))
    assert not list(tmp_path.iterdir())
    actual = source.format_transform(
        "wfn", frame=[-1, 0], write_to_disk=True, return_report=True, **options
    )
    assert actual.status == "written" and actual.output_paths == check.output_paths
    assert [Path(path).read_text(encoding="utf-8") for path in check.output_paths] == actual.value


def test_graph_and_geometry_gaps_are_distinct_from_losses_after_enrichment():
    log = DATA / "xtbaux" / "standalone" / "stdout.out"
    standalone = AutoFileParser(log)
    assert standalone.check_export("xyz").missing == ("atoms", "coords")
    assert standalone.check_export("gjf").missing == ("coords",)
    for target in ("sdf", "smi", "cml"):
        assert standalone.check_export(target).missing == ("graph",)
    enriched = AutoFileParser(XTB, sidecars=True)
    for target in ("xyz", "sdf", "smi", "cml", "gjf"):
        outcome = enriched.check_export(target)
        assert outcome.ok
        assert {"energies", "hessian", "vibrations", "wavefunction"} <= set(
            outcome.warnings[0].fields
        )
    assert "wavefunction" in enriched.check_export("fakeg").warnings[0].fields


@pytest.mark.parametrize("jobs", [1, 2])
@pytest.mark.parametrize("sidecars", [False, True])
def test_batch_checks_and_conversion_match_in_batch_order(jobs, sidecars):
    inputs = [WF / "ion.fchk", WF / "ion.out", XTB, WF / "gfprint.log", WF / "subset.log"]
    batch = AutoParser(inputs, n_jobs=1, sidecars=sidecars)
    check = batch.check_export("wfn", n_jobs=jobs)
    assert isinstance(check, ExportReport) and not check.ok
    assert check.outputs == {}
    actual = batch.format_transform("wfn", n_jobs=jobs, return_report=True)
    assert [o.file_path for o in actual.outcomes] == list(batch.file_paths)
    assert check.failures == actual.failures
    assert [o.warnings for o in check.succeeded] == [o.warnings for o in actual.succeeded]
    assert len(actual.outputs) == len(check.succeeded) == 2 + int(sidecars)
    assert (str(XTB) in actual.outputs) == sidecars
    assert check.to_dict()["summary"] == {
        "total": 5,
        "succeeded": len(actual.outputs),
        "failed": len(check.failures),
    }
    assert "END DATA" not in json.dumps(actual.to_dict())
    assert all("END DATA" in text for text in actual.outputs.values())
    assert all(o.failure.code == "unsupported_format" for o in batch.check_export("bad").outcomes)
    legacy = batch.format_transform("wfn", n_jobs=1)
    assert {key: text for key, text in legacy.items() if text} == actual.outputs
    assert all(legacy[o.file_path] == "" for o in check.failures)


def test_companion_protection_and_batch_collisions_before_write(tmp_path):
    log = tmp_path / "job.log"
    wfn = tmp_path / "job.wfn"
    copyfile(WF / "ion.log", log)
    copyfile(WF / "ion.wfn", wfn)
    batch = AutoParser([log], sidecars=True, n_jobs=1)
    for source in (batch[0], batch[0][-1]):
        assert source.check_export("wfn").ok
        check = source.check_export("wfn", write_to_disk=True)
        assert check.failure.code == "output_conflict" and str(wfn) in check.failure.message
    assert (
        batch.check_export("wfn", write_to_disk=True).failures[0].failure.code == "output_conflict"
    )
    assert wfn.read_bytes() == (WF / "ion.wfn").read_bytes()

    duplicate = AutoParser([WF / "ion.fchk", WF / "ion.out"], n_jobs=1)
    check = duplicate.check_export("wfn", output_dir=tmp_path)
    actual = duplicate.format_transform(
        "wfn", output_dir=tmp_path, write_to_disk=True, return_report=True
    )
    assert len(check.failures) == 2 and check.failures == actual.failures
    assert all(o.failure.code == "output_conflict" for o in check.failures)
    assert not (tmp_path / "ion.wfn").exists()


def test_batch_prewarm_skips_inputs_without_selected_frames(tmp_path, monkeypatch):
    monkeypatch.setattr(molopconfig, "prewarm_topologies", True)
    inputs = [tmp_path / "one.xyz", tmp_path / "two.xyz"]
    for count, path in enumerate(inputs, 1):
        path.write_text("2\nhydrogen\nH 0 0 0\nH 0 0 0.74\n" * count, encoding="utf-8")
    batch = AutoParser(inputs, n_jobs=1)
    checked = batch.check_export("sdf", frame=1, n_jobs=2)
    assert len(checked.succeeded) == len(checked.failures) == 1
    assert checked.succeeded[0].file_path == str(inputs[1])
    assert checked.failures[0].failure.code == "invalid_frame"
    checked = batch.check_export("sdf", frame=1, n_jobs=1, output_dir=tmp_path)
    assert not list(tmp_path.glob("*.sdf"))
    report = batch.format_transform(
        "sdf", frame=1, n_jobs=2, output_dir=tmp_path, write_to_disk=True, return_report=True
    )
    assert report.failures == checked.failures
    assert report.succeeded[0].status == "written"
    assert list(tmp_path.glob("*.sdf")) == [inputs[1].with_suffix(".sdf")]


def _cli(path, *operations):
    return CliRunner().invoke(
        app, ["-q", "parse", str(path), "--n-jobs", "1", "--output-format", "json", *operations]
    )


def test_cli_sidecars_check_and_write_report(tmp_path):
    parsed = _cli(XTB, "--sidecars", "--report")
    assert parsed.exit_code == 0, parsed.output
    view = json.loads(parsed.stdout)["calculations"][0]
    assert view["stages"][0]["retained"] == 1
    assert view["sources"][0]["path"] == str(XTB)
    assert (
        "hessian" in next(s for s in view["sources"] if s["kind"] == "hessian")["provided_fields"]
    )
    directory = tmp_path / "新目录"
    options = ["--sidecars", "format-transform", "--format", "wfn", "--output-dir", str(directory)]
    check = _cli(XTB, *options, "--write", "--check", "--occupied-only")
    assert check.exit_code == 0 and not directory.exists(), check.output
    outcome = json.loads(check.stdout)["outcomes"][0]
    assert outcome["status"] == "ready"
    assert outcome["output_paths"] == [str(directory / "stdout.wfn")]
    actual = _cli(XTB, *options, "--report", "--occupied-only")
    assert actual.exit_code == 0 and "END DATA" not in actual.stdout, actual.output
    written = json.loads(actual.stdout)["outcomes"][0]
    assert written["status"] == "written" and written["warnings"] == outcome["warnings"]
    assert "END DATA" in (directory / "stdout.wfn").read_text(encoding="utf-8")


@pytest.mark.parametrize("flag", ["--check", "--report"])
def test_cli_export_report_includes_parse_and_conversion_failures(tmp_path, flag):
    missing = tmp_path / "missing.xyz"
    cmd = ("format-transform", "--format", "wfn", flag)
    all_failed = _cli(missing, *cmd)
    assert all_failed.exit_code == 1, all_failed.output
    assert json.loads(all_failed.stdout)["outcomes"][0]["failure"]["code"] == "parse_missing"
    result = _cli(XTB, "--input", str(missing), "--input", str(WF / "ion.fchk"), *cmd)
    assert result.exit_code == 1, result.output
    report = json.loads(result.stdout)
    assert report["summary"] == {"total": 3, "succeeded": 1, "failed": 2}
    assert {o["failure"]["code"] for o in report["outcomes"] if o["failure"]} == {
        "parse_missing",
        "missing_data",
    }
    assert "END DATA" not in result.stdout


def test_cli_text_reports_include_contributors_and_remediation():
    cli = CliRunner()
    args = ["-q", "parse", str(XTB), "--n-jobs", "1"]
    parsed = cli.invoke(app, [*args, "--sidecars", "--report"])
    assert parsed.exit_code == 0, parsed.output
    assert f"calculation\t{XTB}" in parsed.stdout and "sidecar\thessian\t" in parsed.stdout
    failed = cli.invoke(app, [*args, "format-transform", "--format", "wfn", "--check"])
    assert failed.exit_code == 1, failed.output
    assert "wavefunction.coefficients" in failed.stdout and "sidecars=True" in failed.stdout


@pytest.mark.parametrize("flag", ["--check", "--report"])
def test_cli_report_protects_an_excluded_input_before_directory_creation(tmp_path, flag):
    source = tmp_path / "job.xyz"
    source.write_text("1\ncharge 0 multiplicity 1\nHe 0 0 0\n", encoding="utf-8")
    original = tmp_path / "job.gjf"
    text = "# HF\n\noriginal\n\n1 2\nHe 0 0 0\n\n"
    original.write_text(text, encoding="utf-8")
    missing = tmp_path / "new"
    result = _cli(
        source,
        "--input",
        str(original),
        "filter-value",
        "--target",
        "charge",
        "--value",
        "0",
        "format-transform",
        "--format",
        "gjf",
        "--output-dir",
        str(missing / ".."),
        flag,
    )
    assert result.exit_code == 1, result.output
    (outcome,) = json.loads(result.stdout)["outcomes"]
    assert outcome["failure"]["code"] == "output_conflict"
    assert not missing.exists()
    assert original.read_text(encoding="utf-8") == text


def test_check_never_replaces_existing_outputs_and_actual_report_keeps_successes(tmp_path):
    batch = AutoParser([WF / "gfprint.log", WF / "ion.fchk"], n_jobs=1)
    success = tmp_path / "ion.wfn"
    failure = tmp_path / "gfprint.wfn"
    for path in (success, failure):
        path.write_bytes(b"existing output")
    checked = batch.check_export("wfn", output_dir=tmp_path, n_jobs=2)
    assert len(checked.succeeded) == len(checked.failures) == 1
    assert success.read_bytes() == failure.read_bytes() == b"existing output"
    actual = batch.format_transform(
        "wfn", output_dir=tmp_path, write_to_disk=True, n_jobs=2, return_report=True
    )
    assert actual.failures == checked.failures
    assert actual.succeeded[0].status == "written"
    assert success.read_text(encoding="utf-8") == actual.outputs[str(WF / "ion.fchk")]
    assert failure.read_bytes() == b"existing output"
    assert not list(tmp_path.glob(".molop-*"))
