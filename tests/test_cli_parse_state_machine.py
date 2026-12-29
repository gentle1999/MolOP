from __future__ import annotations

import csv
import json
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from shutil import copyfile

import click
import pytest
from click.shell_completion import _resolve_context, _resolve_incomplete
from click.testing import CliRunner

import molop.cli.state_machine as state_machine
from molop.cli.app import app
from molop.cli.state_machine import (
    OPERATION_REGISTRY,
    BatchInputConfig,
    CliUsageError,
    FilterStateParams,
    OperationCall,
    ToSummaryDfParams,
    build_plan,
    parse_dynamic_options,
)
from molop.config import molopconfig
from molop.io.FileBatchModelDisk import FileBatchModelDisk
from molop.io.parse_outcomes import BatchParseResult, FileParseOutcome


runner = CliRunner()


def test_top_level_only_exposes_parse_business_command() -> None:
    result = runner.invoke(app, ["--help"])

    assert result.exit_code == 0
    assert "parse" in result.stdout
    for old_command in (
        "summary",
        "transform",
        "visualize",
        "filter-by-codec",
        "sample",
        "stats",
        "groupby",
    ):
        assert old_command not in result.stdout


def test_global_max_jobs_sets_process_worker_ceiling(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(molopconfig, "max_jobs", None)
    monkeypatch.setattr(state_machine, "AutoParser", lambda *_args, **_kwargs: FileBatchModelDisk())

    result = runner.invoke(app, ["--max-jobs", "3", "-q", "parse", "dummy.xyz"])

    assert result.exit_code == 0, result.output
    assert molopconfig.max_jobs == 3


def test_global_max_jobs_rejects_non_positive_values() -> None:
    result = runner.invoke(app, ["--max-jobs", "0", "parse", "dummy.xyz"])

    assert result.exit_code != 0
    assert "x>=1" in result.output


def test_parse_operation_is_registered_as_click_command() -> None:
    result = runner.invoke(app, ["parse", "dummy.log", "format-transform", "--help"])

    assert result.exit_code == 0
    assert "--format" in result.stdout
    assert "--output-dir" in result.stdout


def test_parse_help_exposes_public_parse_options() -> None:
    result = runner.invoke(app, ["parse", "--help"])

    assert result.exit_code == 0
    for option in (
        "--input",
        "--total-charge",
        "--total-multiplicity",
        "--only-extract-structure",
        "--only-last-frame",
        "--capture-source-evidence",
        "--sidecars",
        "--sidecar PATH",
        "--source-encoding",
        "--source-decode-errors",
        "--keep-file-content",
        "--force-unit-transform",
        "--graph-reconstruction-backend",
        "--make-dative-bonds",
        "--report",
    ):
        assert option in result.stdout


def test_dynamic_format_options_parse_generic_click_extras() -> None:
    assert parse_dynamic_options(
        ["--graph-policy", "prefer", "--strict", "--no-cache", "--charge", "0"]
    ) == {
        "graph_policy": "prefer",
        "strict": True,
        "cache": False,
        "charge": 0,
    }


def test_cli_decodes_structured_options_and_preserves_literal_text_by_writer():
    assert parse_dynamic_options(
        ["--options", '{"nprocshared": 3}', "--suffix", "001", "--route", "#p HF/3-21g"],
        format_id="gjf",
    ) == {"options": {"nprocshared": 3}, "suffix": "001", "route": "#p HF/3-21g"}
    assert parse_dynamic_options(["--comment", "[1, 2]"], format_id="xyz") == {"comment": "[1, 2]"}
    assert parse_dynamic_options(["--kpoints", "[2, 3, 4]"], format_id="kpoints") == {
        "kpoints": [2, 3, 4]
    }
    raw = "[mesh]\n0\nGamma\n2 3 4\n0 0 0\n"
    assert parse_dynamic_options(["--kpoints", raw], format_id="kpoints") == {"kpoints": raw}


@pytest.mark.parametrize(
    ("target", "value", "expected"),
    [
        ("incar", '{"NSW":0,"LWAVE":false}', "NSW = 0\nLWAVE = .FALSE.\n"),
        ("incar", "NSW = 1 ! ionic step\n", "NSW = 1 ! ionic step\n"),
        ("kpoints", "[2,2,1]", "MolOP KPOINTS\n0\nGamma\n2 2 1\n0 0 0\n"),
        (
            "kpoints",
            '{"mesh":[4,3,1],"scheme":"mp","title":"001"}',
            "001\n0\nMonkhorst-Pack\n4 3 1\n0 0 0\n",
        ),
    ],
)
def test_cli_vasp_controls_check_and_write(tmp_path, target, value, expected):
    source = tmp_path / "source.xyz"
    source.write_text("1\nHe\nHe 0 0 0\n")
    output = tmp_path / "next"
    args = [
        "-q",
        "parse",
        str(source),
        "--output-format",
        "json",
        "format-transform",
        "--format",
        target,
        "--output-dir",
        str(output),
        f"--{target}={value}",
    ]
    plan = runner.invoke(app, [*args, "--check"])
    assert plan.exit_code == 0, plan.output
    assert not output.exists()
    written = runner.invoke(app, [*args, "--report"])
    assert written.exit_code == 0, written.output
    path = output / f"source.{target}"
    for result, status in ((plan, "ready"), (written, "written")):
        (item,) = json.loads(result.stdout)["outcomes"]
        assert item["status"] == status
        assert item["writer_modes"] == ["settings"]
        assert item["output_paths"] == [str(path)]
    assert path.read_text() == expected


def test_cli_directory_writer_preview_and_disk_share_the_same_plan(tmp_path):
    source = tmp_path / "POSCAR"
    source.write_text("Hydrogen\n1\n8 0 0\n0 8 0\n0 0 8\nH\n1\nDirect\n0 0 0\n")
    potential = tmp_path / "H.pot"
    raw = b"PAW_PBE H synthetic\r\n\xff\x00\r\nEnd of Dataset\r\n"
    potential.write_bytes(raw)
    output = tmp_path / "next"
    args = [
        "-q",
        "parse",
        str(source),
        "--output-format",
        "json",
        "format-transform",
        "--format",
        "vaspinp",
        "--incar",
        '{"NSW":0}',
        "--kpoints",
        "[2,2,1]",
        "--potcar",
        str(potential),
        "--require-potcar",
    ]
    preview = runner.invoke(app, args)
    assert preview.exit_code == 0, preview.output
    data = json.loads(preview.stdout)[str(source)]
    assert "synthetic" not in preview.stdout
    assert data["POTCAR"] == {"binary_bytes": len(raw)}
    assert data["INCAR"] == "NSW = 0\n" and "2 2 1" in data["KPOINTS"]
    args.extend(["--output-dir", str(output)])
    plan = runner.invoke(app, [*args, "--check"])
    assert plan.exit_code == 0, plan.output
    assert not output.exists()
    written = runner.invoke(app, [*args, "--report"])
    assert written.exit_code == 0, written.output
    directory = output / "POSCAR.vaspinp"
    for result, status in ((plan, "ready"), (written, "written")):
        (item,) = json.loads(result.stdout)["outcomes"]
        assert item["status"] == status
        assert item["writer_modes"] == ["mesh"]
        assert set(item["output_paths"]) == {str(directory / name) for name in data}
        assert "synthetic" not in result.stdout
    assert (directory / "POTCAR").read_bytes() == raw
    for name in ("POSCAR", "INCAR", "KPOINTS"):
        assert (directory / name).read_text() == data[name]


def test_cli_directory_writer_does_not_create_a_partial_directory(tmp_path):
    source = tmp_path / "source.xyz"
    source.write_text("1\nHe\nHe 0 0 0\n")
    output = tmp_path / "not-created"
    args = [
        "-q",
        "parse",
        str(source),
        "--output-format",
        "json",
        "format-transform",
        "--format",
        "vaspinp",
        "--incar",
        '{"KSPACING":0.3}',
        "--output-dir",
        str(output),
    ]
    for mode in ("--check", "--report"):
        result = runner.invoke(app, [*args, mode])
        (item,) = json.loads(result.stdout)["outcomes"]
        assert item["status"] == "failed" and "cell" in item["failure"]["missing"]
        assert not output.exists()


def test_format_transform_completes_writer_formats() -> None:
    command = app.commands["parse"].commands["format-transform"]
    format_option = next(param for param in command.params if param.name == "target_format")
    ctx = click.Context(command)

    completions = format_option.shell_complete(ctx, "g")

    assert [item.value for item in completions] == ["gjf"]


@pytest.mark.parametrize(
    "target,options,prefix,expected,help_text",
    [
        (
            "sdf",
            [],
            "--e",
            ["--embed-bond-orders", "--embed-nmr", "--embed-populations", "--engine"],
            "Rendering backend used to generate the target format. Default: 'rdkit'.",
        ),
        ("orcainp", [], "--max", ["--maxcore"], None),
        ("sdf", ["--engine"], "o", ["openbabel"], "Use Open Babel for rendering."),
    ],
    ids=["sdf-options", "orca-options", "sdf-engine"],
)
def test_format_transform_dynamic_completions(target, options, prefix, expected, help_text):
    command = app.commands["parse"].commands["format-transform"]
    extra_arg = next(param for param in command.params if param.name == "extra_args")
    ctx = click.Context(command)
    ctx.params["target_format"] = target
    ctx.args = ["--format", target, *options]
    completions = extra_arg.shell_complete(ctx, prefix)
    assert [item.value for item in completions] == expected
    if help_text is not None:
        assert completions[-1].help == help_text


def test_format_transform_dynamic_completion_protocol_includes_help() -> None:
    args = [
        "parse",
        "dummy.log",
        "format-transform",
        "--format",
        "sdf",
    ]
    ctx = _resolve_context(app, {}, "molop", args.copy())
    obj, incomplete = _resolve_incomplete(ctx, args.copy(), "--e")

    completions = obj.shell_complete(ctx, incomplete)
    completions_by_value = {item.value: item for item in completions}

    assert "--embed" in completions_by_value
    assert "--engine" in completions_by_value
    assert (
        completions_by_value["--engine"].help
        == "Rendering backend used to generate the target format. Default: 'rdkit'."
    )


def test_format_transform_completes_dynamic_option_values_via_click_protocol() -> None:
    args = [
        "parse",
        "dummy.log",
        "format-transform",
        "--format",
        "sdf",
        "--engine",
    ]
    ctx = _resolve_context(app, {}, "molop", args.copy())
    obj, incomplete = _resolve_incomplete(ctx, args.copy(), "o")

    completions = obj.shell_complete(ctx, incomplete)

    assert [item.value for item in completions] == ["openbabel"]


def test_completion_show_prints_shell_source() -> None:
    result = runner.invoke(app, ["completion", "show", "--shell", "bash"])

    assert result.exit_code == 0
    assert "_molop_completion" in result.stdout
    assert "_MOLOP_COMPLETE=bash_complete" in result.stdout


def test_completion_install_writes_shell_source(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("HOME", str(tmp_path))

    result = runner.invoke(app, ["completion", "install", "--shell", "fish"])

    assert result.exit_code == 0
    target = tmp_path / ".config" / "fish" / "completions" / "molop.fish"
    assert target.exists()
    assert "_MOLOP_COMPLETE=fish_complete" in target.read_text(encoding="utf-8")


def test_completion_install_overwrites_existing_shell_registration(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("HOME", str(tmp_path))
    bashrc = tmp_path / ".bashrc"
    bashrc.write_text(
        "\n".join(
            [
                "export KEEP_ME=1",
                "# >>> molop completion >>>",
                "source /tmp/old-molop-completion.bash",
                "# <<< molop completion <<<",
                "alias ll='ls -la'",
                "",
            ]
        ),
        encoding="utf-8",
    )
    target = tmp_path / ".config" / "molop" / "completions" / "bash" / "molop.bash"
    target.parent.mkdir(parents=True)
    target.write_text("old completion source", encoding="utf-8")

    first = runner.invoke(app, ["completion", "install", "--shell", "bash"])
    second = runner.invoke(app, ["completion", "install", "--shell", "bash"])

    assert first.exit_code == 0
    assert second.exit_code == 0
    assert "_MOLOP_COMPLETE=bash_complete" in target.read_text(encoding="utf-8")

    rc_source = bashrc.read_text(encoding="utf-8")
    assert "export KEEP_ME=1" in rc_source
    assert "alias ll='ls -la'" in rc_source
    assert "/tmp/old-molop-completion.bash" not in rc_source
    assert rc_source.count("# >>> molop completion >>>") == 1
    assert str(target) in rc_source


def test_registry_marks_chainable_and_terminal_operations() -> None:
    assert OPERATION_REGISTRY["filter-state"].return_kind == "batch"
    assert OPERATION_REGISTRY["sample"].return_kind == "batch"
    assert OPERATION_REGISTRY["format-transform"].return_kind == "terminal"
    assert OPERATION_REGISTRY["to-summary-df"].return_kind == "terminal"


def test_filter_state_frame_mode_reports_only_matching_frames() -> None:
    path = Path("tests/test_files/orca/output_files/local/test_ts_reopt_optts_orca.out").resolve()
    args = ["-q", "parse", str(path)]
    filters = [
        "filter-state",
        "--state",
        "normal",
        "filter-state",
        "--state",
        "ts",
        "--mode",
        "frame",
    ]
    text = runner.invoke(app, [*args, *filters])
    assert text.exit_code == 0, text.output
    assert text.stdout.splitlines() == [f"{path}\t0", f"{path}\t2"]

    args.extend(["--output-format", "json"])
    inverse = runner.invoke(app, [*args, *filters, "--negate"])
    assert inverse.exit_code == 0, inverse.output
    assert json.loads(inverse.stdout) == [{"file_path": str(path), "frame_id": 1}]
    empty = runner.invoke(app, [*args, "filter-state", "--state", "error", "--mode", "frame"])
    assert empty.exit_code == 0, empty.output
    assert json.loads(empty.stdout) == []


@pytest.mark.parametrize(
    "config,operations,message",
    [
        (
            BatchInputConfig(pattern="tests/test_files/orca/single_point_inputs/h2_grad_orca.inp"),
            [
                OperationCall(
                    spec=OPERATION_REGISTRY["to-summary-df"], params=ToSummaryDfParams(mode="frame")
                ),
                OperationCall(
                    spec=OPERATION_REGISTRY["filter-state"],
                    params=FilterStateParams(state="normal"),
                ),
            ],
            "must be the last operation",
        ),
        (
            BatchInputConfig(pattern="dummy.log"),
            [
                OperationCall(
                    spec=OPERATION_REGISTRY["filter-state"],
                    params=FilterStateParams(state="ts", mode="frame"),
                ),
                OperationCall(
                    spec=OPERATION_REGISTRY["sample"], params=state_machine.SampleParams(n=1)
                ),
            ],
            "must be the last operation",
        ),
        (
            BatchInputConfig(pattern="dummy.log", report=True),
            [
                OperationCall(
                    spec=OPERATION_REGISTRY["sample"], params=state_machine.SampleParams(n=1)
                )
            ],
            "--report cannot be combined",
        ),
    ],
    ids=["terminal-before-batch", "frames-before-batch", "report-with-operation"],
)
def test_invalid_plans_are_rejected_before_reading_files(monkeypatch, config, operations, message):
    def fail_if_called(*args, **kwargs):
        pytest.fail("AutoParser must not be called for invalid plans")

    monkeypatch.setattr(state_machine, "AutoParser", fail_if_called)
    with pytest.raises(CliUsageError, match=message):
        build_plan(config, operations)


def test_parse_options_are_forwarded_as_one_immutable_snapshot(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    captured: dict[str, object] = {}

    def _capture_auto_parser(file_path, **kwargs):
        captured["file_path"] = file_path
        captured.update(kwargs)
        return FileBatchModelDisk()

    monkeypatch.setattr(state_machine, "AutoParser", _capture_auto_parser)
    config = BatchInputConfig(
        pattern="first.log",
        additional_patterns=("second.out", "inputs/*.xyz"),
        parser_detection="g16log",
        n_jobs=3,
        total_charge=-1,
        total_multiplicity=2,
        only_extract_structure=True,
        only_last_frame=True,
        capture_source_evidence=True,
        source_encoding="utf-16",
        source_decode_errors="surrogateescape",
        release_file_content=False,
        force_unit_transform=True,
        graph_reconstruction_backend="python",
        reconstruction_failure_policy="return_suspicious",
        make_dative_bonds=False,
    )

    state_machine.execute_plan(build_plan(config, []))

    assert captured["file_path"] == ["first.log", "second.out", "inputs/*.xyz"]
    assert captured["n_jobs"] == 3
    assert captured["parser_detection"] == "g16log"
    assert captured["return_report"] is False
    options = captured["parse_options"]
    assert options.total_charge == -1
    assert options.total_multiplicity == 2
    assert options.only_extract_structure is True
    assert options.only_last_frame is True
    assert options.capture_source_evidence is True
    assert options.source_encoding == "utf-16"
    assert options.source_decode_errors == "surrogateescape"
    assert options.release_file_content is False
    assert options.force_unit_transform is True
    assert options.graph_reconstruction_backend == "python"
    assert options.reconstruction_failure_policy == "return_suspicious"
    assert options.make_dative_bonds is False


def test_cli_companion_paths_and_discovery(monkeypatch: pytest.MonkeyPatch) -> None:
    observed = []

    def _capture(*args, **kwargs):
        observed.append(kwargs["parse_options"].sidecars)
        return FileBatchModelDisk()

    monkeypatch.setattr(state_machine, "AutoParser", _capture)
    for args in (
        ["job.out"],
        ["job.out", "--sidecars"],
        ["--sidecar", "job.hess", "job.out", "--sidecar=job.json"],
    ):
        result = runner.invoke(app, ["-q", "parse", *args])
        assert result.exit_code == 0, result.output
    assert observed == [False, True, ("job.hess", "job.json")]
    for args in (
        ["--sidecars", "--sidecar", "job.json"],
        ["--sidecar", " "],
    ):
        result = runner.invoke(app, ["-q", "parse", "job.out", *args])
        assert result.exit_code == 2
        assert "--sidecar" in result.output


def test_source_decode_error_policy_is_available_from_cli(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    captured: dict[str, object] = {}

    def _capture_auto_parser(_file_path, **kwargs):
        captured.update(kwargs)
        return FileBatchModelDisk()

    monkeypatch.setattr(state_machine, "AutoParser", _capture_auto_parser)
    result = runner.invoke(
        app,
        ["-q", "parse", "--source-decode-errors", "surrogateescape", "dummy.log"],
    )

    assert result.exit_code == 0, result.output
    options = captured["parse_options"]
    assert options.source_decode_errors == "surrogateescape"


def test_parse_report_renders_all_input_outcomes_as_json(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    batch = FileBatchModelDisk()
    report = BatchParseResult(
        batch=batch,
        outcomes=(
            FileParseOutcome(
                file_path="/tmp/first.xyz",
                status="ok",
                detected_format="xyz",
                input_index=0,
            ),
            FileParseOutcome(
                file_path="/tmp/missing.xyz",
                status="missing",
                input_index=1,
            ),
        ),
    )
    captured: dict[str, object] = {}

    def _return_report(file_path, **kwargs):
        captured["file_path"] = file_path
        captured.update(kwargs)
        return report

    monkeypatch.setattr(state_machine, "AutoParser", _return_report)

    result = runner.invoke(
        app,
        [
            "-q",
            "parse",
            "first.xyz",
            "--input",
            "missing.xyz",
            "--report",
            "--output-format",
            "json",
        ],
    )

    assert result.exit_code == 0, result.output
    assert captured["file_path"] == ["first.xyz", "missing.xyz"]
    assert captured["return_report"] is True
    payload = json.loads(result.stdout)
    assert payload["summary"] == {"failed": 1, "succeeded": 1, "total": 2}
    assert [outcome["status"] for outcome in payload["outcomes"]] == ["ok", "missing"]


def test_to_summary_df_params_preserve_all_frame_and_options() -> None:
    params = ToSummaryDfParams(
        frame="all",
        n_jobs=2,
        brief=False,
        flatten_columns=True,
        on_missing_frame="error",
    )

    kwargs = params.method_kwargs(BatchInputConfig(pattern="dummy.log", n_jobs=8))

    assert kwargs == {
        "mode": "frame",
        "frame": "all",
        "n_jobs": 2,
        "brief": False,
        "flatten_columns": True,
        "on_missing_frame": "error",
    }


def test_operation_n_jobs_defaults_to_minus_one_independently_of_parse() -> None:
    input_config = BatchInputConfig(pattern="dummy.log", n_jobs=8)

    assert ToSummaryDfParams().method_kwargs(input_config)["n_jobs"] == -1
    assert (
        state_machine.FormatTransformParams(format="xyz").method_kwargs(input_config)["n_jobs"]
        == -1
    )


def test_parse_filter_sample_outputs_batch_paths_json() -> None:
    result = runner.invoke(
        app,
        [
            "-q",
            "parse",
            "tests/test_files/orca/single_point_inputs/h2_grad_orca.inp",
            "--parser-detection",
            "orcainp",
            "--n-jobs",
            "1",
            "--output-format",
            "json",
            "filter-by-codec",
            "--codec-id",
            "orcainp",
            "sample",
            "--n",
            "1",
            "--seed",
            "1",
        ],
    )

    assert result.exit_code == 0
    paths = json.loads(result.stdout)
    assert len(paths) == 1
    assert paths[0].endswith("h2_grad_orca.inp")


def test_parse_overrides_charge_multiplicity_and_retains_only_last_frame() -> None:
    result = runner.invoke(
        app,
        [
            "-q",
            "parse",
            "tests/test_files/g16log/1.log",
            "--parser-detection",
            "g16log",
            "--n-jobs",
            "1",
            "--total-charge",
            "-1",
            "--total-multiplicity",
            "2",
            "--only-last-frame",
            "to-summary-df",
            "--frame",
            "all",
            "--format",
            "json",
        ],
    )

    assert result.exit_code == 0, result.output
    rows = json.loads(result.stdout)
    assert len(rows) == 1
    assert rows[0]["General.Charge"] == -1
    assert rows[0]["General.Multiplicity"] == 2


def test_parse_format_transform_writes_output(tmp_path: Path) -> None:
    out_dir = tmp_path / "out"
    result = runner.invoke(
        app,
        [
            "-q",
            "parse",
            "tests/test_files/orca/single_point_inputs/h2_grad_orca.inp",
            "--parser-detection",
            "orcainp",
            "--n-jobs",
            "1",
            "format-transform",
            "--format",
            "xyz",
            "--output-dir",
            str(out_dir),
            "--graph-policy",
            "prefer",
        ],
    )

    assert result.exit_code == 0
    assert result.stdout == ""
    assert (out_dir / "h2_grad_orca.xyz").exists()


@pytest.mark.parametrize("issue", ["input", "alias", "duplicate", "frame", "format"])
def test_format_transform_rejects_bad_plan_before_creating_directories(tmp_path, issue):
    source = tmp_path / "水 [1].xyz"
    raw = b"1\nfirst\nHe 0 0 0\n"
    source.write_bytes(raw)
    args = ["-q", "parse", str(source), "--n-jobs", "1"]
    dest = tmp_path
    if issue == "alias":
        dest = tmp_path / "other"
        dest.mkdir()
        (dest / source.name).hardlink_to(source)
    elif issue == "duplicate":
        second = tmp_path / "other" / source.name
        second.parent.mkdir()
        second.write_bytes(raw)
        args += ["--input", str(second)]
    missing = dest / "new"
    out = missing / ".." if issue in {"input", "alias"} else missing / "sub"
    target = "unknown" if issue == "format" else "xyz"
    args += ["format-transform", "--format", target, "--output-dir", str(out)]
    if issue == "frame":
        args += ["--frame", "2"]
    result = runner.invoke(app, args)
    assert result.exit_code != 0 and "Error" in result.output
    assert source.read_bytes() == raw
    assert not missing.exists()


def test_parse_format_transform_no_write_overrides_output_dir(tmp_path: Path) -> None:
    out_dir = tmp_path / "out"
    result = runner.invoke(
        app,
        [
            "-q",
            "parse",
            "tests/test_files/orca/single_point_inputs/h2_grad_orca.inp",
            "--parser-detection",
            "orcainp",
            "--n-jobs",
            "1",
            "format-transform",
            "--format",
            "xyz",
            "--output-dir",
            str(out_dir),
            "--no-write",
            "--graph-policy",
            "prefer",
        ],
    )

    assert result.exit_code == 0
    assert not out_dir.exists()
    assert "h2_grad_orca.inp" in result.stdout
    assert "H" in result.stdout


def test_parse_format_transform_write_without_output_dir_suppresses_stdout(
    tmp_path: Path,
) -> None:
    input_path = tmp_path / "h2.xyz"
    input_path.write_text(
        "2\ncomment\nH 0.0 0.0 0.0\nH 0.0 0.0 0.7\n",
        encoding="utf-8",
    )
    result = runner.invoke(
        app,
        [
            "-q",
            "parse",
            str(input_path),
            "--parser-detection",
            "xyz",
            "--n-jobs",
            "1",
            "format-transform",
            "--format",
            "gjf",
            "--write",
            "--graph-policy",
            "prefer",
        ],
    )

    assert result.exit_code == 0, result.output
    assert result.stdout == ""
    assert (tmp_path / "h2.gjf").exists()


@pytest.mark.parametrize(
    "source,suffixes,software,method,total,reference",
    [
        (
            "qchem/water_mp2.out",
            ("out", "log", "qout", "qcout", "qchemout"),
            "Q-Chem",
            "MP2",
            -75.00228214,
            -74.9643287618,
        ),
        (
            "psi4/water_cp_cc.out",
            ("out", "log", "dat", "psi4out"),
            "Psi4",
            "CCSD(T)",
            pytest.approx(-75.01142088938248, abs=1e-11),
            pytest.approx(-74.96242341322915, abs=1e-11),
        ),
        (
            "pyscf/water_cc.out",
            ("out", "log", "pyscfout", "stdout"),
            "PySCF",
            "CCSD(T)",
            pytest.approx(-75.01310493756512, abs=1e-11),
            pytest.approx(-74.9633190700913, abs=1e-11),
        ),
    ],
    ids=["qchem", "psi4", "pyscf"],
)
def test_cli_summary_recognizes_output_suffixes(
    tmp_path, source, suffixes, software, method, total, reference
):
    fixture = Path(__file__).parent / "test_files" / source
    paths = [copyfile(fixture, tmp_path / f"job-{ext}.{ext}") for ext in suffixes]
    summary = tmp_path / "summary.csv"
    result = runner.invoke(
        app,
        [
            "-q",
            "parse",
            str(tmp_path / "job-*"),
            "--n-jobs",
            "1",
            "to-summary-df",
            "--n-jobs",
            "1",
            "--full",
            "--out",
            str(summary),
        ],
    )
    assert result.exit_code == 0, result.output
    with summary.open(encoding="utf-8", newline="") as output:
        rows = list(csv.DictReader(output))
    assert sorted(Path(row["DiskStorage.FilePath"]) for row in rows) == sorted(paths)
    for row in rows:
        path = row["DiskStorage.FilePath"]
        assert row["Calc Parameter.Software"] == software, path
        assert row["Calc Parameter.Method"] == method, path
        assert float(row["Energy.total_energy.hartree"]) == total, path
        assert float(row["Energy.reference_energy.hartree"]) == reference, path


def test_parse_summary_terminal_writes_csv(tmp_path: Path) -> None:
    out = tmp_path / "summary.csv"
    result = runner.invoke(
        app,
        [
            "-q",
            "parse",
            "tests/test_files/orca/single_point_inputs/h2_grad_orca.inp",
            "--parser-detection",
            "orcainp",
            "--n-jobs",
            "1",
            "to-summary-df",
            "--out",
            str(out),
        ],
    )

    assert result.exit_code == 0
    assert out.exists()
    header = out.read_text(encoding="utf-8").splitlines()[0]
    assert "General.FrameID" in header
    assert "('General', 'FrameID')" not in header


def test_parse_summary_frame_all_flatten_columns(tmp_path: Path) -> None:
    out = tmp_path / "summary.csv"
    result = runner.invoke(
        app,
        [
            "-q",
            "parse",
            "tests/test_files/g16log/1.log",
            "--parser-detection",
            "g16log",
            "--n-jobs",
            "1",
            "to-summary-df",
            "--frame",
            "all",
            "--flatten-columns",
            "--out",
            str(out),
        ],
    )

    assert result.exit_code == 0, result.output
    rows = list(csv.DictReader(out.read_text(encoding="utf-8").splitlines()))
    assert len(rows) > 1
    assert [row["General.FrameID"] for row in rows] == ["0", "1", "2", "3", "4"]


def test_parse_summary_g16_frame_json_terminal_handles_unit_columns() -> None:
    result = runner.invoke(
        app,
        [
            "-q",
            "parse",
            "tests/test_files/g16log/000000000000_000016928457_00_conf_01_ts.107c60f3cfcb.log",
            "--parser-detection",
            "g16log",
            "--n-jobs",
            "1",
            "to-summary-df",
            "--mode",
            "frame",
            "--frame",
            "-1",
            "--format",
            "json",
        ],
    )

    assert result.exit_code == 0, result.output
    rows = json.loads(result.output)
    assert rows[0]["Environment.Temperature.kelvin"] == 298.15
    assert rows[0]["Status.IsError"] is None
    assert rows[0]["General.FrameID"] == 33


def test_old_flat_command_is_removed() -> None:
    result = runner.invoke(
        app, ["summary", "tests/test_files/orca/single_point_inputs/h2_grad_orca.inp"]
    )

    assert result.exit_code != 0
    assert "No such command" in result.output


def test_report_stdout_is_json_even_with_progress_enabled(tmp_path):
    path = tmp_path / "input.xyz"
    path.write_text("1\nsample\nHe 0 0 0\n", encoding="utf-8")
    # Separate OS pipes keep this assertion independent of whether the
    # installed Click test runner combines stderr and stdout by default.
    result = subprocess.run(
        [
            sys.executable,
            "-X",
            "utf8",
            "-c",
            "from molop.cli.app import app\n"
            "from molop.config import molopconfig\n"
            "molopconfig.show_progress_bar = True\n"
            "app()",
            "parse",
            str(path),
            "--report",
            "--n-jobs",
            "1",
            "--output-format",
            "json",
        ],
        cwd=Path(__file__).resolve().parents[1] / "src",
        capture_output=True,
        check=True,
        timeout=60,
    )
    assert json.loads(result.stdout)["summary"] == {"total": 1, "succeeded": 1, "failed": 0}


@pytest.mark.parametrize("suffix", [".svg", ".png"])
def test_cli_grid_writes_a_decodable_image_in_the_requested_format(tmp_path, suffix):
    source = tmp_path / "acid.smi"
    source.write_text("CC(=O)O\n", encoding="utf-8")
    out = tmp_path / "images" / f"grid{suffix}"
    result = runner.invoke(
        app, ["-q", "parse", str(source), "draw-grid-image", "--out", str(out), "--n-jobs", "1"]
    )
    assert result.exit_code == 0, result.output
    if suffix == ".svg":
        assert ET.parse(out).getroot().tag.endswith("}svg")
    else:
        from PIL import Image

        with Image.open(out) as image:
            assert image.format == "PNG"
            image.verify()


@pytest.mark.parametrize(
    "before,after",
    [
        (["filter-value", "--target", "charge", "--value", "2"], []),
        ([], ["--no-use-svg"]),
        ([], ["--max-mols", "0"]),
        ([], ["--sub-img-width", "-1"]),
    ],
)
def test_invalid_grid_requests_do_not_overwrite_an_existing_svg(tmp_path, before, after):
    source = tmp_path / "acid.smi"
    source.write_text("CC(=O)O\n", encoding="utf-8")
    out = tmp_path / "old.svg"
    out.write_bytes(b"previous diagram")
    result = runner.invoke(
        app, ["-q", "parse", str(source), *before, "draw-grid-image", "--out", str(out), *after]
    )
    assert result.exit_code != 0
    assert "Error:" in result.output
    assert out.read_bytes() == b"previous diagram"


@pytest.mark.parametrize(
    "invalid", ["no image", "<svg>unfinished", "<svg-file/>", "<root><svg/></root>", b"\xff<svg/>"]
)
def test_svg_grid_writer_preserves_existing_output_on_invalid_renderer_result(tmp_path, invalid):
    out = tmp_path / "grid.svg"
    original = b'<svg xmlns="http://www.w3.org/2000/svg"/>'
    state_machine._write_grid_image(original, out)
    with pytest.raises(state_machine.CliRuntimeError, match="SVG"):
        state_machine._write_grid_image(invalid, out)
    assert out.read_bytes() == original


@pytest.mark.parametrize("wrapped", [True, False])
def test_grid_writer_handles_raw_and_wrapped_png_data(tmp_path, wrapped):
    from io import BytesIO
    from types import SimpleNamespace

    from PIL import Image

    buf = BytesIO()
    Image.new("RGBA", (31, 21), (0, 255, 0, 255)).save(buf, "PNG")
    out = tmp_path / "grid.jpeg"
    data = buf.getvalue()
    state_machine._write_grid_image(SimpleNamespace(data=data) if wrapped else data, out)
    with Image.open(out) as image:
        assert image.format == "JPEG" and image.size == (31, 21)
    valid = out.read_bytes()
    with pytest.raises((state_machine.CliRuntimeError, OSError)):
        state_machine._write_grid_image(data[:20], out)
    assert out.read_bytes() == valid


def test_grid_does_not_replace_a_read_only_target(tmp_path, monkeypatch):
    import os

    out = tmp_path / "grid.svg"
    out.write_bytes(b"previous")
    monkeypatch.setattr(os, "access", lambda path, mode: False)
    with pytest.raises(PermissionError, match="not writable"):
        state_machine._write_grid_image("<svg/>", out)
    assert out.read_bytes() == b"previous"


@pytest.mark.parametrize("kind", ["png", "csv", "json"])
def test_failed_cli_encoder_does_not_leave_partial_files(tmp_path, kind):
    class BrokenEncoder:
        def save(self, path, **kwargs):
            Path(path).write_bytes(b"partial")
            raise OSError("out of space")

        to_csv = to_json = save

    out = tmp_path / f"report.{kind}"
    out.write_bytes(b"original")
    with pytest.raises(OSError, match="out of space"):
        if kind == "png":
            state_machine._write_grid_image(BrokenEncoder(), out)
        else:
            state_machine._render_summary_df(
                BrokenEncoder(), ToSummaryDfParams(out=out, format=kind), "text"
            )
    assert out.read_bytes() == b"original"
    assert list(tmp_path.iterdir()) == [out]


def test_summary_writer_preserves_symlink_and_infers_compression_from_requested_path(tmp_path):
    import gzip

    import pandas as pd

    target = tmp_path / "previous"
    target.write_bytes(b"old")
    out = tmp_path / "results.csv.gz"
    out.symlink_to(target)
    state_machine._render_summary_df(pd.DataFrame({"n": [3]}), ToSummaryDfParams(out=out), "text")
    assert out.is_symlink()
    with gzip.open(target, "rt") as rows:
        assert rows.read().splitlines() == ["n", "3"]


def test_negative_sample_size_is_a_usage_error():
    result = runner.invoke(app, ["-q", "parse", "missing.smi", "sample", "--n", "-1"])
    assert result.exit_code == 2
    assert "--n" in result.output


def test_cli_format_filter_keeps_numeric_looking_extensions_as_text():
    params = state_machine.FilterValueParams(target="format", value=".001")
    assert params.method_kwargs(BatchInputConfig(pattern="*.001"))["value"] == ".001"


@pytest.mark.parametrize("value", ["text", "nan", "inf"])
def test_cli_numeric_filter_rejects_non_numeric_or_infinite_values(tmp_path, value):
    source = tmp_path / "acid.smi"
    source.write_text("CC(=O)O\n", encoding="utf-8")
    result = runner.invoke(
        app, ["-q", "parse", str(source), "filter-value", "--target", "charge", "--value", value]
    )
    assert result.exit_code != 0
    assert "--value" in result.output


@pytest.mark.parametrize("command", ["to-summary-df", "draw-grid-image"])
def test_cli_protects_input_even_when_filtered_out(tmp_path, command):
    raw = "1\ncharge 0 multiplicity 1\nHe 0 0 0\n"
    path = tmp_path / "source.xyz"
    path.write_text(raw, encoding="utf-8")
    result = runner.invoke(
        app,
        [
            "-q",
            "parse",
            str(path),
            "filter-value",
            "--target",
            "charge",
            "--value",
            "1",
            command,
            "--out",
            str(path),
        ],
    )
    assert result.exit_code != 0
    assert "overwrite input" in result.output
    assert path.read_text(encoding="utf-8") == raw


def test_cli_conversion_failures_do_not_report_success(tmp_path):
    path = tmp_path / "input.xyz"
    path.write_text("1\nsample\nHe 0 0 0\n", encoding="utf-8")
    result = runner.invoke(
        app,
        [
            "-q",
            "parse",
            str(path),
            "format-transform",
            "--format",
            "orcainp",
            "--write",
            "--n-jobs",
            "1",
        ],
    )
    assert result.exit_code != 0
    assert "Conversion failed" in result.output
    assert str(path) in result.output
    assert not path.with_suffix(".inp").exists()


def test_cli_dynamic_argument_cannot_override_no_write(tmp_path):
    path = tmp_path / "input.xyz"
    path.write_text("1\nsample\nHe 0 0 0\n", encoding="utf-8")
    result = runner.invoke(
        app,
        [
            "-q",
            "parse",
            str(path),
            "format-transform",
            "--format",
            "gjf",
            "--no-write",
            "--write-to-disk",
        ],
    )
    assert result.exit_code != 0
    assert "write_to_disk" in result.output
    assert not path.with_suffix(".gjf").exists()


@pytest.mark.parametrize(
    ("options", "lines"),
    [([], ["[H]OC", "[H]O[H:42]"]), (["--no-keep-hydrogens"], ["CO", "O[H:42]"])],
)
def test_cli_smiles_keeps_hydrogen_atoms_unless_compaction_is_requested(tmp_path, options, lines):
    path = tmp_path / "input.smi"
    path.write_text("[H]OC\n[H:42]O[H]\n", encoding="utf-8")
    out = tmp_path / "out"
    out.mkdir()
    result = runner.invoke(
        app,
        [
            "-q",
            "parse",
            str(path),
            "format-transform",
            "--format",
            "smi",
            "--frame",
            "all",
            "--output-dir",
            str(out),
            *options,
        ],
    )
    assert result.exit_code == 0, result.output
    assert (out / path.name).read_text(encoding="utf-8").splitlines() == lines


def test_cli_inline_format_option_preserves_literal_text(tmp_path):
    path = tmp_path / "input.xyz"
    path.write_text("1\nsample\nHe 0 0 0\n", encoding="utf-8")
    result = runner.invoke(
        app, ["-q", "parse", str(path), "format-transform", "--format", "xyz", "--comment=001=02"]
    )
    assert result.exit_code == 0, result.output
    assert "comment 001=02" in result.stdout
    assert parse_dynamic_options(["--comment", "001", "--nprocs=4"]) == {
        "comment": "001",
        "nprocs": 4,
    }


def test_cli_move_failure_returns_error_and_keeps_source(tmp_path):
    src = tmp_path / "input.xyz"
    src.write_text("1\nsample\nHe 0 0 0\n", encoding="utf-8")
    dest = tmp_path / "dest"
    dest.mkdir()
    (dest / src.name).write_text("keep", encoding="utf-8")
    result = runner.invoke(
        app, ["-q", "parse", str(src), "move-to", "--output-dir", str(dest), "--n-jobs", "1"]
    )
    assert result.exit_code != 0
    assert "move-to failed" in result.output
    assert src.exists()
    assert (dest / src.name).read_text(encoding="utf-8") == "keep"


def test_cli_no_successful_inputs_does_not_truncate_summary(tmp_path):
    out = tmp_path / "summary.csv"
    out.write_text("keep", encoding="utf-8")
    result = runner.invoke(
        app, ["-q", "parse", str(tmp_path / "missing.xyz"), "to-summary-df", "--out", str(out)]
    )
    assert result.exit_code != 0
    assert "No input files" in result.output
    assert out.read_text(encoding="utf-8") == "keep"


@pytest.mark.parametrize("operation", ["format-transform", "copy-to", "move-to"])
def test_cli_writers_protect_excluded_inputs(tmp_path, operation):
    dest = tmp_path / "dest"
    dest.mkdir()
    source = tmp_path / "a.xyz"
    source.write_text("1\ncharge 0 multiplicity 1\nHe 0 0 0\n", encoding="utf-8")
    transform = operation == "format-transform"
    target = dest / ("a.gjf" if transform else "a.xyz")
    raw = (
        "# HF\n\noriginal\n\n1 2\nHe 0 0 0\n\n"
        if transform
        else "1\ncharge 1 multiplicity 2\nHe 0 0 0\n"
    )
    target.write_text(raw, encoding="utf-8")
    args = [
        "-q",
        "parse",
        str(source),
        "--input",
        str(target),
        "--n-jobs",
        "1",
        "filter-value",
        "--target",
        "charge",
        "--value",
        "0",
        operation,
        "--output-dir",
        str(dest),
    ]
    if transform:
        args.extend(["--format", "gjf"])
    result = runner.invoke(app, args)
    assert result.exit_code != 0, result.output
    assert "overwrite input" in result.output
    assert target.read_text(encoding="utf-8") == raw
    assert source.exists()
