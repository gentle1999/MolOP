from __future__ import annotations

import json
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import Any, Literal, get_origin, get_type_hints

import click
import pandas as pd
from pydantic import BaseModel, ConfigDict, Field

from molop.cli.shared.frames import parse_frame_selection
from molop.io import AutoParser, codec_registry
from molop.io._output_paths import (
    check_output_paths,
    check_transform_paths,
    model_input_paths,
    protect_input_paths,
    staged_output,
)
from molop.io.codec_types import FileBundle, ParseOptions
from molop.io.codecs._export.prepared import batch_export_context
from molop.io.export_report import ExportFailure, ExportOutcome, ExportReport, export_failure
from molop.io.FileBatchModelDisk import (
    FileBatchModelDisk,
    FilterMode,
    FilterState,
    calculation_error_state,
    normalize_filter_value,
)
from molop.io.frame_selection import FrameSelector
from molop.io.parse_outcomes import BatchParseResult, FileParseOutcome


ReturnKind = Literal["batch", "terminal"]
EffectKind = Literal["pure", "writes-files", "moves-files", "releases-memory"]
OutputFormat = Literal["text", "json"]


class CliUsageError(Exception):
    pass


class CliRuntimeError(Exception):
    pass


class CliModel(BaseModel):
    model_config = ConfigDict(arbitrary_types_allowed=True, frozen=True)


class BatchInputConfig(CliModel):
    pattern: str
    additional_patterns: tuple[str, ...] = ()
    parser_detection: str = "auto"
    n_jobs: int = -1
    output_format: OutputFormat = "text"
    total_charge: int | None = None
    total_multiplicity: int | None = None
    only_extract_structure: bool = False
    only_last_frame: bool = False
    capture_source_evidence: bool = False
    source_encoding: str = "utf-8"
    source_decode_errors: Literal["strict", "surrogateescape"] = "strict"
    release_file_content: bool = True
    force_unit_transform: bool | None = None
    graph_reconstruction_backend: Literal["cpp", "python"] | None = None
    reconstruction_failure_policy: Literal["raise", "return_suspicious"] | None = None
    make_dative_bonds: bool | None = None
    make_stereochemistry: bool | None = None
    report: bool = False
    sidecars: bool | tuple[str, ...] = False

    def parse_options(self) -> ParseOptions:
        return ParseOptions(
            total_charge=self.total_charge,
            total_multiplicity=self.total_multiplicity,
            only_extract_structure=self.only_extract_structure,
            only_last_frame=self.only_last_frame,
            capture_source_evidence=self.capture_source_evidence,
            sidecars=self.sidecars,
            source_encoding=self.source_encoding,
            source_decode_errors=self.source_decode_errors,
            release_file_content=self.release_file_content,
            force_unit_transform=self.force_unit_transform,
            graph_reconstruction_backend=self.graph_reconstruction_backend,
            reconstruction_failure_policy=self.reconstruction_failure_policy,
            make_dative_bonds=self.make_dative_bonds,
            make_stereochemistry=self.make_stereochemistry,
        )

    def parser_input(self) -> str | list[str]:
        if not self.additional_patterns:
            return self.pattern
        return [self.pattern, *self.additional_patterns]


class OperationParams(CliModel):
    def method_kwargs(self, input_config: BatchInputConfig) -> dict[str, Any]:
        return self.model_dump(exclude_none=True)


class FilterStateParams(OperationParams):
    state: FilterState
    negate: bool = False
    n_jobs: int = -1
    mode: FilterMode = "file"


class FilterValueParams(OperationParams):
    target: Literal["charge", "multiplicity", "format"]
    value: str | float | int
    compare: Literal["==", "!=", ">", "<", ">=", "<="] = "=="
    n_jobs: int = -1

    def method_kwargs(self, input_config: BatchInputConfig) -> dict[str, Any]:
        kwargs = super().method_kwargs(input_config)
        try:
            kwargs["value"] = normalize_filter_value(self.target, self.value)
        except ValueError as exc:
            raise CliUsageError(f"--{exc}") from exc
        return kwargs


class FilterByCodecParams(OperationParams):
    codec_id: str
    negate: bool = False
    n_jobs: int = -1
    on_missing: Literal["keep", "drop", "error"] = "drop"


class SampleParams(OperationParams):
    n: int = Field(default=10, ge=0)
    seed: int | None = None


class FormatTransformParams(OperationParams):
    format: str
    output_dir: Path | None = None
    frame: str = "-1"
    embed: bool = True
    write_to_disk: bool | None = None
    check: bool = False
    return_report: bool = False
    n_jobs: int = -1
    format_options: dict[str, Any] = Field(default_factory=dict)

    def method_kwargs(
        self, input_config: BatchInputConfig, *, batch: FileBatchModelDisk[Any] | None = None
    ) -> dict[str, Any]:
        should_write = (
            self.write_to_disk if self.write_to_disk is not None else self.output_dir is not None
        )
        reserved = {
            "format",
            "output_dir",
            "file_path",
            "frame",
            "embed_in_one_file",
            "write_to_disk",
            "check",
            "return_report",
            "n_jobs",
        }
        if conflicts := reserved.intersection(self.format_options):
            raise CliUsageError(f"Reserved format arguments: {', '.join(sorted(conflicts))}")
        kwargs: dict[str, Any] = {
            "format": self.format,
            "output_dir": str(self.output_dir) if self.output_dir is not None else None,
            "frame": parse_cli_frame_selection(self.frame),
            "embed_in_one_file": self.embed,
            "write_to_disk": should_write,
            "n_jobs": self.n_jobs,
            **self.format_options,
        }
        if should_write and self.output_dir is not None and not self.check:
            # Standalone callers can prepare an output directory without a
            # batch. The CLI also has the inputs, so validate them before mkdir.
            if batch is not None and not self.output_dir.exists():
                layouts = codec_registry.default_registry.file_output_layouts(
                    self.format, graph_policy=kwargs.get("graph_policy")
                )
                check_transform_paths(
                    batch,
                    str(self.output_dir),
                    layouts,
                    kwargs["frame"],
                    self.embed,
                    skip_missing_frames=self.return_report,
                    options=self.format_options,
                    capture_inputs=False,
                )
                if layouts[0].members:
                    # Directory writers create their own tree after validation.
                    return kwargs
            self.output_dir.mkdir(parents=True, exist_ok=True)
        return kwargs


class ToSummaryDfParams(OperationParams):
    mode: Literal["file", "frame"] = "frame"
    frame: str = "-1"
    n_jobs: int = -1
    out: Path | None = None
    format: Literal["csv", "json"] = "csv"
    brief: bool = True
    flatten_columns: bool = True
    on_missing_frame: Literal["skip", "error"] = "skip"

    def method_kwargs(self, input_config: BatchInputConfig) -> dict[str, Any]:
        frame_selection = parse_cli_frame_selection(self.frame)
        return {
            "mode": self.mode,
            "frame": frame_selection,
            "n_jobs": self.n_jobs,
            "brief": self.brief,
            "flatten_columns": self.flatten_columns,
            "on_missing_frame": self.on_missing_frame,
        }


class DrawGridImageParams(OperationParams):
    out: Path
    mols_per_row: int = 4
    sub_img_width: int = 200
    sub_img_height: int = 200
    max_mols: int = 16
    use_svg: bool | None = None
    n_jobs: int = -1

    def method_kwargs(self, input_config: BatchInputConfig) -> dict[str, Any]:
        use_svg = self.out.suffix.lower() == ".svg"
        if self.use_svg is not None and self.use_svg != use_svg:
            raise CliUsageError("SVG mode must match the --out file extension.")
        if min(self.mols_per_row, self.sub_img_width, self.sub_img_height, self.max_mols) <= 0:
            raise CliUsageError("Grid dimensions and molecule counts must be positive.")
        return {
            "molsPerRow": self.mols_per_row,
            "subImgSize": (self.sub_img_width, self.sub_img_height),
            "maxMols": self.max_mols,
            "useSVG": use_svg,
            "n_jobs": self.n_jobs,
        }


class GroupByParams(OperationParams):
    key: Literal["detected_format_id", "file_format", "state"] = "detected_format_id"
    n_jobs: int = -1


class CopyToParams(OperationParams):
    output_dir: Path
    n_jobs: int = -1

    def method_kwargs(self, input_config: BatchInputConfig) -> dict[str, Any]:
        return {
            "output_dir": str(self.output_dir),
            "n_jobs": self.n_jobs,
        }


class MoveToParams(CopyToParams):
    pass


Handler = Callable[[FileBatchModelDisk[Any], OperationParams, BatchInputConfig], object]


class OperationSpec(CliModel):
    cli_name: str
    method_name: str
    params_model: type[OperationParams]
    return_kind: ReturnKind
    effect: EffectKind = "pure"
    handler: Handler | None = Field(default=None, exclude=True)


class OperationCall(CliModel):
    spec: OperationSpec
    params: OperationParams

    @property
    def return_kind(self) -> ReturnKind:
        if isinstance(self.params, FilterStateParams) and self.params.mode == "frame":
            return "terminal"
        return self.spec.return_kind


class BatchPlan(CliModel):
    input: BatchInputConfig
    operations: list[OperationCall]


def parse_cli_frame_selection(frame: str) -> FrameSelector:
    try:
        return parse_frame_selection(frame)
    except ValueError as exc:
        raise CliUsageError(str(exc)) from exc


def infer_return_kind(method: Callable[..., Any]) -> ReturnKind:
    hints = get_type_hints(method)
    return_type = hints.get("return")
    if return_type is None:
        raise CliUsageError(f"Cannot expose {method.__name__}: missing return annotation.")
    if _is_file_batch_return(return_type):
        return "batch"
    return "terminal"


def validate_plan(plan: BatchPlan) -> None:
    if plan.input.report and plan.operations:
        raise CliUsageError("--report cannot be combined with operation commands.")
    for index, operation in enumerate(plan.operations):
        is_last = index == len(plan.operations) - 1
        if operation.return_kind == "terminal" and not is_last:
            raise CliUsageError(
                f"{operation.spec.cli_name} returns non-FileBatchModelDisk "
                "and must be the last operation."
            )


def build_plan(input_config: BatchInputConfig, operations: Sequence[OperationCall]) -> BatchPlan:
    plan = BatchPlan(input=input_config, operations=list(operations))
    validate_plan(plan)
    return plan


def execute_plan(plan: BatchPlan) -> object:
    protected_paths: tuple[str, ...] = ()
    parse_failures: tuple[ExportOutcome, ...] = ()
    last = plan.operations[-1].params if plan.operations else None
    out = last.out if isinstance(last, (ToSummaryDfParams, DrawGridImageParams)) else None
    state: object = AutoParser(
        plan.input.parser_input(),
        n_jobs=plan.input.n_jobs,
        parser_detection=plan.input.parser_detection,
        parse_options=plan.input.parse_options(),
        return_report=plan.input.report or bool(plan.operations),
    )
    if isinstance(state, BatchParseResult) and not plan.input.report:
        if isinstance(last, FormatTransformParams) and (last.check or last.return_report):
            # A failed parse never enters the batch. Retain it in a combined
            # CLI report so a partial batch cannot look like a full success.
            parse_failures = tuple(
                ExportOutcome(
                    last.format,
                    item.file_path,
                    "failed",
                    failure=ExportFailure(
                        f"parse_{item.status}",
                        item.failure.message if item.failure else item.status,
                        exception_type=item.failure.exception_type if item.failure else None,
                    ),
                )
                for item in state.failures
            )
            if not state.batch and parse_failures:
                return ExportReport(parse_failures)
        if not state.batch:
            raise CliRuntimeError("No input files parsed successfully. Use --report for details.")
        # Keep even inputs that failed parsing or will be removed by a filter.
        protected_paths = tuple(
            item.file_path for item in state.outcomes if item.status != "missing"
        )
        if plan.input.sidecars:
            protected_paths += tuple(
                path for file in state.batch for path in model_input_paths(file)
            )
        state = state.batch
    with protect_input_paths(protected_paths):
        if out is not None:
            check_output_paths((), [str(out)])
        for operation in plan.operations:
            if not isinstance(state, FileBatchModelDisk):
                raise CliRuntimeError("Invalid state transition: current state is not a batch.")
            state = _execute_operation(state, operation, plan.input)
    if isinstance(state, ExportReport) and parse_failures:
        return ExportReport((*state.outcomes, *parse_failures))
    return state


def render_result(result: object, plan: BatchPlan) -> None:
    if isinstance(result, ExportReport):
        _render_export_report(result, output_format=plan.input.output_format)
        if not result.ok:
            raise click.exceptions.Exit(1)
        return
    if _result_is_file_output_only(plan):
        return

    if isinstance(result, BatchParseResult):
        _render_parse_report(
            result, output_format=plan.input.output_format, calculations=bool(plan.input.sidecars)
        )
        return

    if isinstance(result, FileBatchModelDisk):
        _render_paths(result.file_paths, output_format=plan.input.output_format)
        return

    last = plan.operations[-1] if plan.operations else None
    params = last.params if last is not None else None

    if isinstance(result, pd.DataFrame):
        if not isinstance(params, ToSummaryDfParams):
            _render_json_or_text(result.to_dict(orient="records"), plan.input.output_format)
            return
        _render_summary_df(result, params, plan.input.output_format)
        return

    if isinstance(result, dict):
        if result and all(isinstance(value, FileBatchModelDisk) for value in result.values()):
            groups = {
                str(key): value.file_paths
                for key, value in result.items()
                if isinstance(value, FileBatchModelDisk)
            }
            _render_json_or_text(groups, plan.input.output_format)
            return
        if isinstance(params, FormatTransformParams):
            result = {path: _display_output(data) for path, data in result.items()}
        _render_json_or_text(result, plan.input.output_format)
        return

    if isinstance(params, DrawGridImageParams):
        _write_grid_image(result, params.out)
        click.echo(f"Image written to {params.out}", err=True)
        return

    if result is None:
        return

    if isinstance(result, list):
        if isinstance(params, FilterStateParams) and params.mode == "frame":
            if plan.input.output_format == "json":
                rows = [{"file_path": f.file_path, "frame_id": f.frame_id} for f in result]
                _render_json_or_text(rows, "json")
            else:
                for frame in result:
                    click.echo(f"{frame.file_path}\t{frame.frame_id}")
            return
        _render_json_or_text(result, plan.input.output_format)
        return

    click.echo(str(result))


def _result_is_file_output_only(plan: BatchPlan) -> bool:
    if not plan.operations:
        return False
    params = plan.operations[-1].params
    return isinstance(params, FormatTransformParams) and _format_transform_writes_to_disk(params)


def _format_transform_writes_to_disk(params: FormatTransformParams) -> bool:
    if params.write_to_disk is not None:
        return params.write_to_disk
    return params.output_dir is not None


def _execute_operation(
    batch: FileBatchModelDisk[Any],
    operation: OperationCall,
    input_config: BatchInputConfig,
) -> object:
    if operation.spec.handler is not None:
        return operation.spec.handler(batch, operation.params, input_config)
    method = getattr(batch, operation.spec.method_name)
    if isinstance(operation.params, FormatTransformParams):
        if operation.params.check:
            # CLI checks emit metadata and never consume a second-stage payload.
            with batch_export_context(retain=False):
                return batch.check_export(
                    **operation.params.method_kwargs(input_config, batch=batch)
                )
        if operation.params.return_report:
            try:
                args = operation.params.method_kwargs(input_config, batch=batch)
            except (ValueError, OSError, IndexError) as exc:
                failure = export_failure(exc)
                return ExportReport(
                    tuple(
                        ExportOutcome(operation.params.format, path, "failed", failure=failure)
                        for path in batch.file_paths
                    )
                )
            return method(**args, return_report=True)
        result = method(**operation.params.method_kwargs(input_config, batch=batch))
        failed = [
            path
            for path, blocks in result.items()
            if not blocks or (isinstance(blocks, list) and not all(blocks))
        ]
        if failed:
            raise CliRuntimeError(
                f"Conversion failed for {len(failed)} input(s): {', '.join(failed)}"
            )
        return result
    result = method(**operation.params.method_kwargs(input_config))
    if isinstance(operation.params, CopyToParams):
        failures = [
            f"{path}: {outcome}"
            for path, outcome in zip(batch.file_paths, result, strict=True)
            if isinstance(outcome, Exception)
        ]
        if failures:
            raise CliRuntimeError(f"{operation.spec.cli_name} failed: " + "\n".join(failures))
    return result


def parse_dynamic_options(tokens: Sequence[str], *, format_id: str | None = None) -> dict[str, Any]:
    """Decode CLI values using the same writer signatures as option completion."""
    if not tokens:
        return {}
    formats = [format_id] if format_id else codec_registry.get_supported_writer_formats()
    kinds: dict[str, set[str]] = {}
    for target in formats:
        for spec in codec_registry.get_writer_option_specs(target):
            for name in (spec.name, *spec.aliases):
                kinds.setdefault(name, set()).update(spec.value_kinds)
    options: dict[str, Any] = {}
    index = 0
    while index < len(tokens):
        token = tokens[index]
        if not token.startswith("--"):
            raise CliUsageError(
                f"Unexpected dynamic format argument: {token}. Use --option value or --flag syntax."
            )

        name, separator, inline = token[2:].partition("=")
        key = name.replace("-", "_")
        if not key:
            raise CliUsageError("Dynamic format option name cannot be empty.")
        index += 1

        if separator:
            options[key] = _coerce_dynamic_value(key, inline, kinds.get(key, set()))
            continue
        if key.startswith("no_"):
            options[key[3:]] = False
            continue

        if index >= len(tokens) or tokens[index].startswith("--"):
            options[key] = True
            continue

        options[key] = _coerce_dynamic_value(key, tokens[index], kinds.get(key, set()))
        index += 1

    return options


def _coerce_dynamic_value(key: str, value: str, kinds: set[str]) -> object:
    containers = kinds & {"array", "object"}
    if containers and (
        kinds == containers
        or ("array" in containers and value.lstrip().startswith("["))
        or ("object" in containers and value.lstrip().startswith("{"))
    ):
        name = key.replace("_", "-")
        try:
            parsed = json.loads(value)
        except json.JSONDecodeError as exc:
            if "text" in kinds and len(value.splitlines()) > 1:
                return value  # A native document may start with a bracketed title.
            raise CliUsageError(f"Invalid --{name} JSON. {exc.msg}") from exc
        if ("array" in containers and isinstance(parsed, list)) or (
            "object" in containers and isinstance(parsed, dict)
        ):
            return parsed
        raise CliUsageError(f"--{name} expects a JSON {' or '.join(sorted(containers))}.")
    if "text" in kinds and "scalar" not in kinds:
        return value
    lowered = value.lower()
    if lowered == "true":
        return True
    if lowered == "false":
        return False
    if lowered == "none" or lowered == "null":
        return None
    try:
        return int(value)
    except ValueError:
        pass
    try:
        return float(value)
    except ValueError:
        return value


def _is_file_batch_return(return_type: object) -> bool:
    origin = get_origin(return_type)
    if return_type is FileBatchModelDisk or origin is FileBatchModelDisk:
        return True
    return isinstance(return_type, str) and return_type.startswith("FileBatchModelDisk")


def _render_paths(paths: list[str], *, output_format: OutputFormat) -> None:
    if output_format == "json":
        click.echo(json.dumps(paths, indent=2))
        return
    for path in paths:
        click.echo(path)


def _display_output(value: object) -> object:
    """Expose text previews without printing binary dependencies or their repr."""
    if isinstance(value, FileBundle):
        return {
            name: {"binary_bytes": len(data)} if isinstance(data, bytes) else data
            for name, data in value.items()
        }
    if isinstance(value, list):
        return [_display_output(item) for item in value]
    return value


def _render_json_or_text(value: object, output_format: OutputFormat) -> None:
    if output_format == "json":
        click.echo(json.dumps(value, indent=2, sort_keys=True, default=str))
        return
    if isinstance(value, dict):
        for key, item in value.items():
            click.echo(f"{key}\t{item}")
        return
    if isinstance(value, list):
        for item in value:
            click.echo(item)
        return
    click.echo(str(value))


def _render_export_report(report: ExportReport, *, output_format: OutputFormat) -> None:
    if output_format == "json":
        click.echo(json.dumps(report.to_dict(), indent=2, sort_keys=True))
        return
    click.echo(
        f"total={len(report.outcomes)}\tsucceeded={len(report.succeeded)}\tfailed={len(report.failures)}"
    )
    click.echo("status\tformat\tpath\toutputs\tmessage")
    for item in report.outcomes:
        notes = [note.message for note in item.warnings]
        if item.failure:
            notes.append(item.failure.message)
            if item.failure.hint:
                notes.append(item.failure.hint)
        click.echo(
            f"{item.status}\t{item.format}\t{item.file_path}\t{', '.join(item.output_paths)}\t{' '.join(notes)}"
        )


def _render_parse_report(
    report: BatchParseResult[object, object],
    *,
    output_format: OutputFormat,
    calculations: bool = False,
) -> None:
    outcomes = [_parse_outcome_payload(outcome) for outcome in report.outcomes]
    summary = {
        "total": len(outcomes),
        "succeeded": len(report.succeeded),
        "failed": len(report.failures),
    }
    payload: dict[str, Any] = {
        "summary": summary,
        "outcomes": outcomes,
    }
    if calculations and isinstance(report.batch, FileBatchModelDisk):
        payload["calculations"] = [
            {
                "sources": [dict(role=s.role, **s.model_dump()) for s in view.sources],
                "stages": [
                    {"index": s.index, "frame_count": s.frame_count, "retained": len(s.frames)}
                    for s in view.stages
                ],
            }
            for view in report.batch.calculations
        ]
    if output_format == "json":
        click.echo(json.dumps(payload, indent=2, sort_keys=True))
        return

    click.echo(
        f"total={summary['total']}\tsucceeded={summary['succeeded']}\tfailed={summary['failed']}"
    )
    click.echo("status\tformat\tpath\tmessage")
    for outcome in outcomes:
        failure = outcome["failure"]
        message = failure["message"] if isinstance(failure, dict) else ""
        click.echo(
            f"{outcome['status']}\t{outcome['detected_format'] or ''}\t"
            f"{outcome['file_path']}\t{message}"
        )
    for item in payload.get("calculations", []):
        sources = item["sources"]
        click.echo(f"calculation\t{sources[0]['path']}\tstages={len(item['stages'])}")
        for s in sources[1:]:
            fields = (*s.get("provided_fields", ()), *s.get("merged_fields", ()))
            click.echo(
                f"sidecar\t{s['kind']}\t{s['path']}\tfields={','.join(fields)}\tchecked={','.join(s.get('checked_fields', ()))}"
            )


def _parse_outcome_payload(outcome: FileParseOutcome[object]) -> dict[str, object]:
    failure = outcome.failure
    return {
        "input_index": outcome.input_index,
        "file_path": outcome.file_path,
        "status": outcome.status,
        "detected_format": outcome.detected_format,
        "warnings": [
            {"code": warning.code, "message": warning.message} for warning in outcome.warnings
        ],
        "failure": (
            {
                "kind": failure.kind,
                "message": failure.message,
                "reader_format": failure.reader_format,
                "exception_type": failure.exception_type,
            }
            if failure is not None
            else None
        ),
    }


def _render_summary_df(
    df: pd.DataFrame, params: ToSummaryDfParams, output_format: OutputFormat
) -> None:
    if params.out is not None:
        with staged_output(params.out) as path:
            if params.format == "json":
                df.to_json(path, orient="records", force_ascii=True, indent=2, double_precision=15)
            else:
                df.to_csv(path, index=False)
        click.echo(f"Summary written to {params.out}", err=True)
        return
    if output_format == "json" or params.format == "json":
        click.echo(df.to_json(orient="records", force_ascii=True, indent=2, double_precision=15))
    else:
        click.echo(df.to_csv(index=False))


def _write_grid_image(image: object, out: Path) -> None:
    from molop.visualization.grid import write_grid_image

    try:
        write_grid_image(image, out)
    except ValueError as exc:
        raise CliRuntimeError(str(exc)) from exc


def _group_key(diskfile: Any, key: str) -> str:
    if key == "detected_format_id":
        fmt = getattr(diskfile, "detected_format_id", "unknown")
        return fmt if fmt is not None else "unknown"
    if key == "file_format":
        return diskfile.file_format
    if key == "state":
        if not diskfile:
            return "unknown"
        error = calculation_error_state(diskfile)
        if error is True:
            return "error"
        if any(getattr(frame, "is_TS", False) for frame in diskfile):
            return "ts"
        if error is False:
            return "normal"
        return "unknown"
    return "unknown"


def _groupby_handler(
    batch: FileBatchModelDisk[Any],
    params: OperationParams,
    input_config: BatchInputConfig,
) -> object:
    typed = _ensure_params(params, GroupByParams)
    return batch.groupby(
        key_func=lambda diskfile: _group_key(diskfile, typed.key), n_jobs=typed.n_jobs
    )


def _ensure_params(params: OperationParams, expected_type: type[Any]) -> Any:
    if not isinstance(params, expected_type):
        raise CliRuntimeError(f"Expected {expected_type.__name__}, got {type(params).__name__}")
    return params


def _method(name: str) -> Callable[..., Any]:
    method = getattr(FileBatchModelDisk, name)
    if not callable(method):
        raise TypeError(f"{name} is not callable")
    return method


def _spec(
    cli_name: str,
    method_name: str,
    params_model: type[OperationParams],
    *,
    effect: EffectKind = "pure",
    return_kind: ReturnKind | None = None,
    handler: Handler | None = None,
) -> OperationSpec:
    if return_kind is None:
        return_kind = infer_return_kind(_method(method_name))
    return OperationSpec(
        cli_name=cli_name,
        method_name=method_name,
        params_model=params_model,
        return_kind=return_kind,
        effect=effect,
        handler=handler,
    )


OPERATION_REGISTRY: dict[str, OperationSpec] = {
    spec.cli_name: spec
    for spec in (
        _spec("filter-state", "filter_state", FilterStateParams, return_kind="batch"),
        _spec("filter-value", "filter_value", FilterValueParams),
        _spec("filter-by-codec", "filter_by_codec_id", FilterByCodecParams),
        _spec("sample", "sample", SampleParams),
        _spec(
            "format-transform",
            "format_transform",
            FormatTransformParams,
            effect="writes-files",
        ),
        _spec("to-summary-df", "to_summary_df", ToSummaryDfParams),
        _spec(
            "draw-grid-image",
            "draw_grid_image",
            DrawGridImageParams,
            effect="writes-files",
            return_kind="terminal",
        ),
        _spec(
            "groupby",
            "groupby",
            GroupByParams,
            return_kind="terminal",
            handler=_groupby_handler,
        ),
        _spec(
            "copy-to",
            "copy_to",
            CopyToParams,
            effect="writes-files",
            return_kind="terminal",
        ),
        _spec(
            "move-to",
            "move_to",
            MoveToParams,
            effect="moves-files",
            return_kind="terminal",
        ),
    )
}


def registered_operations_help() -> str:
    return "\n".join(f"  {name}" for name in sorted(OPERATION_REGISTRY))
