"""Prepare, render or publish an ordered batch of file conversions."""

from __future__ import annotations

import os
from collections.abc import Iterator
from dataclasses import replace
from itertools import chain
from typing import Any, Protocol, cast

from molop.config import molopconfig, moloplogger
from molop.io import codec_registry
from molop.io._output_paths import (
    check_prepared_paths,
    check_transform_paths,
    transform_output_path,
    write_rendered_files,
)
from molop.io.codec_types import ExportValue, boolean_option
from molop.io.codecs._export.prepared import (
    PreparedBatch,
    PreparedExport,
    accepts_check,
    batch_export_context,
    execute_plans,
    raise_export_failure,
    take_batch_preparation,
    uses_process_workers,
)
from molop.io.codecs._export.refresh import BatchRevisions, ExportSelection
from molop.io.export_report import ExportOutcome, ExportReport, export_failure
from molop.io.frame_selection import FrameSelector, validate_frame_selector
from molop.utils.progressbar import NativeReconstructionConcurrencyError


class _BatchFiles(Protocol):
    def __iter__(self) -> Iterator[Any]: ...

    def __len__(self) -> int: ...


def _reuse_checked_batch(
    source: object,
    checked: ExportReport,
    /,
    *args: Any,
    write_to_disk: bool = False,
    n_jobs: int | None = None,
    return_report: bool = False,
    **options: Any,
) -> dict[str, ExportValue] | ExportReport:
    """Publish only the checked records, with one destination check for the entire batch."""
    report = boolean_option(return_report, "return_report")
    active: tuple[PreparedExport | None, ...] = ()
    effective = checked.outcomes
    try:
        prepared = checked._prepared
        if prepared is None or not checked._belongs_to(source) or not prepared.matches(source):
            raise ValueError("Expected the original check_export report for this batch")
        if args or options:
            raise ValueError(
                "A checked batch cannot change output_dir, frame, embed_in_one_file or "
                "writer options. Call check_export again."
            )
        write_to_disk = boolean_option(write_to_disk, "write_to_disk")
        jobs = prepared.n_jobs if n_jobs is None else n_jobs
        molopconfig.set_n_jobs(jobs, task_count=len(checked.outcomes))
        if prepared.blocked:
            if report:
                return ExportReport(checked.outcomes)
            failure = checked.outcomes[0].failure
            if failure is None:
                raise ValueError("Invalid blocked batch report")
            raise_export_failure(failure)
        if write_to_disk and not prepared.disk:
            raise ValueError("Call check_export with output_dir or write_to_disk=True first")

        with prepared.lock:
            common = codec_registry.BatchWriterOptions()
            revisions = BatchRevisions()
            items = []
            for job, selection, initial in zip(
                cast(_BatchFiles, source), prepared.plans, checked.outcomes, strict=True
            ):
                with common.for_file(), revisions.for_file():
                    items.append(selection.current(job, initial) if selection else initial)
            effective = tuple(items)
            active = tuple(plan.work if plan else None for plan in prepared.plans)
            return _execute_batch(
                effective,
                active,
                inputs=prepared.inputs,
                embed=prepared.embed,
                write_to_disk=write_to_disk,
                jobs=jobs,
                report=report,
            )
    except Exception as exc:
        return _batch_failure(effective, exc, report=report, plans=active)


def _batch_failure(
    items: tuple[ExportOutcome, ...],
    exc: Exception,
    *,
    report: bool,
    plans: tuple[PreparedExport | None, ...],
) -> ExportReport:
    if not report or not items or isinstance(exc, NativeReconstructionConcurrencyError):
        raise exc
    if plans:
        items = tuple(
            plan.selected(item) if plan is not None else item
            for item, plan in zip(items, plans, strict=True)
        )
    failure = export_failure(exc)
    return ExportReport(
        tuple(
            replace(item, status="failed", value=None, failure=failure) if item.ok else item
            for item in items
        )
    )


def _execute_batch(
    items: tuple[ExportOutcome, ...],
    planned: tuple[PreparedExport | None, ...],
    *,
    inputs: tuple[str, ...],
    embed: bool,
    write_to_disk: bool,
    jobs: int,
    report: bool,
) -> dict[str, ExportValue] | ExportReport:
    """Run the prepared files in order and publish only successful conversions."""
    plans = []
    for item, plan in zip(items, planned, strict=True):
        if not item.ok:
            continue
        if plan is None or item.status != "ready":
            raise ValueError("Missing prepared result. Call check_export again.")
        if write_to_disk and plan.destination is None:
            raise ValueError("Missing prepared destinations. Call check_export again.")
        plans.append(plan)
    if write_to_disk:
        check_prepared_paths(
            (plan.destination for plan in plans if plan.destination is not None),
            extra_inputs=inputs,
        )
    execute_plans(plans, n_jobs=jobs)
    outcomes = []
    succeeded = []
    for item, plan in zip(items, planned, strict=True):
        if plan is not None and item.ok:
            item = plan.outcome(item, write_to_disk)
            if item.ok:
                succeeded.append(plan)
                if not report:
                    plan.warn_unreported()
        outcomes.append(item)
    if write_to_disk and succeeded:
        check_prepared_paths(
            (plan.destination for plan in succeeded if plan.destination is not None),
            extra_inputs=inputs,
        )
        write_rendered_files(chain.from_iterable(plan.files() for plan in succeeded))
    if report:
        return ExportReport(tuple(outcomes))
    results: dict[str, ExportValue] = {}
    for item in outcomes:
        if item.file_path is None:
            continue
        if item.failure is not None:
            moloplogger.warning(
                f"Format transform failed for {item.file_path}: {item.failure.message}"
            )
        results[item.file_path] = item.value if item.value is not None else "" if embed else []
    return results


class BatchFormatTransformMixin:
    def check_export(
        self,
        format: str,
        frame: FrameSelector = -1,
        *,
        output_dir: str | os.PathLike[str] | None = None,
        embed_in_one_file: bool = True,
        write_to_disk: bool | None = None,
        n_jobs: int = -1,
        strict: bool = False,
        **kwargs: Any,
    ) -> ExportReport:
        """Preflight the selected exports in order without computing or rendering output.

        Pass the report to this batch's format_transform to execute the plans on demand.
        Reuse refreshes changed records. Pass strict=True to scan array contents
        for edits made through untracked aliases.
        Supply output_dir or write_to_disk=True here to prepare destinations for later use.
        """
        return cast(
            ExportReport,
            self._transform(
                format,
                os.fspath(output_dir) if output_dir is not None else None,
                frame,
                embed_in_one_file,
                output_dir is not None if write_to_disk is None else write_to_disk,
                n_jobs,
                check=True,
                report=True,
                options=kwargs,
                strict=strict,
            ),
        )

    @accepts_check(ExportReport, _reuse_checked_batch)
    def format_transform(
        self,
        format: str | ExportReport,
        output_dir: str | os.PathLike[str] | None = None,
        frame: FrameSelector = -1,
        embed_in_one_file: bool = True,
        write_to_disk: bool = False,
        n_jobs: int = -1,
        *,
        return_report: bool = False,
        **kwargs: Any,
    ) -> dict[str, ExportValue] | ExportReport:
        """Preflight and render by name, or reuse this batch's original check_export report.

        The report keeps the original selection and paths. Edited records
        are checked again, while unchanged records keep their cached results.
        Pass write_to_disk=True to recheck all destinations before publication.
        """
        return self._transform(
            format,
            os.fspath(output_dir) if output_dir is not None else None,
            frame,
            embed_in_one_file,
            write_to_disk,
            n_jobs,
            check=False,
            report=return_report,
            options=kwargs,
        )

    def _transform(
        self,
        format: str | ExportReport,
        output_dir: str | None,
        frame: FrameSelector,
        embed_in_one_file: bool,
        write_to_disk: bool,
        n_jobs: int,
        *,
        check: bool,
        report: bool,
        options: dict[str, Any],
        strict: bool = False,
    ) -> dict[str, ExportValue] | ExportReport:
        if not isinstance(format, str):
            raise TypeError("Expected a format name or a batch check_export report")
        report = boolean_option(report, "return_report")
        typed_self = cast(_BatchFiles, self)
        inputs: tuple[str, ...] = ()
        # The CLI can discard each plan after inspecting its diagnostics. A
        # direct conversion consumes the same plans as a caller with a report.
        retain = not check or take_batch_preparation().retain

        def checked_report(
            outcomes: tuple[ExportOutcome, ...],
            *,
            plans: tuple[ExportSelection | None, ...] = (),
            blocked: bool = False,
        ) -> ExportReport:
            result = ExportReport(outcomes)
            if not retain or not check:
                return result
            plan = PreparedBatch.capture(
                self,
                inputs=inputs,
                embed=embed_in_one_file,
                disk=write_to_disk,
                blocked=blocked,
                plans=plans,
                n_jobs=n_jobs,
            )
            return result._bind_check(self, plan)

        try:
            strict = boolean_option(strict, "strict")
            frame = validate_frame_selector(frame)
            write_to_disk = boolean_option(write_to_disk, "write_to_disk")
            embed_in_one_file = boolean_option(embed_in_one_file, "embed_in_one_file")
            output_extension = None
            if write_to_disk:
                layouts = codec_registry.default_registry.file_output_layouts(
                    format, graph_policy=options.get("graph_policy")
                )
                if (
                    output_dir is not None
                    and not os.path.isdir(output_dir)
                    and (os.path.exists(output_dir) or not (check or layouts[0].members))
                ):
                    raise NotADirectoryError(output_dir)
                output_extension = layouts[0].extension
                inputs = check_transform_paths(
                    typed_self,
                    output_dir,
                    layouts,
                    frame,
                    embed_in_one_file,
                    skip_missing_frames=report,
                    options=options,
                    capture_inputs=retain,
                )
            # Resolve the target and policy before starting the batch. Only an
            # early graph check needs to look up conditional writer options.
            needs_graph = codec_registry.writer_requires_graph(
                format,
                graph_policy=options.get("graph_policy"),
                options=options if molopconfig.prewarm_topologies else None,
            )
            common = codec_registry.BatchWriterOptions()
            if needs_graph and molopconfig.prewarm_topologies and options:
                # Preserve the early batch-wide error for invalid graph options.
                modes = codec_registry.get_writer_requirements(
                    format, graph_policy=options.get("graph_policy")
                )
                common.validate(format, modes, options)
        except (TypeError, ValueError, OSError, IndexError, ImportError) as exc:
            # Destination conflicts block the entire batch before any worker
            # is launched. A reporting call has exactly the same safety rule.
            if not report or not len(typed_self):
                raise
            failure = export_failure(exc)
            return checked_report(
                tuple(
                    ExportOutcome(format, item.file_path, "failed", failure=failure)
                    for item in typed_self
                ),
                blocked=True,
            )

        jobs = molopconfig.set_n_jobs(n_jobs, task_count=len(typed_self))
        process_workers = not check and uses_process_workers(jobs)
        items: list[ExportOutcome] = []
        plans: list[ExportSelection | None] = []
        revisions = BatchRevisions()
        if strict:
            options = dict(options, strict=True)
        for diskfile in typed_self:
            try:
                with (
                    batch_export_context(
                        retain=retain,
                        immediate=not check,
                        reporting=report,
                        process_workers=process_workers,
                    ),
                    common.for_file(),
                    revisions.for_file(),
                ):
                    item = diskfile.check_export(
                        format,
                        frame=frame,
                        embed_in_one_file=embed_in_one_file,
                        write_to_disk=write_to_disk,
                        file_path=transform_output_path(diskfile, output_dir, output_extension)
                        if output_extension is not None
                        else None,
                        **options,
                    )
            except NativeReconstructionConcurrencyError:
                raise
            except Exception as exc:
                item = ExportOutcome(
                    format, diskfile.file_path, "failed", failure=export_failure(exc)
                )
            # The batch owns the destinations. Its public outcomes are
            # metadata only, so a single file cannot bypass batch path guards.
            if retain:
                plans.append(item._prepared)
                items.append(replace(item))
            else:
                items.append(item)
        if check:
            return checked_report(tuple(items), plans=tuple(plans))
        work = tuple(plan.work if plan else None for plan in plans)
        try:
            return _execute_batch(
                tuple(items),
                work,
                inputs=inputs,
                embed=embed_in_one_file,
                write_to_disk=write_to_disk,
                jobs=n_jobs,
                report=report,
            )
        except Exception as exc:
            return _batch_failure(tuple(items), exc, report=report, plans=work)
