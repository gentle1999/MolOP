"""
Author: TMJ
Date: 2026-02-15 20:33:01
LastEditors: TMJ
LastEditTime: 2026-02-15 22:14:01
Description: 请填写简介
"""

from __future__ import annotations

import os
from collections.abc import Iterator
from typing import Any, Protocol, cast

from molop.config import molopconfig, moloplogger
from molop.io import codec_registry
from molop.io._output_paths import check_transform_paths, transform_output_path
from molop.io.export_report import ExportOutcome, ExportReport, export_failure
from molop.io.frame_selection import FrameSelector, validate_frame_selector
from molop.utils.progressbar import NativeReconstructionConcurrencyError


class _HasParallelExecute(Protocol):
    def __iter__(self) -> Iterator[Any]: ...

    def __len__(self) -> int: ...

    def parallel_execute(
        self,
        func: Any,
        desc: str = "",
        n_jobs: int = -1,
        *,
        return_results: bool | None = None,
    ) -> Any: ...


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
        **kwargs: Any,
    ) -> ExportReport:
        """Check selected frames in batch order, optionally planning disk paths without writing."""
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
            ),
        )

    def format_transform(
        self,
        format: str,
        output_dir: str | os.PathLike[str] | None = None,
        frame: FrameSelector = -1,
        embed_in_one_file: bool = True,
        write_to_disk: bool = False,
        n_jobs: int = -1,
        *,
        return_report: bool = False,
        **kwargs: Any,
    ) -> dict[str, str | list[str]] | ExportReport:
        """Convert once and optionally retain structured outcomes instead of empty sentinels."""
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
        format: str,
        output_dir: str | None,
        frame: FrameSelector,
        embed_in_one_file: bool,
        write_to_disk: bool,
        n_jobs: int,
        *,
        check: bool,
        report: bool,
        options: dict[str, Any],
    ) -> dict[str, str | list[str]] | ExportReport:
        frame = validate_frame_selector(frame)
        typed_self = cast(_HasParallelExecute, self)
        try:
            if (
                write_to_disk
                and output_dir is not None
                and not os.path.isdir(output_dir)
                and (not check or os.path.exists(output_dir))
            ):
                raise NotADirectoryError(output_dir)
            output_extension = codec_registry.get_writer_output_extension(format)
            if write_to_disk:
                check_transform_paths(
                    typed_self,
                    output_dir,
                    output_extension,
                    frame,
                    embed_in_one_file,
                    skip_missing_frames=report,
                )
            needs_graph = codec_registry.writer_requires_graph(
                format,
                graph_policy=options.get("graph_policy"),
            ) or (
                format.strip().lower() == "gjf"
                and bool(options.get("add_gjf_connectivity"))
                and options.get("molecule_specifications") is None
            )
        except (ValueError, OSError, IndexError, ImportError) as exc:
            # Destination conflicts block the entire batch before any worker
            # is launched. A reporting call has exactly the same safety rule.
            if not report or not len(typed_self):
                raise
            failure = export_failure(exc)
            return ExportReport(
                tuple(
                    ExportOutcome(format, item.file_path, "failed", failure=failure)
                    for item in typed_self
                )
            )

        resolve_jobs = molopconfig.set_molgr_n_jobs if needs_graph else molopconfig.set_n_jobs
        effective_jobs = resolve_jobs(n_jobs, task_count=len(typed_self))
        if needs_graph and molopconfig.prewarm_topologies:
            prewarm_topologies = getattr(typed_self, "_prewarm_topologies", None)
            if callable(prewarm_topologies):
                prewarm_topologies(
                    frame=frame,
                    max_workers=molopconfig.set_molgr_n_jobs(n_jobs),
                    skip_missing_frames=report,
                )

        def transform_func(diskfile: Any) -> tuple[str, str | list[str]] | ExportOutcome:
            try:
                transform_kwargs = dict(
                    options,
                    frame=frame,
                    embed_in_one_file=embed_in_one_file,
                    write_to_disk=write_to_disk,
                    file_path=transform_output_path(diskfile, output_dir, output_extension)
                    if write_to_disk
                    else None,
                )
                if check:
                    return diskfile.check_export(format, **transform_kwargs)
                if report:
                    return diskfile.format_transform(format, return_report=True, **transform_kwargs)
                res = diskfile.format_transform(
                    format,
                    **transform_kwargs,
                )
                return diskfile.file_path, res
            except NativeReconstructionConcurrencyError:
                # A missed parent prewarm is a scheduling violation, not a
                # per-file rendering failure. Do not turn it into empty output.
                raise
            except Exception as e:
                if report:
                    return ExportOutcome(
                        format, diskfile.file_path, "failed", failure=export_failure(e)
                    )
                moloplogger.warning(
                    f"Format transform failed for {diskfile.filename}: {type(e).__name__}: {e}"
                )
                return diskfile.file_path, ("" if embed_in_one_file else [])

        desc = f"MolOP processing {format} format with {effective_jobs} jobs"
        results = typed_self.parallel_execute(
            transform_func,
            desc,
            effective_jobs,
            return_results=True,
        )
        if report:
            return ExportReport(tuple(results))
        return dict(results)
