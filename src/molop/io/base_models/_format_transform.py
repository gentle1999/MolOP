"""Use the same writer and destination checks for previews and real exports."""

from __future__ import annotations

import os
from collections.abc import Callable
from contextlib import nullcontext
from dataclasses import replace
from functools import partial
from pathlib import Path
from typing import Any, cast

from molop.io import codec_registry
from molop.io._output_paths import (
    OutputLayout,
    WriterDestination,
    write_rendered_files,
)
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_types import ExportValue, FileBundle, WriterDomain, boolean_option
from molop.io.codecs._export.prepared import (
    _DIRECT_EXPORT,
    BatchPreparation,
    PreparedExport,
    accepts_check,
    prepare_disk_payload,
    reuse_export,
    take_batch_preparation,
    validate_output,
    writer_preparation,
)
from molop.io.codecs._export.refresh import ExportSelection, ExportWatch, PreflightCache
from molop.io.export_report import (
    ExportOutcome,
    GeometryHint,
    collect_writer_diagnostics,
    export_failure,
)
from molop.io.frame_selection import FrameSelector, normalize_frame_selector
from molop.utils.progressbar import NativeReconstructionConcurrencyError


def _export(
    source: Any,
    target: str | ExportOutcome,
    *,
    domain: WriterDomain,
    file_path: os.PathLike | str | None,
    write_to_disk: bool,
    options: dict[str, Any],
    frame: FrameSelector = -1,
    embed: bool = True,
    report: bool,
    check: bool = False,
    batch: BatchPreparation | None = None,
    strict: bool = False,
    cache: PreflightCache | None = None,
) -> ExportValue | ExportOutcome:
    """Prepare or directly render a selection by format name."""
    if not isinstance(target, str):
        raise TypeError("Expected a format name or a frame/file check_export result")
    if batch is None:
        batch = take_batch_preparation()
    retain = check and batch.retain
    report = boolean_option(report, "return_report")
    source_path = getattr(source, "file_path", None)
    destination: WriterDestination | None = None
    indices: tuple[int, ...] = ()
    selected: list[Any] = []
    diagnostics = None
    target = target.strip().lower()
    first = check and batch.reusable and cache is None
    request = options

    def bind(outcome: ExportOutcome, work: PreparedExport | None) -> ExportOutcome:
        nonlocal first
        if not retain:
            return outcome
        selection = ExportSelection(domain, work)
        if (
            first
            and cache is not None
            and cache.dependencies.bound
            and len(selected) == len(indices)
        ):
            # A signature error becomes a failed report, without retrying the
            # same observation while constructing that report.
            first = False
            replay = partial(
                _export,
                target=target,
                domain=domain,
                file_path=file_path,
                write_to_disk=write_to_disk,
                options=request,
                frame=indices,
                embed=embed,
                report=True,
                check=True,
                batch=batch,
                strict=strict,
            )
            watch = ExportWatch(
                cast(Callable[..., ExportOutcome], replay), indices, request, strict, cache
            )
            watch.capture(selected)
            selection.watch = watch
        return outcome._bind_check(source, selection)

    try:
        strict = boolean_option(strict, "strict")
        write_to_disk = boolean_option(write_to_disk, "write_to_disk")
        embed = boolean_option(embed, "embed_in_one_file")
        if domain == "file":
            if not len(source.frames):
                raise MissingExportData("No frames selected for export", "frames")
            indices = tuple(
                normalize_frame_selector(frame, len(source.frames), validate_range=True)
            )
            if report and batch.reporting:
                selected = [source.frames[i] for i in indices]
        else:
            indices = (getattr(source, "frame_id", 0),)
            selected = [source]
        if not indices:
            raise MissingExportData("No frames selected for export", "frames")

        if check and batch.reusable:
            if cache is None:
                cache = PreflightCache.for_indices(indices)
            options = dict(options)
        graph_policy = options.pop("graph_policy", None)
        if write_to_disk:
            if cache is not None and cache.destination_request is not None:
                # Preserve the filename passed to the writer as well as its
                # absolute location, even after a change of working directory.
                destination = replace(cache.destination_request)
            else:
                requested = os.fspath(file_path) if file_path is not None else source_path
                if not requested:
                    raise ValueError(
                        "file_path is required when writing a memory-only object to disk"
                    )
                destination = WriterDestination(
                    os.fspath(requested), file_path is not None, indices, embed
                )
                if cache is not None:
                    if not os.path.isabs(destination.requested):
                        destination.base = Path.cwd()
                    cache.destination_request = destination
        selection: dict[str, Any] = {}
        if domain == "file":
            selection.update(frame=list(indices), embed_in_one_file=embed)
        if domain == "frame" or destination is not None:
            selection["file_path"] = destination

        if check:
            records = cache.records if cache is not None else None
            with (
                writer_preparation(batch, cache.dependencies if cache else None) as inputs,
                collect_writer_diagnostics(reporting=True) as diagnostics,
                records.preparing() if records is not None else nullcontext(),
            ):
                work, has_fallback = codec_registry.prepare_writer(
                    target, source, domain=domain, graph_policy=graph_policy, **selection, **options
                )
                if inputs.in_process:
                    work = replace(work, in_process=True)
            disk = None
            if destination is not None:
                overwrite = options.get("overwrite") is True
                if retain:
                    disk = destination.prepare_selection(
                        source,
                        work.bundles,
                        overwrite=overwrite,
                        previous=cache.destination if cache is not None else None,
                    )
                    if cache is not None:
                        cache.destination = disk
                else:
                    destination.check_selection(source, work.bundles, overwrite=overwrite)
            notes = ()
            if diagnostics.profile is not None and batch.reporting:
                if cache is not None:
                    cache.checked_profile = True
                metadata = codec_registry.default_registry.export_metadata
                if records is None:
                    notes = diagnostics.profile_warnings(selected, indices, options, metadata)
                else:
                    notes = records.warnings(
                        diagnostics.profile, indices, selected, options, metadata
                    )
            outcome = ExportOutcome(
                target,
                source_path,
                "ready",
                indices,
                destination.paths if destination is not None else (),
                notes + tuple(diagnostics.warnings),
                writer_requirements=tuple(diagnostics.modes),
            )
            if not retain:
                return outcome
            plan = PreparedExport.capture(
                domain,
                work,
                disk,
                expected=(1 if embed else len(indices))
                if batch.reporting or write_to_disk
                else None,
                needs_graph=diagnostics.needs_graph,
                declared=diagnostics.declared,
                modes=tuple(diagnostics.modes),
                warnings=outcome.warnings,
                unreported=diagnostics.unreported,
                reusable=batch.reusable,
                records=records.pending() if records is not None else (),
            )
            if has_fallback:
                # A graph plugin can request its coordinate fallback only after
                # attempting reconstruction. Bind both writers to their own
                # requirements, potential output filenames and original stamps.
                if cache is not None and cache.fallback is None:
                    cache.fallback = PreflightCache.for_indices(indices, cache.dependencies)
                plan.fallback = cast(
                    ExportOutcome,
                    _export(
                        source,
                        target,
                        domain=domain,
                        file_path=file_path,
                        write_to_disk=write_to_disk,
                        options=dict(options, graph_policy="coords"),
                        frame=indices,
                        embed=embed,
                        report=True,
                        check=True,
                        batch=batch,
                        cache=cache.fallback if cache is not None else None,
                    ),
                )
            return bind(outcome, plan)

        with (
            writer_preparation(_DIRECT_EXPORT),
            collect_writer_diagnostics(reporting=report) as diagnostics,
        ):
            if domain == "frame":
                rendered = codec_registry.write_frame(
                    target, source, graph_policy=graph_policy, **selection, **options
                )
                if not isinstance(rendered, (str, FileBundle)):
                    raise TypeError(
                        f"Frame format transform expected str or FileBundle output for {target}, got {type(rendered)}"
                    )
            else:
                rendered = codec_registry.write(
                    target, source, graph_policy=graph_policy, **selection, **options
                )

        if destination is not None and not destination.resolved:
            # A custom render entry point may return a block without binding a codec.
            destination.resolve(OutputLayout(codec_registry.get_writer_output_extension(target)))
        value = cast(ExportValue, rendered)
        blocks = value if isinstance(value, list) else [value]
        if report or destination is not None:
            validate_output(
                value,
                expected=1 if embed else len(indices),
                needs_graph=report and diagnostics.needs_graph,
            )
        notes = ()
        if report:
            if diagnostics.profile is not None:
                notes = diagnostics.profile_warnings(
                    selected, indices, options, codec_registry.default_registry.export_metadata
                )
            notes += tuple(diagnostics.warnings)
        if destination is not None:
            files = destination.plan(source, blocks)
            write_rendered_files((path, prepare_disk_payload(data)) for path, data in files)
        if not report:
            return value
        paths = destination.paths if destination is not None else ()
        outcome = ExportOutcome(
            target,
            source_path,
            "written" if paths else "rendered",
            indices,
            paths,
            notes,
            value=value,
            writer_requirements=tuple(diagnostics.modes),
        )
        return outcome
    except NativeReconstructionConcurrencyError:
        raise
    except Exception as exc:
        if not report:
            raise
        if (
            cache is not None
            and destination is not None
            and destination is cache.destination_request
            and cache.destination is None
        ):
            destination.reserve_for_retry()
        if (
            diagnostics is not None
            and diagnostics.needs_graph
            # A failed graph from an earlier attempt does not explain a bad
            # keyword or a destination error in this request.
            and not isinstance(exc, (OSError, TypeError, MissingExportData))
            and any(
                getattr(item, "topology_reconstruction_status", None)
                in {"failed", "suspicious_fallback"}
                for item in selected
            )
        ):
            exc = MissingExportData(
                str(exc), "graph", hint="Inspect topology_reconstruction_diagnostics."
            )
        hints: dict[int, GeometryHint] | None = {} if cache is not None else None
        failure = export_failure(exc, frames=selected, geometry_hints=hints)
        if cache is not None and hints:
            cache.geometry_hints = {indices[position]: hint for position, hint in hints.items()}
        outcome = ExportOutcome(
            target,
            source_path,
            "failed",
            indices,
            destination.paths if destination is not None else (),
            failure=failure,
            writer_requirements=tuple(diagnostics.modes) if diagnostics is not None else (),
        )
        return bind(outcome, None)


class FrameFormatTransformMixin:
    def check_export(
        self,
        format: str,
        *,
        file_path: os.PathLike | str | None = None,
        write_to_disk: bool | None = None,
        strict: bool = False,
        **kwargs: Any,
    ) -> ExportOutcome:
        """Check the frame and plan a conversion without computing or rendering its output.

        Changed inputs trigger a new check on reuse. With strict=True, also
        scan array contents for edits made through untracked aliases.
        """
        return cast(
            ExportOutcome,
            _export(
                self,
                format,
                domain="frame",
                file_path=file_path,
                options=kwargs,
                write_to_disk=file_path is not None if write_to_disk is None else write_to_disk,
                report=True,
                check=True,
                strict=strict,
            ),
        )

    @accepts_check(ExportOutcome, partial(reuse_export, "frame"))
    def format_transform(
        self,
        format: str | ExportOutcome,
        file_path: os.PathLike | str | None = None,
        write_to_disk: bool = False,
        *,
        return_report: bool = False,
        **kwargs: Any,
    ) -> str | FileBundle | ExportOutcome:
        """Preflight and render by name, or reuse this frame's checked plan."""
        return cast(
            str | FileBundle | ExportOutcome,
            _export(
                self,
                format,
                domain="frame",
                file_path=file_path,
                options=kwargs,
                write_to_disk=write_to_disk,
                report=return_report,
            ),
        )


class FormatTransformMixin:
    def check_export(
        self,
        format: str,
        frame: FrameSelector = -1,
        *,
        file_path: os.PathLike | str | None = None,
        embed_in_one_file: bool = True,
        write_to_disk: bool | None = None,
        strict: bool = False,
        **kwargs: Any,
    ) -> ExportOutcome:
        """Check inputs and select frames and destinations without computing or rendering output.

        Reuse refreshes changed frames. With strict=True, also scan array
        contents for edits made through untracked aliases.
        """
        return cast(
            ExportOutcome,
            _export(
                self,
                format,
                domain="file",
                frame=frame,
                file_path=file_path,
                embed=embed_in_one_file,
                write_to_disk=file_path is not None if write_to_disk is None else write_to_disk,
                options=kwargs,
                report=True,
                check=True,
                strict=strict,
            ),
        )

    @accepts_check(ExportOutcome, partial(reuse_export, "file"))
    def format_transform(
        self,
        format: str | ExportOutcome,
        frame: FrameSelector = -1,
        file_path: os.PathLike | str | None = None,
        embed_in_one_file: bool = True,
        write_to_disk: bool = False,
        *,
        return_report: bool = False,
        **kwargs: Any,
    ) -> ExportValue | ExportOutcome:
        """Preflight and render by name, or reuse this file's checked plan."""
        return _export(
            self,
            format,
            domain="file",
            frame=frame,
            file_path=file_path,
            embed=embed_in_one_file,
            write_to_disk=write_to_disk,
            options=kwargs,
            report=return_report,
        )
