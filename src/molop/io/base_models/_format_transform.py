"""Use the same writer and destination checks for previews and real exports."""

from __future__ import annotations

import os
from typing import Any, cast

from molop.config import molopconfig
from molop.io import codec_registry
from molop.io._output_paths import (
    check_model_output_paths,
    frame_output_paths,
    write_rendered_files,
)
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_types import WriterDomain
from molop.io.export_report import ExportOutcome, export_failure, export_warnings
from molop.io.frame_selection import FrameSelector, normalize_frame_selector
from molop.utils.progressbar import NativeReconstructionConcurrencyError, is_loky_worker


def _resolve_format_output_path(
    value: object,
    format: str,
    file_path: os.PathLike | str | None = None,
) -> str:
    source_path = (
        os.fspath(file_path) if file_path is not None else getattr(value, "file_path", None)
    )
    if not source_path:
        raise ValueError("file_path is required when writing a memory-only object to disk")
    if os.path.isdir(source_path):
        raise IsADirectoryError(source_path)
    dir_path = os.path.dirname(source_path)
    base = os.path.splitext(os.path.basename(source_path))[0]
    extension = codec_registry.get_writer_output_extension(format)
    return os.path.join(dir_path, f"{base}.{extension}")


def _encode_rendered(path: str, text: str) -> bytes:
    if not text.strip():
        raise ValueError(f"Refusing to write empty output to {path}")
    return text.encode("utf-8")


def _export(
    source: Any,
    target: str,
    *,
    domain: WriterDomain,
    file_path: os.PathLike | str | None,
    write_to_disk: bool,
    options: dict[str, Any],
    frame: FrameSelector = -1,
    embed: bool = True,
    report: bool,
    check: bool = False,
) -> str | list[str] | ExportOutcome:
    """Render once. In check mode discard the text and never stage an output file."""
    source_path = getattr(source, "file_path", None)
    paths: tuple[str, ...] = ()
    indices: tuple[int, ...] = ()
    selected: list[Any] = []
    needs_graph = False
    target = target.strip().lower()
    try:
        if domain == "file":
            indices = tuple(
                normalize_frame_selector(frame, len(source.frames), validate_range=True)
            )
            if report:
                selected = [source.frames[i] for i in indices]
        else:
            indices = (getattr(source, "frame_id", 0),)
            selected = [source]
        if report and not indices:
            raise MissingExportData("No frames selected for export", "frames")

        graph_policy = options.pop("graph_policy", None)
        if domain == "file" or report:
            needs_graph = codec_registry.writer_requires_graph(
                target, graph_policy=graph_policy, domain=domain
            ) or (
                target == "gjf"
                and bool(options.get("add_gjf_connectivity"))
                and options.get("molecule_specifications") is None
            )
        if (
            domain == "file"
            and needs_graph
            and molopconfig.prewarm_topologies
            and not is_loky_worker()
        ):
            prewarm = getattr(source, "_prewarm_topologies", None)
            if callable(prewarm):
                prewarm(frame=indices)

        path = _resolve_format_output_path(source, target, file_path) if write_to_disk else None
        if path is not None:
            paths = tuple(frame_output_paths(path, indices, embed))
        if domain == "frame":
            rendered = codec_registry.write_frame(
                target, source, graph_policy=graph_policy, file_path=path, **options
            )
            if not isinstance(rendered, str):
                raise TypeError(
                    f"Frame format transform expected str output for {target}, got {type(rendered)}"
                )
        else:
            if path is not None:
                options["file_path"] = path
            rendered = codec_registry.write(
                target,
                source,
                frame=list(indices),
                embed_in_one_file=embed,
                graph_policy=graph_policy,
                **options,
            )

        value = cast(str | list[str], rendered)
        blocks = [value] if isinstance(value, str) else value
        if report:
            if not blocks or not all(isinstance(b, str) and b.strip() for b in blocks):
                if needs_graph:
                    raise MissingExportData(
                        "A molecular graph could not be recovered for the selected frames.",
                        "graph",
                        hint="Inspect topology_reconstruction_diagnostics or supply a structure with bonds.",
                    )
                raise ValueError("Writer returned empty output")
            expected = 1 if embed else len(indices)
            if len(blocks) != expected:
                raise ValueError(f"Expected {expected} outputs, got {len(blocks)}")
        notes = export_warnings(target, selected, options) if report else ()
        if paths:
            check_model_output_paths(source, paths)
            if len(blocks) != len(paths):
                raise ValueError(f"Expected {len(paths)} outputs, got {len(blocks)}")
            encoded = (
                (destination, _encode_rendered(destination, block))
                for destination, block in zip(paths, blocks, strict=True)
            )
            if check:
                for _ in encoded:
                    pass
            else:
                write_rendered_files(encoded)
        if not report:
            return value
        return ExportOutcome(
            target,
            source_path,
            "ready" if check else "written" if paths else "rendered",
            indices,
            paths,
            notes,
            value=None if check else value,
        )
    except NativeReconstructionConcurrencyError:
        raise
    except Exception as exc:
        if not report:
            raise
        if (
            needs_graph
            and any(
                getattr(item, "topology_reconstruction_status", None)
                in {"failed", "suspicious_fallback"}
                for item in selected
            )
            and not isinstance(exc, (OSError, MissingExportData))
        ):
            exc = MissingExportData(
                str(exc), "graph", hint="Inspect topology_reconstruction_diagnostics."
            )
        return ExportOutcome(
            target, source_path, "failed", indices, paths, failure=export_failure(exc)
        )


class FrameFormatTransformMixin:
    def check_export(
        self,
        format: str,
        *,
        file_path: os.PathLike | str | None = None,
        write_to_disk: bool | None = None,
        **kwargs: Any,
    ) -> ExportOutcome:
        """Check this frame with the chosen writer. A supplied path is checked without writing."""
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
            ),
        )

    def format_transform(
        self,
        format: str,
        file_path: os.PathLike | str | None = None,
        write_to_disk: bool = False,
        *,
        return_report: bool = False,
        **kwargs: Any,
    ) -> str | ExportOutcome:
        return cast(
            str | ExportOutcome,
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
        **kwargs: Any,
    ) -> ExportOutcome:
        """Check selected frames and optional destinations without writing or retaining text."""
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
            ),
        )

    def format_transform(
        self,
        format: str,
        frame: FrameSelector = -1,
        file_path: os.PathLike | str | None = None,
        embed_in_one_file: bool = True,
        write_to_disk: bool = False,
        *,
        return_report: bool = False,
        **kwargs: Any,
    ) -> str | list[str] | ExportOutcome:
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
