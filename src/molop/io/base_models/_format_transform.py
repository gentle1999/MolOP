from __future__ import annotations

import os
from collections.abc import Sequence
from typing import Any, Protocol, cast

from molop.config import molopconfig
from molop.io import codec_registry
from molop.io._output_paths import check_output_paths, frame_output_paths
from molop.io.codec_types import GraphPolicy
from molop.io.frame_selection import FrameSelector, normalize_frame_selector
from molop.utils.progressbar import is_loky_worker


class _HasFrames(Protocol):
    @property
    def frames(self) -> Sequence[Any]: ...


class _HasFramePayload(Protocol):
    def model_dump(self, **kwargs: Any) -> dict[str, Any]: ...


def _source_file_path(value: object) -> str | None:
    file_path = getattr(value, "file_path", None)
    if isinstance(file_path, str) and file_path:
        return file_path
    return None


def _resolve_format_output_path(
    value: object,
    format: str,
    file_path: os.PathLike | str | None = None,
) -> str:
    source_path = os.fspath(file_path) if file_path is not None else _source_file_path(value)
    if source_path is None:
        raise ValueError("file_path is required when writing a memory-only object to disk")
    if os.path.isdir(source_path):
        raise IsADirectoryError(source_path)
    dir_path = os.path.dirname(source_path)
    base = os.path.splitext(os.path.basename(source_path))[0]
    extension = codec_registry.get_writer_output_extension(format)
    return os.path.join(dir_path, f"{base}.{extension}")


class FrameFormatTransformMixin:
    def format_transform(
        self,
        format: str,
        file_path: os.PathLike | str | None = None,
        write_to_disk: bool = False,
        **kwargs: Any,
    ) -> str:
        normalized_format = format.strip().lower()
        graph_policy = kwargs.pop("graph_policy", None)
        writer_file_path = (
            _resolve_format_output_path(self, normalized_format, file_path)
            if write_to_disk
            else None
        )
        rendered = self._render_frame_format(
            normalized_format,
            file_path=writer_file_path,
            graph_policy=graph_policy,
            **kwargs,
        )
        if write_to_disk:
            output_path = cast(str, writer_file_path)
            check_output_paths([_source_file_path(self) or ""], [output_path])
            _write_rendered(output_path, rendered)
        return rendered

    def _render_frame_format(
        self,
        format: str,
        *,
        file_path: os.PathLike | str | None = None,
        graph_policy: GraphPolicy | None = None,
        **kwargs: Any,
    ) -> str:
        rendered = codec_registry.write_frame(
            format,
            cast(_HasFramePayload, self),
            graph_policy=graph_policy,
            file_path=os.fspath(file_path) if file_path is not None else None,
            **kwargs,
        )
        if not isinstance(rendered, str):
            raise TypeError(
                f"Frame format transform expected str output for {format}, got {type(rendered)}"
            )
        return rendered


def _encode_rendered(path: str, text: str) -> bytes:
    if not text.strip():
        raise ValueError(f"Refusing to write empty output to {path}")
    return text.encode("utf-8")


def _write_rendered(path: str, text: str) -> None:
    data = _encode_rendered(path, text)
    with open(path, "wb") as handle:
        handle.write(data)


class FormatTransformMixin:
    def format_transform(
        self,
        format: str,
        frame: FrameSelector = -1,
        file_path: os.PathLike | str | None = None,
        embed_in_one_file: bool = True,
        write_to_disk: bool = False,
        **kwargs,
    ) -> str | list[str]:
        typed_self = cast(_HasFrames, self)
        frame_ids = normalize_frame_selector(
            frame,
            len(typed_self.frames),
            parameter_name="frame",
            validate_range=True,
        )

        graph_policy = kwargs.pop("graph_policy", None)
        needs_graph = codec_registry.writer_requires_graph(
            format,
            graph_policy=graph_policy,
        ) or (format.strip().lower() == "gjf" and kwargs.get("add_gjf_connectivity", False))
        if needs_graph and molopconfig.prewarm_topologies and not is_loky_worker():
            prewarm_topologies = getattr(self, "_prewarm_topologies", None)
            if callable(prewarm_topologies):
                prewarm_topologies(frame=frame)
        write_kwargs = dict(kwargs)
        writer_file_path = (
            _resolve_format_output_path(self, format, file_path) if write_to_disk else None
        )
        if writer_file_path is not None:
            write_kwargs["file_path"] = writer_file_path
        rendered = cast(
            str | list[str],
            codec_registry.write(
                format,
                self,
                frame=frame_ids,
                embed_in_one_file=embed_in_one_file,
                graph_policy=graph_policy,
                **write_kwargs,
            ),
        )
        if writer_file_path is not None:
            paths = frame_output_paths(writer_file_path, frame_ids, embed_in_one_file)
            check_output_paths([_source_file_path(self) or ""], paths)
            blocks = [rendered] if isinstance(rendered, str) else rendered
            if len(blocks) != len(paths):
                raise ValueError(f"Expected {len(paths)} outputs, got {len(blocks)}")
            # Validate every selected frame before truncating even the first output.
            encoded = [
                _encode_rendered(path, block) for path, block in zip(paths, blocks, strict=True)
            ]
            for path, data in zip(paths, encoded, strict=True):
                with open(path, "wb") as handle:
                    handle.write(data)
        return rendered
