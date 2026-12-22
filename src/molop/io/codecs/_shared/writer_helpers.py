from __future__ import annotations

import os
from collections.abc import Callable
from dataclasses import dataclass
from typing import Any, cast

from molop.io.base_models.ChemFile import BaseChemFile
from molop.io.base_models.ChemFileFrame import BaseChemFileFrame, BaseQMInputFrame
from molop.io.base_models.Mixins import DiskStorageMixin, FileMixin
from molop.io.codec_types import StructureLevel, WriterCodec
from molop.io.frame_selection import FrameSelector, normalize_frame_selector
from molop.io.logic.qm.input import validate_request_geometry


def render_single_records(
    value: object,
    frame: FrameSelector,
    embed_in_one_file: bool,
    render: Callable[[Any], str],
    record: str,
) -> str | list[str]:
    """Apply a one-record format consistently to frame and file selections."""
    frames = getattr(value, "frames", None)
    if frames is None:
        return render(value)
    ids = normalize_frame_selector(frame, len(frames), validate_range=True)
    if embed_in_one_file:
        if len(ids) != 1:
            raise ValueError(f"Select one {record} or set embed_in_one_file=False")
        return render(frames[ids[0]])
    return [render(frames[i]) for i in ids]


def _adapt_writer_frame_payload(
    frame_cls: type[BaseChemFileFrame], frame_payload: dict[str, Any], source: BaseChemFileFrame
) -> dict[str, Any]:
    adapter = getattr(frame_cls, "adapt_writer_payload", None)
    if not callable(adapter):
        return frame_payload
    edits = source._input_geometry_edits() if isinstance(source, BaseQMInputFrame) else {}
    adapted_payload = (
        adapter(frame_payload, geometry_edits=edits) if edits else adapter(frame_payload)
    )
    if adapted_payload is None:
        return frame_payload
    return cast(dict[str, Any], adapted_payload)


def _needs_source_graph(format_id: str, level: StructureLevel, kwargs: dict[str, Any]) -> bool:
    # A GJF geometry override supplies its own atoms and connectivity.
    return level == StructureLevel.GRAPH or (
        format_id == "gjf"
        and bool(kwargs.get("add_gjf_connectivity"))
        and kwargs.get("molecule_specifications") is None
    )


def _copy_materialized_graph(source: BaseChemFileFrame, target: BaseChemFileFrame) -> None:
    # Bond tuples omit atom chirality and double-bond stereo references. A
    # prewarmed graph must survive the conversion just like an input graph.
    status = getattr(source, "topology_reconstruction_status", None)
    if status in {"failed", "suspicious_fallback"}:
        # Some input writers populate coordinates during model validation,
        # clearing the status from the payload. Keep the source verdict.
        target.topology_reconstruction_status = status
        target.topology_reconstruction_diagnostics = source.topology_reconstruction_diagnostics
        return
    if status not in {"provided", "succeeded"}:
        return
    graph = source.rdmol
    if graph is None:
        return
    if status == "provided":
        target._set_provided_topology(graph)
    else:
        target._apply_reconstruction_result(graph)


def clone_file_and_frames(
    source: object,
    file_cls: type[BaseChemFile],
    frame_cls: type[BaseChemFileFrame],
    *,
    file_path: str | None = None,
    frame_file_paths: dict[int, str] | None = None,
    frame: FrameSelector = "all",
    require_graph: bool = False,
) -> Any:
    source_file = cast(BaseChemFile, source)
    file_payload = source_file.model_dump(round_trip=True, exclude_computed_fields=True)
    if file_path is not None and issubclass(file_cls, DiskStorageMixin):
        file_payload["file_path"] = file_path
    cloned_file = file_cls.model_validate(file_payload)
    for index in normalize_frame_selector(frame, len(source_file.frames), validate_range=True):
        typed_frame = source_file.frames[index]
        path = frame_file_paths.get(typed_frame.frame_id) if frame_file_paths else None
        cloned_file.append(
            clone_frame(typed_frame, frame_cls, file_path=path, require_graph=require_graph)
        )
    return cloned_file


def clone_frame(
    source: object,
    frame_cls: type[BaseChemFileFrame],
    *,
    file_path: str | None = None,
    require_graph: bool = False,
) -> Any:
    source_frame = cast(BaseChemFileFrame, source)
    if require_graph:
        # Keep the attempt and its diagnostics on the selected source frame.
        # A disposable writer clone loses both the input path and frame index.
        _ = source_frame.rdmol
    # A structure-only writer can discard unused fields before Pydantic
    # serializes large calculation arrays. Adapters may use extra source fields.
    fields = None
    if getattr(frame_cls, "_writer_target_fields_only", False) and not callable(
        getattr(frame_cls, "adapt_writer_payload", None)
    ):
        fields = set(frame_cls.model_fields)
    frame_payload = source_frame.model_dump(
        round_trip=True,
        include=fields,
        exclude={"file_path"},
        exclude_computed_fields=True,
    )
    if file_path is not None and issubclass(frame_cls, DiskStorageMixin):
        frame_payload["file_path"] = file_path
    frame_payload = _adapt_writer_frame_payload(frame_cls, frame_payload, source_frame)
    cloned_frame = frame_cls.model_validate(frame_payload)
    _copy_materialized_graph(source_frame, cloned_frame)

    return cloned_frame


@dataclass
class FileRendererWriter:
    format_id: str
    required_level: StructureLevel
    file_cls: type[Any]
    frame_cls: type[BaseChemFileFrame]
    priority: int
    output_extension: str | None = None

    def write(
        self,
        value: object,
        *,
        frame: FrameSelector = -1,
        embed_in_one_file: bool = True,
        **kwargs: Any,
    ) -> object:
        if not hasattr(value, "model_dump") or not hasattr(value, "frames"):
            raise TypeError("Writer requires a BaseChemFile-compatible input.")
        validate_request_geometry(value, self.format_id, kwargs, frame)
        output_file_path = kwargs.pop("file_path", None)
        cloned_file = clone_file_and_frames(
            value,
            self.file_cls,
            self.frame_cls,
            frame=frame,
            require_graph=_needs_source_graph(self.format_id, self.required_level, kwargs),
            file_path=self._derive_file_path(output_file_path),
            frame_file_paths=self._derive_frame_file_paths(
                value, output_file_path, embed_in_one_file
            ),
        )
        return FileMixin._render(
            cast(Any, cloned_file),
            frame="all",
            embed_in_one_file=embed_in_one_file,
            **kwargs,
        )

    def _derive_file_path(self, file_path: os.PathLike[str] | str | None) -> str | None:
        if file_path is None:
            return None
        normalized_file_path = os.fspath(file_path)
        dir_path = os.path.dirname(normalized_file_path)
        base = os.path.splitext(os.path.basename(normalized_file_path))[0]
        return os.path.join(dir_path, f"{base}.{self.output_extension or self.format_id}")

    def _derive_frame_file_paths(
        self,
        value: object,
        file_path: os.PathLike[str] | str | None,
        embed_in_one_file: bool,
    ) -> dict[int, str] | None:
        derived_file_path = self._derive_file_path(file_path)
        if derived_file_path is None:
            return None
        typed_value = cast(BaseChemFile, value)
        if embed_in_one_file:
            return {
                cast(BaseChemFileFrame, frame).frame_id: derived_file_path
                for frame in typed_value.frames
            }
        dir_path = os.path.dirname(derived_file_path)
        base = os.path.splitext(os.path.basename(derived_file_path))[0]
        return {
            frame.frame_id: os.path.join(
                dir_path,
                f"{base}{frame.frame_id:03d}.{self.output_extension or self.format_id}",
            )
            for frame in cast(list[BaseChemFileFrame], typed_value.frames)
        }


@dataclass
class FrameRendererWriter:
    format_id: str
    required_level: StructureLevel
    frame_cls: type[BaseChemFileFrame]
    priority: int
    output_extension: str | None = None

    def write(self, value: object, **kwargs: Any) -> object:
        if not hasattr(value, "model_dump") or not hasattr(value, "_render"):
            raise TypeError("Writer requires a BaseChemFileFrame-compatible input.")
        validate_request_geometry(value, self.format_id, kwargs)
        output_file_path = kwargs.pop("file_path", None)
        kwargs.pop("frame", None)
        kwargs.pop("embed_in_one_file", None)
        cloned_frame = clone_frame(
            value,
            self.frame_cls,
            require_graph=_needs_source_graph(self.format_id, self.required_level, kwargs),
            file_path=self._derive_file_path(output_file_path),
        )
        return cast(Any, cloned_frame)._render(**kwargs)

    def _derive_file_path(self, file_path: os.PathLike[str] | str | None) -> str | None:
        if file_path is None:
            return None
        normalized_file_path = os.fspath(file_path)
        dir_path = os.path.dirname(normalized_file_path)
        base = os.path.splitext(os.path.basename(normalized_file_path))[0]
        return os.path.join(dir_path, f"{base}.{self.output_extension or self.format_id}")


__all__ = [
    "FileRendererWriter",
    "FrameRendererWriter",
    "StructureLevel",
    "WriterCodec",
    "clone_frame",
    "clone_file_and_frames",
    "render_single_records",
]
