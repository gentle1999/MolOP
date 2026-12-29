"""Select records and project only the fields consumed by a target renderer."""

from __future__ import annotations

import os
from abc import abstractmethod
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from functools import partial
from typing import TYPE_CHECKING, Any, ClassVar, TypeVar, cast

from pydantic import BaseModel

from molop.io._output_paths import frame_output_paths
from molop.io.base_models.ChemFile import BaseChemFile
from molop.io.base_models.ChemFileFrame import BaseChemFileFrame
from molop.io.base_models.Mixins import DiskStorageMixin
from molop.io.base_models.Molecule import Molecule, _StructureView
from molop.io.codec_exceptions import MissingExportData
from molop.io.codecs._export.prepared import _DIRECT_EXPORT, render_immediately, writer_preparation
from molop.io.codecs._export.records import prepare_record, render_records
from molop.io.codecs._shared.frame_data import (
    borrowed_cartesian_positions,
    cartesian_positions,
    frame_atom_sequence,
    frame_atoms,
    frame_fields,
)
from molop.io.codecs._shared.graph_input import GRAPH_MODES, graph_frame
from molop.io.codecs.writer_requirements import STATE, WriterMode, declared_modes, requests_graph
from molop.io.export_report import collect_writer_diagnostics
from molop.io.frame_selection import FrameSelector, normalize_frame_selector

from ...codec_types import (
    ExportValue,
    GraphPolicy,
    StructureLevel,
    WriterCodec,
    WriterDomain,
    WriterPlan,
)


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


_Record = TypeVar("_Record")
_Output = TypeVar("_Output", bound=ExportValue)


def write_prepared(
    prepare: Callable[..., WriterPlan[_Output]],
    value: object,
    domain: WriterDomain = "file",
    /,
    **options: Any,
) -> _Output:
    """Run a codec's low-level write with the same one-shot semantics as a direct export.

    Graph writers specify the domain for file prewarming. The render itself
    runs outside the immediate preparation so nested conversions start fresh.
    """
    with collect_writer_diagnostics(reuse=True):
        with writer_preparation(_DIRECT_EXPORT):
            plan = prepare(value, **options)
        with writer_preparation():
            return render_immediately(plan, domain)


def _single_selection(
    value: object, frame: FrameSelector, embed_in_one_file: bool, record: str
) -> tuple[Sequence[Any], list[int], bool]:
    """Apply a one-record format consistently to frame and file selections."""
    frames = getattr(value, "frames", None)
    if frames is None:
        return (value,), [0], True
    if not len(frames):
        raise MissingExportData("No frames selected for export", "frames")
    ids = normalize_frame_selector(frame, len(frames), validate_range=True)
    if not ids:
        raise MissingExportData("No frames selected for export", "frames")
    if embed_in_one_file and len(ids) != 1:
        raise ValueError(f"Select one {record} or set embed_in_one_file=False")
    return frames, ids, embed_in_one_file


def render_single_records(
    value: object,
    frame: FrameSelector,
    embed_in_one_file: bool,
    render: Callable[[Any], _Record],
    record: str,
) -> _Record | list[_Record]:
    frames, ids, single = _single_selection(value, frame, embed_in_one_file, record)
    if single:
        return render(frames[ids[0]])
    return [render(frames[i]) for i in ids]


def prepare_single_records(
    value: object,
    frame: FrameSelector,
    embed_in_one_file: bool,
    prepare: Callable[[Any], WriterPlan[_Record]],
    record: str,
) -> WriterPlan[_Record | list[_Record]]:
    """Retain one operation per selected index, including for lazy frame sequences."""
    frames = getattr(value, "frames", None)
    if frames is None:
        return prepare(value)
    indices = (
        normalize_frame_selector(frame, len(frames), validate_range=True) if len(frames) else []
    )
    return prepare_selected_records(frames, indices, embed_in_one_file, prepare, record)


def prepare_selected_records(
    frames: Sequence[Any],
    indices: Sequence[int],
    embed_in_one_file: bool,
    prepare: Callable[[Any], WriterPlan[_Record]],
    record: str,
) -> WriterPlan[_Record | list[_Record]]:
    """Prepare an already normalized selection for a one-record document."""
    if not indices:
        raise MissingExportData("No frames selected for export", "frames")
    if embed_in_one_file:
        if len(indices) != 1:
            raise ValueError(f"Select one {record} or set embed_in_one_file=False")
        return prepare(frames[indices[0]])

    def select(index: int) -> WriterPlan[_Record]:
        return prepare(frames[index])

    plans = {index: prepare_record(index, select) for index in dict.fromkeys(indices)}

    def render() -> list[_Record]:
        return list(render_records(indices, plans))

    return WriterPlan(
        render=render,
        graph_frames=tuple(item for plan in plans.values() for item in plan.graph_frames),
        bundles=tuple(layout for index in indices for layout in plans[index].bundles),
        before_graph=tuple(check for plan in plans.values() for check in plan.before_graph),
        in_process=any(plan.in_process for plan in plans.values()),
    )


def _selected_indices(
    frames: Sequence[Any], frame: FrameSelector, frame_cls: type[Any]
) -> list[int]:
    if not len(frames) and getattr(frame_cls, "single_record_name", None):
        return []
    return normalize_frame_selector(frame, len(frames), validate_range=True)


class PlannedFileMixin:
    """A format that assembles a document from borrowed frames and their absolute indices."""

    _frame_type: ClassVar[type[Any]]

    @classmethod
    def _plan_export(
        cls,
        frames: Sequence[Any],
        indices: Sequence[int],
        *,
        embed_in_one_file: bool,
        **options: Any,
    ) -> WriterPlan[ExportValue]:
        raise NotImplementedError

    def _render(
        self,
        frame: FrameSelector = -1,
        embed_in_one_file: bool = True,
        **options: Any,
    ) -> ExportValue:
        frames = cast(BaseChemFile, self).frames
        return write_prepared(
            self._plan_export,
            frames,
            indices=_selected_indices(frames, frame, self._frame_type),
            embed_in_one_file=embed_in_one_file,
            **options,
        )


class SingleRecordFrameMixin:
    """Use the same option binding for one frame and each record of a selection."""

    single_record_name: ClassVar[str]

    @classmethod
    @abstractmethod
    def _prepare_record(cls, **options: Any) -> Callable[[object], WriterPlan[Any]]: ...

    @classmethod
    def _plan_export(
        cls, source: object, *, file_path: str | None = None, **options: Any
    ) -> WriterPlan[Any]:
        return cls._prepare_record(**options)(source)


class SingleRecordFileMixin(PlannedFileMixin):
    """Validate options once, then plan one document per selected frame."""

    accepts_single_frame: ClassVar[bool] = True

    @classmethod
    def _plan_export(
        cls,
        frames: Sequence[Any],
        indices: Sequence[int],
        *,
        embed_in_one_file: bool,
        **options: Any,
    ) -> WriterPlan[ExportValue]:
        prepare = cls._frame_type._prepare_record(**options)
        return cast(
            WriterPlan[ExportValue],
            prepare_selected_records(
                frames, indices, embed_in_one_file, prepare, cls._frame_type.single_record_name
            ),
        )


def _writer_value(value: Any) -> Any:
    """Isolate native sections for legacy adapters that edit them in-place."""
    if isinstance(value, BaseModel):
        return value.model_dump(round_trip=True, exclude_computed_fields=True)
    if isinstance(value, list):
        return [_writer_value(item) for item in value]
    if isinstance(value, dict):
        return {name: _writer_value(item) for name, item in value.items()}
    return value


def _frame_payload(
    source: object,
    frame_cls: type[BaseChemFileFrame],
    target: str,
    options: dict[str, Any],
    *,
    use_geometry: bool,
    view: _StructureView | None,
) -> dict[str, Any]:
    names = getattr(frame_cls, "_writer_fields", None)
    project = getattr(frame_cls, "_writer_fields_with_options", None) if target else None
    if (names is None and not callable(project)) or (
        not target and callable(getattr(frame_cls, "adapt_writer_payload", None))
    ):
        # Custom target adapters can still request the complete source record.
        dump = getattr(source, "model_dump", None)
        if callable(dump):
            return cast(
                dict[str, Any],
                dump(round_trip=True, exclude={"file_path"}, exclude_computed_fields=True),
            )
        names = set(frame_cls.model_fields) - {"file_path", "atoms", "coords"}
    if callable(project):
        # A writer can skip native fields superseded by explicit options.
        fields = cast(dict[str, Any], project(source, options))
        payload = dict(fields)
    elif callable(names):
        payload = cast(dict[str, Any], names(source))
    else:
        assert names is not None
        payload = frame_fields(source, names)
    if view is None and not callable(names):
        payload = {name: _writer_value(value) for name, value in payload.items()}
    if not use_geometry:
        return payload
    atoms = frame_atom_sequence(source) if view is not None else frame_atoms(source)
    if atoms:
        payload["atoms"] = atoms
        if view is not None:
            view.atoms = atoms
    coords = getattr(source, "coords", None)
    if coords is not None and len(coords):
        if view is not None:
            view.coords = payload["coords"] = borrowed_cartesian_positions(coords)
        else:
            payload["coords"] = cartesian_positions(coords)
    overrides = {
        key
        for mode in declared_modes(frame_cls)
        for field in (*mode.required, *mode.optional)
        if field.name == STATE.name
        for key in field.arguments
        if options.get(key) is not None
    }
    state = (key for key in STATE.attributes if key not in overrides)
    payload.update(frame_fields(source, state))
    return payload


def _copy_materialized_graph(
    source: Molecule, target: BaseChemFileFrame, *, original: object, options: dict[str, Any]
) -> None:
    # Trigger any lazy inference on the original so successful graphs and
    # diagnostics survive a preview and subsequent conversion.
    graph = source.rdmol
    status = source.topology_reconstruction_status
    if status in {"failed", "suspicious_fallback"}:
        target.topology_reconstruction_status = status
        target.topology_reconstruction_diagnostics = source.topology_reconstruction_diagnostics
    elif graph is not None:
        prepare = getattr(target, "_prepare_writer_graph", None)
        if callable(prepare):
            graph = prepare(original, graph, options)
        # Bond tuples alone omit atom chirality and double-bond stereo references.
        if status == "succeeded":
            target._apply_reconstruction_result(graph)
        else:
            target._set_provided_topology(graph)


def clone_frame(
    source: object,
    frame_cls: type[BaseChemFileFrame],
    *,
    file_path: str | None = None,
    require_graph: bool = False,
    target: str = "",
    options: dict[str, Any] | None = None,
    defer_graph: bool = False,
) -> Any:
    """Construct a target record without asking the source to serialize or render itself."""
    options = options or {}
    modes = declared_modes(frame_cls)
    infer_from_result = not defer_graph and requests_graph(modes, options)
    graph = (
        graph_frame(source, modes=modes or GRAPH_MODES)
        if require_graph and not defer_graph
        else None
    )
    needs_geometry = getattr(frame_cls, "_uses_source_geometry", None)
    use_geometry = not callable(needs_geometry) or bool(needs_geometry(options))
    view = _StructureView(frame_cls) if defer_graph else None
    data = _frame_payload(
        graph if graph is not None else source,
        frame_cls,
        target,
        options,
        use_geometry=use_geometry,
        view=view,
    )
    if file_path is not None and issubclass(frame_cls, DiskStorageMixin):
        data["file_path"] = file_path
    prepare = getattr(frame_cls, "_prepare_export_fields", None) if defer_graph else None
    if prepare is None and target:
        prepare = getattr(frame_cls, "_prepare_writer_fields", None)
    adapter = getattr(frame_cls, "adapt_writer_payload", None)
    if callable(prepare):
        data = prepare(source, data, options)
    elif callable(adapter):
        adapted = adapter(data)
        if adapted is not None:
            data = adapted
    # A writer resolves output units when it reads the borrowed geometry.
    # Normalization requested for mutable models must not copy it here.
    context = (
        {"defer_render": True, "structure_view": view, "force_unit_transform": False}
        if view is not None
        else None
    )
    result = frame_cls.model_validate(data, from_attributes=True, context=context)
    if infer_from_result and graph is None and result.atoms:
        # Optional connectivity uses the positions and electronic state
        # resolved by the renderer, including any supplied replacements.
        graph = graph_frame(source, inference=result)
        if graph.atoms != result.atoms:
            raise ValueError("The supplied graph must match the rendered atoms in order")
    if graph is not None and graph is not result:
        _copy_materialized_graph(graph, result, original=source, options=options)
    return result


def clone_file_and_frames(
    source: object,
    file_cls: type[BaseChemFile],
    frame_cls: type[BaseChemFileFrame],
    *,
    file_path: str | None = None,
    frame_file_paths: dict[int, str] | None = None,
    frame: FrameSelector = "all",
    require_graph: bool = False,
    target: str = "",
    options: dict[str, Any] | None = None,
    single_frame: bool = False,
    defer_graph: bool = False,
) -> Any:
    # The container controls selection and output layout. All scientific
    # values, including each job's settings, come from the selected frames.
    frames = (source,) if single_frame else getattr(source, "frames", None)
    if frames is None:
        raise TypeError("A file writer requires a frames sequence.")
    file_data = {}
    if file_path is not None and issubclass(file_cls, DiskStorageMixin):
        file_data["file_path"] = file_path
    result = file_cls.model_validate(file_data)
    # A staged file renderer consumes the projected frames directly. It
    # needs their order and links, not copies of their metadata on the file.
    attach = result._attach_frame if defer_graph else result.append
    for index in normalize_frame_selector(frame, len(frames), validate_range=True):
        attach(
            clone_frame(
                frames[index],
                frame_cls,
                file_path=frame_file_paths.get(index) if frame_file_paths else None,
                require_graph=require_graph,
                target=target,
                options=options,
                defer_graph=defer_graph,
            )
        )
    return result


def _output_path(path: os.PathLike[str] | str | None, extension: str) -> str | None:
    if path is None:
        return None
    return f"{os.path.splitext(os.fspath(path))[0]}.{extension}"


class _RendererWriter:
    """File and frame writers share the frame renderer's declarations."""

    accepts_frame_data: ClassVar[bool] = True
    frame_cls: type[BaseChemFileFrame]
    format_id: str

    def _plan_frame(
        self, source: object, path: str | None, options: dict[str, Any]
    ) -> WriterPlan[Any]:
        plan_source = getattr(self.frame_cls, "_plan_export", None)
        if callable(plan_source):
            return cast(WriterPlan[Any], plan_source(source, file_path=path, **options))
        frame = clone_frame(
            source,
            self.frame_cls,
            file_path=path,
            target=self.format_id,
            options=options,
            defer_graph=True,
        )
        prepare = getattr(frame, "_prepare_export", None)
        if callable(prepare):
            return cast(WriterPlan[str], prepare(**options))
        # A third-party formatter may have no further preflight hook.
        return WriterPlan(partial(frame._render, **options))

    @property
    def writer_requirements(self) -> tuple[WriterMode, ...]:
        return declared_modes(self.frame_cls)

    @property
    def export_profile(self) -> Any:
        return getattr(self.frame_cls, "export_profile", None)

    @property
    def option_help(self) -> Any:
        return getattr(self.frame_cls, "option_help", {})

    @property
    def option_kinds(self) -> Any:
        return getattr(self.frame_cls, "option_kinds", {})

    @property
    def output_basenames(self) -> frozenset[str]:
        return getattr(self.frame_cls, "output_basenames", frozenset())

    @property
    def output_members(self) -> tuple[str, ...]:
        return getattr(self.frame_cls, "output_members", ())

    @property
    def additional_inputs(self) -> Any:
        return getattr(self.frame_cls, "additional_inputs", None)


@dataclass
class FileRendererWriter(_RendererWriter):
    format_id: str
    required_level: StructureLevel
    file_cls: type[Any]
    frame_cls: type[BaseChemFileFrame]
    priority: int
    output_extension: str | None = None
    single_frame: bool = False

    def prepare(
        self,
        value: object,
        *,
        frame: FrameSelector = -1,
        embed_in_one_file: bool = True,
        **kwargs: Any,
    ) -> WriterPlan[ExportValue]:
        """Select and project the target records without rendering the file."""
        if self.single_frame:
            frame, embed_in_one_file = 0, True
        path = _output_path(kwargs.pop("file_path", None), self.output_extension or self.format_id)
        frames = (value,) if self.single_frame else getattr(value, "frames", None)
        if frames is None and getattr(self.file_cls, "accepts_single_frame", False):
            return self._plan_frame(value, path, kwargs)
        if frames is None:
            raise TypeError(
                "A file writer requires a frames sequence on a BaseChemFile-compatible input."
            )
        indices = _selected_indices(frames, frame, self.frame_cls)
        # Like a frame's _plan_export, a file can borrow the selected data
        # directly. Passing indices separately preserves lazy access, absolute
        # frame numbers and per-record caches without attaching source frames.
        plan_source = getattr(self.file_cls, "_plan_export", None)
        if callable(plan_source):
            return cast(
                WriterPlan[ExportValue],
                plan_source(frames, indices, embed_in_one_file=embed_in_one_file, **kwargs),
            )
        paths: dict[int, str] = {}
        if path is not None:
            paths = (
                dict.fromkeys(indices, path)
                if embed_in_one_file
                else dict(zip(indices, frame_output_paths(path, indices, False), strict=True))
            )
        by_record = callable(getattr(self.file_cls, "_prepare_record_export", None))
        if by_record or callable(getattr(self.file_cls, "_prepare_file_export", None)):
            file = clone_file_and_frames(
                value,
                self.file_cls,
                self.frame_cls,
                file_path=path,
                frame_file_paths=paths,
                frame=[] if by_record else indices,
                target=self.format_id,
                options=kwargs,
                single_frame=self.single_frame,
                defer_graph=True,
            )
            if by_record:
                # Adjacent jobs can share declarations or headers. Keep each
                # projection independent of file links and reassemble in order.
                def project(index: int) -> Any:
                    return clone_frame(
                        frames[index],
                        self.frame_cls,
                        file_path=paths.get(index),
                        target=self.format_id,
                        options=kwargs,
                        defer_graph=True,
                    )

                return file._prepare_record_export(
                    indices, project, embed_in_one_file=embed_in_one_file, **kwargs
                )
            return file._prepare_file_export(embed_in_one_file=embed_in_one_file, **kwargs)

        def select(index: int) -> WriterPlan[str]:
            return self._plan_frame(frames[index], paths.get(index), kwargs)

        plans = {i: prepare_record(i, select) for i in dict.fromkeys(indices)}
        separator = self.file_cls.file_frame_separator

        def render() -> str | list[str]:
            items = list(render_records(indices, plans))
            if not embed_in_one_file:
                return items
            if len(items) > 1 and any(not item.strip() for item in items):
                raise ValueError("Cannot combine frames with missing output")
            return separator.join(items)

        return WriterPlan(
            render,
            graph_frames=tuple(item for plan in plans.values() for item in plan.graph_frames),
            before_graph=tuple(check for plan in plans.values() for check in plan.before_graph),
            in_process=any(plan.in_process for plan in plans.values()),
        )

    def write(
        self,
        value: object,
        *,
        frame: FrameSelector = -1,
        embed_in_one_file: bool = True,
        **kwargs: Any,
    ) -> object:
        return write_prepared(
            self.prepare,
            value,
            "frame" if self.single_frame else "file",
            frame=frame,
            embed_in_one_file=embed_in_one_file,
            **kwargs,
        )


@dataclass
class FrameRendererWriter(_RendererWriter):
    format_id: str
    required_level: StructureLevel
    frame_cls: type[BaseChemFileFrame]
    priority: int
    output_extension: str | None = None

    def prepare(self, value: object, **kwargs: Any) -> WriterPlan[ExportValue]:
        path = _output_path(kwargs.pop("file_path", None), self.output_extension or self.format_id)
        kwargs.pop("frame", None)
        kwargs.pop("embed_in_one_file", None)
        return self._plan_frame(value, path, kwargs)

    def write(self, value: object, **kwargs: Any) -> object:
        return write_prepared(self.prepare, value, "frame", **kwargs)


@dataclass(frozen=True, slots=True)
class LegacyFileFactory:
    """Keep historical constructor imports usable without a second codec implementation."""

    format_id: str
    file_cls: type[BaseChemFile]
    frame_cls: type[BaseChemFileFrame]
    required_level: StructureLevel = StructureLevel.COORDS
    priority: int = 100

    def __call__(
        self,
        format_id: str | None = None,
        required_level: StructureLevel | None = None,
        priority: int | None = None,
    ) -> FileRendererWriter:
        return FileRendererWriter(
            self.format_id if format_id is None else format_id,
            self.required_level if required_level is None else required_level,
            self.file_cls,
            self.frame_cls,
            self.priority if priority is None else priority,
        )


def register_writer(
    registry: Registry,
    format_id: str,
    *,
    domain: WriterDomain | None = None,
    file_cls: type[BaseChemFile] | None = None,
    frame_cls: type[BaseChemFileFrame],
    frame_as_file: bool = False,
    output_extension: str | None = None,
    required_level: StructureLevel = StructureLevel.COORDS,
    default_graph_policy: GraphPolicy | None = None,
    priority: int = 100,
) -> None:
    """Register lazy, independent file and frame factories for a built-in format.

    Omit domain to share registration metadata. Specify one domain to expose
    just that entry or give it its own graph policy and priority.
    """
    if domain not in (None, "file", "frame"):
        raise ValueError(f"Unknown writer domain: {domain}")
    domains: tuple[WriterDomain, ...] = ("file", "frame") if domain is None else (domain,)
    for entry in domains:
        factory: Callable[[], WriterCodec]
        if entry == "file" or frame_as_file:
            if file_cls is None:
                raise ValueError("A model writer using file assembly requires file_cls")
            factory = partial(
                FileRendererWriter,
                format_id,
                required_level,
                file_cls,
                frame_cls,
                priority,
                output_extension,
                single_frame=entry == "frame",
            )
        else:
            factory = partial(
                FrameRendererWriter,
                format_id,
                required_level,
                frame_cls,
                priority,
                output_extension,
            )
        registry.register_writer_factory(
            factory,
            format_id=format_id,
            domain=entry,
            required_level=required_level,
            default_graph_policy=default_graph_policy,
            priority=priority,
        )


__all__ = [
    "FileRendererWriter",
    "FrameRendererWriter",
    "PlannedFileMixin",
    "SingleRecordFileMixin",
    "SingleRecordFrameMixin",
    "StructureLevel",
    "WriterCodec",
    "clone_frame",
    "clone_file_and_frames",
    "prepare_selected_records",
    "prepare_single_records",
    "register_writer",
    "render_single_records",
    "write_prepared",
]
