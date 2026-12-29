"""Gaussian log containers and the synthetic log writer registration."""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from typing import TYPE_CHECKING, Any, Protocol, TypeAlias, cast

from pydantic import Field

from molop.io.base_models.ChemFile import BaseCalcFile
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.codec_types import WriterPlan
from molop.io.codecs._export.records import prepare_part
from molop.io.frame_selection import FrameSelector, normalize_frame_selector
from molop.io.logic.gaussian.input.GaussianLink0 import render_gaussian_link0_shared_memory_line
from molop.io.logic.gaussian.input.GaussianRoute import GaussianRouteSemanticFieldsMixin
from molop.io.logic.gaussian.log.frame_models.G16LogFileFrame import (
    G16LogFileFrameDisk,
    G16LogFileFrameMemory,
)
from molop.io.logic.gaussian.log.renderer import (
    render_fakeg_header,
    render_fakeg_optimization_summary,
    strip_fakeg_runtime_lines,
)
from molop.utils.types import Array4x4


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


Frame: TypeAlias = G16LogFileFrameMemory | G16LogFileFrameDisk


class G16LogFileMixin(GaussianRouteSemanticFieldsMixin):
    standard_orientation_transformation_matrix: Array4x4 | None = Field(
        default=None,
        description="Transformation matrix to standard orientation, unit is `angstrom`",
        title="Transformation matrix to standard orientation",
        repr=False,
    )

    def _render_fakeg_header(self, first_frame: Frame | None = None) -> str:
        typed_self = cast(_HasG16RenderedFrames, self)
        if first_frame is None and typed_self.frames:
            first_frame = typed_self.frames[0]
        if first_frame is not None and first_frame._deferred_orientations:
            # A worker can return a cached body without returning the input
            # coordinates it recovered for the symbolic Z-matrix.
            first_frame._ensure_input_orientation()
        metadata = first_frame if first_frame is not None else typed_self
        cpu_line = (
            render_gaussian_link0_shared_memory_line(metadata.options) if metadata.options else None
        )
        return render_fakeg_header(metadata, first_frame, cpu_line)

    @staticmethod
    def _render_standalone_body(
        frame: Frame,
        *,
        bodies: Mapping[int, str] | None = None,
        **kwargs,
    ) -> str:
        body = bodies[id(frame)] if bodies is not None else frame._render(**kwargs)
        summary = render_fakeg_optimization_summary(
            frame.geometry_optimization_status, step_number=1
        )
        return "\n\n".join(section for section in (body, summary) if section)

    def _render_fakeg_multiframe_file(
        self,
        frames: Sequence[Frame],
        *,
        summarize: bool,
        bodies: Mapping[int, str] | None = None,
    ) -> str:
        # A single calculation can alternate optimization and frequency
        # sections. Never gather the frequency frames at the end of the file.
        steps = [
            frame
            for frame in frames
            if frame.vibrations is not None
            or (
                frame.geometry_optimization_status is not None
                and frame.energies is not None
                and frame.energies.total_energy is not None
            )
        ]
        if not steps:
            return ""
        ordered = steps if summarize else frames
        sections: list[str] = []
        previous_header = None
        for step, frame in enumerate(ordered, start=1):
            # Adjacent Link1 jobs can have identical atoms, charge and spin.
            # Do not let the first route or title label every later step.
            header = (frame.keywords, frame.title_card, frame.qm_software_version)
            if previous_header is not None and header != previous_header:
                sections.extend(
                    (
                        f" Link1:  Proceeding to internal job step number  {step}.",
                        self._render_fakeg_header(frame),
                    )
                )
            previous_header = header
            raw = bodies[id(frame)] if bodies is not None else frame._render()
            sections.append(strip_fakeg_runtime_lines(raw))
            if summary := render_fakeg_optimization_summary(
                frame.geometry_optimization_status, step_number=step
            ):
                sections.append(summary)
            if (
                step == len(ordered)
                or frame.vibrations is not None
                or ordered[step].vibrations is not None
            ):
                sections.append(" Normal termination of Gaussian")
        return "\n\n".join(section for section in sections if section)

    def _render_fakeg_selection(
        self,
        selected_frames: Sequence[Frame],
        *,
        _summarize: bool = False,
        bodies: Mapping[int, str] | None = None,
        **kwargs: Any,
    ) -> str:
        first = selected_frames[0]
        if len(selected_frames) > 1:
            same_system = all(
                (frame.atoms, frame.charge, frame.multiplicity, frame.options)
                == (first.atoms, first.charge, first.multiplicity, first.options)
                for frame in selected_frames[1:]
            )
            body = (
                self._render_fakeg_multiframe_file(
                    selected_frames, summarize=_summarize, bodies=bodies
                )
                if same_system
                else ""
            )
            if not body:
                # Independent structures need a header per job. This also
                # carries their individual charges and spin multiplicities.
                jobs: list[str] = []
                for index, frame in enumerate(selected_frames, start=1):
                    if index > 1:
                        jobs.append(f" Link1:  Proceeding to internal job step number  {index}.")
                    jobs.extend(
                        (
                            self._render_fakeg_header(frame),
                            self._render_standalone_body(frame, bodies=bodies, **kwargs),
                        )
                    )
                return "\n\n".join(jobs)
        else:
            body = self._render_standalone_body(first, bodies=bodies, **kwargs)
        sections = [self._render_fakeg_header(first)]
        if body:
            sections.append(body)
        return "\n\n".join(sections)

    def _prepare_record_export(
        self,
        indices: Sequence[int],
        project: Callable[[int], Any],
        *,
        embed_in_one_file: bool,
        **kwargs: Any,
    ) -> WriterPlan[str | list[str]]:
        """Keep component bodies independent of Link1 headers and step numbering."""

        def select(index: int) -> tuple[Frame, WriterPlan[str]]:
            frame: Frame = project(index)
            return frame, frame._prepare_export(**kwargs)

        records = {i: prepare_part(i, select) for i in dict.fromkeys(indices)}
        if not records:
            raise ValueError("fakeG requires a non-empty geometry for each selected frame")

        def render() -> str | list[str]:
            bodies = {id(frame): work.render() for frame, work in records.values()}
            if embed_in_one_file:
                frames = [records[i][0] for i in indices]
                return self._render_fakeg_selection(frames, bodies=bodies, **kwargs)
            documents = {
                i: self._render_fakeg_selection([frame], bodies=bodies, **kwargs)
                for i, (frame, _) in records.items()
            }
            return [documents[i] for i in indices]

        return WriterPlan(render)

    def _prepare_file_export(
        self, *, embed_in_one_file: bool, **kwargs: Any
    ) -> WriterPlan[str | list[str]]:
        frames = cast(_HasG16RenderedFrames, self).frames
        return self._prepare_record_export(
            range(len(frames)), frames.__getitem__, embed_in_one_file=embed_in_one_file, **kwargs
        )

    def _render_frames_in_one_file(
        self, frame_ids: Sequence[int], *, _summarize: bool = False, **kwargs
    ) -> str:
        typed_self = cast(_HasG16RenderedFrames, self)
        selected_frames = [typed_self.frames[index] for index in frame_ids]
        if not selected_frames or any(not frame.atoms for frame in selected_frames):
            raise ValueError("fakeG requires a non-empty geometry for each selected frame")
        return self._render_fakeg_selection(selected_frames, _summarize=_summarize, **kwargs)

    def _render_frames(self, frame_ids: Sequence[int], **kwargs) -> list[str]:
        # Registry writers produce standalone files, each with its own header.
        return [self._render_frames_in_one_file([index], **kwargs) for index in frame_ids]

    def render_fakeg(
        self,
        frame: FrameSelector = "all",
        *,
        embed_in_one_file: bool = True,
        **kwargs,
    ) -> str | list[str]:
        typed_self = cast(_HasG16RenderedFrames, self)
        frame_ids = normalize_frame_selector(
            frame,
            len(typed_self.frames),
            parameter_name="frame",
            validate_range=True,
        )
        if embed_in_one_file:
            # The direct all-frame preview summarizes optimization steps.
            # Registry conversions and explicit selections retain every frame.
            return self._render_frames_in_one_file(
                frame_ids, _summarize=isinstance(frame, str) and frame == "all", **kwargs
            )
        # Direct frame rendering also supports inspecting just the body blocks.
        return [typed_self.frames[index]._render(**kwargs) for index in frame_ids]


class G16LogFileMemory(
    MemoryStorageMixin, G16LogFileMixin, BaseCalcFile[G16LogFileFrameMemory]
): ...


class G16LogFileDisk(DiskStorageMixin, G16LogFileMixin, BaseCalcFile[G16LogFileFrameDisk]): ...


def register(registry: Registry) -> None:
    from molop.io.codecs._shared.writer_helpers import register_writer

    register_writer(
        registry,
        "fakeg",
        file_cls=G16LogFileDisk,
        frame_cls=G16LogFileFrameDisk,
        frame_as_file=True,
    )


class _HasG16RenderedFrames(Protocol):
    charge: int
    multiplicity: int
    qm_software_version: str
    options: str
    keywords: str
    title_card: str

    @property
    def frames(self) -> list[Frame]: ...
