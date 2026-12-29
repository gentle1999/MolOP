from __future__ import annotations

from collections.abc import Callable, Sequence
from typing import TYPE_CHECKING, Any, cast

from molop.io.base_models.ChemFile import BaseQMInputFile
from molop.io.base_models.Mixins import (
    DiskStorageMixin,
    FileMixin,
    MemoryStorageMixin,
)
from molop.io.codec_types import WriterPlan
from molop.io.codecs._export.records import prepare_record, render_records
from molop.io.logic.psi4.input.frame_models.Psi4InpFileFrame import (
    Declarations,
    Psi4InpFileFrameDisk,
    Psi4InpFileFrameMemory,
    Psi4InpFileFrameMixin,
    Psi4Sections,
)


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class Psi4InpFileMixin(FileMixin):
    """Structured and renderable Psi4 input file model."""

    file_frame_separator = "\npsi4.core.clean_options()\n\n"

    def _prepare_file_export(
        self, *, embed_in_one_file: bool, **kwargs: Any
    ) -> WriterPlan[str | list[str]]:
        frames = cast(Any, self).frames
        return self._prepare_record_export(
            range(len(frames)), frames.__getitem__, embed_in_one_file=embed_in_one_file, **kwargs
        )

    def _prepare_record_export(
        self,
        indices: Sequence[int],
        project: Callable[[int], Any],
        *,
        embed_in_one_file: bool,
        **kwargs: Any,
    ) -> WriterPlan[str | list[str]]:
        return self._prepare_jobs(
            self.file_frame_separator,
            indices,
            project,
            embed_in_one_file=embed_in_one_file,
            **kwargs,
        )

    @staticmethod
    def _prepare_jobs(
        separator: str,
        indices: Sequence[int],
        project: Callable[[int], Any],
        *,
        embed_in_one_file: bool,
        **kwargs: Any,
    ) -> WriterPlan[str | list[str]]:
        order = tuple(indices)
        share = embed_in_one_file and len(order) > 1 and kwargs.get("method") is None

        def select(index: int) -> WriterPlan[Psi4Sections | str]:
            job = Psi4InpFileFrameMixin._prepare_job(project(index), **kwargs)
            # Only native jobs sharing one file need the preceding declaration.
            # Standalone jobs can reuse their complete text.
            return WriterPlan(job.sections if share else lambda: job(None))

        jobs = {i: prepare_record(i, select) for i in dict.fromkeys(order)}

        def render() -> str | list[str]:
            declarations: Declarations = {}
            texts = [
                part if isinstance(part, str) else part.render(declarations)
                for part in render_records(order, jobs)
            ]
            return separator.join(texts) if embed_in_one_file else texts

        return WriterPlan(render)

    def _render_frames_in_one_file(self, frame_ids: Sequence[int], **kwargs: Any) -> str:
        frames = cast(Any, self).frames
        plan = self._prepare_record_export(
            frame_ids, frames.__getitem__, embed_in_one_file=True, **kwargs
        )
        return cast(str, plan.render())

    def _render_frames(self, frame_ids: Sequence[int], **kwargs: Any) -> list[str]:
        frames = cast(Any, self).frames
        plan = self._prepare_record_export(
            frame_ids, frames.__getitem__, embed_in_one_file=False, **kwargs
        )
        return cast(list[str], plan.render())


class Psi4InpFileMemory(
    MemoryStorageMixin, Psi4InpFileMixin, BaseQMInputFile[Psi4InpFileFrameMemory]
): ...


class Psi4InpFileDisk(
    DiskStorageMixin, Psi4InpFileMixin, BaseQMInputFile[Psi4InpFileFrameDisk]
): ...


def register(registry: Registry) -> None:
    from molop.io.codecs._shared.writer_helpers import register_writer

    register_writer(
        registry,
        "psi4inp",
        file_cls=Psi4InpFileDisk,
        frame_cls=Psi4InpFileFrameDisk,
        output_extension="dat",
    )
