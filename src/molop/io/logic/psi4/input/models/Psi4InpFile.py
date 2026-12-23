from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, Any, cast

from molop.io.base_models.ChemFile import BaseQMInputFile
from molop.io.base_models.Mixins import (
    DiskStorageMixin,
    FileMixin,
    MemoryStorageMixin,
)
from molop.io.logic.psi4.input.frame_models.Psi4InpFileFrame import (
    Psi4InpFileFrameDisk,
    Psi4InpFileFrameMemory,
)
from molop.io.logic.psi4.input.renderer import render_psi4


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class Psi4InpFileMixin(FileMixin):
    """Structured and renderable Psi4 input file model."""

    file_frame_separator = "\npsi4.core.clean_options()\n\n"

    def _render_frames_in_one_file(self, frame_ids: Sequence[int], **kwargs: Any) -> str:
        if len(frame_ids) <= 1 or kwargs.get("method") is not None:
            return super()._render_frames_in_one_file(frame_ids, **kwargs)
        frames = cast(Any, self).frames
        declarations: dict[str, tuple[int, str]] = {}
        return self.file_frame_separator.join(
            render_psi4(frames[index], declarations, **kwargs) for index in frame_ids
        )


class Psi4InpFileMemory(
    MemoryStorageMixin, Psi4InpFileMixin, BaseQMInputFile[Psi4InpFileFrameMemory]
): ...


class Psi4InpFileDisk(
    DiskStorageMixin, Psi4InpFileMixin, BaseQMInputFile[Psi4InpFileFrameDisk]
): ...


def register(registry: Registry) -> None:
    """Register Psi4 input file and frame writer codecs."""

    from molop.io.codecs._shared.writer_helpers import (
        FileRendererWriter,
        FrameRendererWriter,
        StructureLevel,
        WriterCodec,
    )

    priority = 100

    @registry.writer_factory(
        format_id="psi4inp",
        required_level=StructureLevel.COORDS,
        domain="file",
        default_graph_policy="coords",
        priority=priority,
    )
    def _factory() -> WriterCodec:
        return cast(
            WriterCodec,
            FileRendererWriter(
                format_id="psi4inp",
                output_extension="dat",
                required_level=StructureLevel.COORDS,
                file_cls=Psi4InpFileDisk,
                frame_cls=Psi4InpFileFrameDisk,
                priority=priority,
            ),
        )

    @registry.writer_factory(
        format_id="psi4inp",
        required_level=StructureLevel.COORDS,
        domain="frame",
        default_graph_policy="coords",
        priority=priority,
    )
    def _frame_factory() -> WriterCodec:
        return cast(
            WriterCodec,
            FrameRendererWriter(
                format_id="psi4inp",
                output_extension="dat",
                required_level=StructureLevel.COORDS,
                frame_cls=Psi4InpFileFrameDisk,
                priority=priority,
            ),
        )
