from __future__ import annotations

from typing import TYPE_CHECKING

from molop.io.base_models.ChemFile import BaseQMInputFile
from molop.io.base_models.Mixins import (
    DiskStorageMixin,
    FileMixin,
    MemoryStorageMixin,
)
from molop.io.logic.orca.input.frame_models.ORCAInpFileFrame import (
    ORCAInpFileFrameDisk,
    ORCAInpFileFrameMemory,
)


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class ORCAInpFileMixin(FileMixin):
    """Structured and renderable ORCA input file model."""

    file_frame_separator = "\n$new_job\n"


class ORCAInpFileMemory(
    MemoryStorageMixin, ORCAInpFileMixin, BaseQMInputFile[ORCAInpFileFrameMemory]
): ...


class ORCAInpFileDisk(
    DiskStorageMixin, ORCAInpFileMixin, BaseQMInputFile[ORCAInpFileFrameDisk]
): ...


def register(registry: Registry) -> None:
    from molop.io.codecs._shared.writer_helpers import register_writer

    register_writer(
        registry,
        "orcainp",
        file_cls=ORCAInpFileDisk,
        frame_cls=ORCAInpFileFrameDisk,
        output_extension="inp",
    )
