"""XYZ trajectory containers and writer registration."""

from __future__ import annotations

from typing import TYPE_CHECKING

from molop.io.base_models.ChemFile import BaseCoordsFile
from molop.io.base_models.Mixins import (
    DiskStorageMixin,
    FileMixin,
    MemoryStorageMixin,
)
from molop.io.logic.coords.frame_models.XYZFileFrame import (
    ExtendedXYZFileFrameDisk,
    XYZFileFrameDisk,
    XYZFileFrameMemory,
)


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class XYZFileMixin(FileMixin):
    file_frame_separator = "\n"


class XYZFileMemory(MemoryStorageMixin, XYZFileMixin, BaseCoordsFile[XYZFileFrameMemory]): ...


class XYZFileDisk(DiskStorageMixin, XYZFileMixin, BaseCoordsFile[XYZFileFrameDisk]): ...


def register(registry: Registry) -> None:
    from molop.io.codecs._shared.writer_helpers import register_writer

    register_writer(registry, "xyz", file_cls=XYZFileDisk, frame_cls=ExtendedXYZFileFrameDisk)
