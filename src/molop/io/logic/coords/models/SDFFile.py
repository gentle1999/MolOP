"""SDF record containers and writer registration."""

from __future__ import annotations

from typing import TYPE_CHECKING

from molop.io.base_models.ChemFile import BaseCoordsFile
from molop.io.base_models.Mixins import (
    DiskStorageMixin,
    FileMixin,
    MemoryStorageMixin,
)
from molop.io.logic.coords.frame_models.SDFFileFrame import SDFFileFrameDisk, SDFFileFrameMemory


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class SDFFileMixin(FileMixin):
    # Both backends return complete records including their own terminator.
    file_frame_separator = ""


class SDFFileMemory(MemoryStorageMixin, SDFFileMixin, BaseCoordsFile[SDFFileFrameMemory]): ...


class SDFFileDisk(DiskStorageMixin, SDFFileMixin, BaseCoordsFile[SDFFileFrameDisk]): ...


def register(registry: Registry) -> None:
    from molop.io.codec_types import StructureLevel
    from molop.io.codecs._shared.writer_helpers import register_writer

    register_writer(
        registry,
        "sdf",
        file_cls=SDFFileDisk,
        frame_cls=SDFFileFrameDisk,
        required_level=StructureLevel.GRAPH,
        default_graph_policy="strict",
    )
