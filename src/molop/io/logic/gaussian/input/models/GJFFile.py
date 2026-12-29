"""Gaussian input containers and writer registration."""

from __future__ import annotations

from typing import TYPE_CHECKING

from molop.io.base_models.ChemFile import BaseQMInputFile
from molop.io.base_models.Mixins import (
    DiskStorageMixin,
    FileMixin,
    MemoryStorageMixin,
)
from molop.io.logic.gaussian.input.frame_models.GJFFileFrame import (
    GJFFileFrameDisk,
    GJFFileFrameMemory,
)


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class GJFFileMixin(FileMixin):
    file_frame_separator = "\n--Link1--\n"


class GJFFileMemory(MemoryStorageMixin, GJFFileMixin, BaseQMInputFile[GJFFileFrameMemory]): ...


class GJFFileDisk(DiskStorageMixin, GJFFileMixin, BaseQMInputFile[GJFFileFrameDisk]): ...


def register(registry: Registry) -> None:
    from molop.io.codecs._shared.writer_helpers import register_writer
    from molop.io.logic.gaussian.input._diagnostics import discarded_gaussian_connectivity

    registry.register_export_metadata(discarded_gaussian_connectivity)
    register_writer(
        registry,
        "gjf",
        file_cls=GJFFileDisk,
        frame_cls=GJFFileFrameDisk,
        default_graph_policy="prefer",
    )
