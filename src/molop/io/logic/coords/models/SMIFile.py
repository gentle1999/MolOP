"""SMILES record containers and writer registration."""

from __future__ import annotations

from typing import TYPE_CHECKING

from molop.io.base_models.ChemFile import BaseCoordsFile
from molop.io.base_models.Mixins import (
    DiskStorageMixin,
    FileMixin,
    MemoryStorageMixin,
)
from molop.io.logic.coords.frame_models.SMIFileFrame import SMIFileFrameDisk, SMIFileFrameMemory


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class SMIFileMixin(FileMixin):
    file_frame_separator = "\n"


class SMIFileMemory(MemoryStorageMixin, SMIFileMixin, BaseCoordsFile[SMIFileFrameMemory]): ...


class SMIFileDisk(DiskStorageMixin, SMIFileMixin, BaseCoordsFile[SMIFileFrameDisk]): ...


def register(registry: Registry) -> None:
    from molop.io.codec_types import StructureLevel
    from molop.io.codecs._shared.writer_helpers import register_writer

    register_writer(
        registry,
        "smi",
        file_cls=SMIFileDisk,
        frame_cls=SMIFileFrameDisk,
        required_level=StructureLevel.GRAPH,
        default_graph_policy="strict",
    )
