"""INCAR control documents, one per selected record."""

from __future__ import annotations

from typing import TYPE_CHECKING

from molop.io.base_models.ChemFile import BaseChemFile
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.codecs._shared.writer_helpers import LegacyFileFactory, SingleRecordFileMixin
from molop.io.logic.vasp.input.frame_models.INCARFileFrame import (
    INCARFileFrameDisk,
    INCARFileFrameMemory,
)


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class INCARFileMemory(
    MemoryStorageMixin, SingleRecordFileMixin, BaseChemFile[INCARFileFrameMemory]
):
    _frame_type = INCARFileFrameMemory


class INCARFileDisk(DiskStorageMixin, SingleRecordFileMixin, BaseChemFile[INCARFileFrameDisk]):
    _frame_type = INCARFileFrameDisk


INCARWriter = LegacyFileFactory("incar", INCARFileDisk, INCARFileFrameDisk)


def register(registry: Registry) -> None:
    from molop.io.codecs._shared.writer_helpers import register_writer

    with registry._registration(__name__) as needed:
        if needed:
            register_writer(registry, "incar", file_cls=INCARFileDisk, frame_cls=INCARFileFrameDisk)
