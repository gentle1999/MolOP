"""KPOINTS sampling documents, one per selected record."""

from __future__ import annotations

from typing import TYPE_CHECKING

from molop.io.base_models.ChemFile import BaseChemFile
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.codecs._shared.writer_helpers import LegacyFileFactory, SingleRecordFileMixin
from molop.io.logic.vasp.input.frame_models.KPOINTSFileFrame import (
    KPOINTSFileFrameDisk,
    KPOINTSFileFrameMemory,
)


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class KPOINTSFileMemory(
    MemoryStorageMixin, SingleRecordFileMixin, BaseChemFile[KPOINTSFileFrameMemory]
):
    _frame_type = KPOINTSFileFrameMemory


class KPOINTSFileDisk(DiskStorageMixin, SingleRecordFileMixin, BaseChemFile[KPOINTSFileFrameDisk]):
    _frame_type = KPOINTSFileFrameDisk


KPOINTSWriter = LegacyFileFactory("kpoints", KPOINTSFileDisk, KPOINTSFileFrameDisk)


def register(registry: Registry) -> None:
    from molop.io.codecs._shared.writer_helpers import register_writer

    with registry._registration(__name__) as needed:
        if needed:
            register_writer(
                registry, "kpoints", file_cls=KPOINTSFileDisk, frame_cls=KPOINTSFileFrameDisk
            )
