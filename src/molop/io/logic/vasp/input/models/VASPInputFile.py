"""VASP calculation directories, one per selected record."""

from __future__ import annotations

from typing import TYPE_CHECKING

from molop.io.base_models.ChemFile import BaseQMInputFile
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.codecs._shared.writer_helpers import LegacyFileFactory, SingleRecordFileMixin
from molop.io.logic.vasp.input._requirements import INCAR as INCAR
from molop.io.logic.vasp.input._requirements import KPOINTS as KPOINTS
from molop.io.logic.vasp.input.frame_models.INCARFileFrame import (
    INCARFileFrameDisk as INCARFileFrameDisk,
)
from molop.io.logic.vasp.input.frame_models.INCARFileFrame import (
    resolve_incar as resolve_incar,
)
from molop.io.logic.vasp.input.frame_models.KPOINTSFileFrame import (
    KPOINTSFileFrameDisk as KPOINTSFileFrameDisk,
)
from molop.io.logic.vasp.input.frame_models.KPOINTSFileFrame import (
    resolve_kpoints as resolve_kpoints,
)
from molop.io.logic.vasp.input.frame_models.VASPInputFileFrame import (
    VASPInputFileFrameDisk,
    VASPInputFileFrameMemory,
)
from molop.io.logic.vasp.input.models import INCARFile, KPOINTSFile


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class VASPInputFileMemory(
    MemoryStorageMixin, SingleRecordFileMixin, BaseQMInputFile[VASPInputFileFrameMemory]
):
    _frame_type = VASPInputFileFrameMemory


class VASPInputFileDisk(
    DiskStorageMixin, SingleRecordFileMixin, BaseQMInputFile[VASPInputFileFrameDisk]
):
    _frame_type = VASPInputFileFrameDisk


# Preserve imports from before standalone controls had their own registrations.
INCARFileDisk = INCARFile.INCARFileDisk
KPOINTSFileDisk = KPOINTSFile.KPOINTSFileDisk
INCARWriter = INCARFile.INCARWriter
KPOINTSWriter = KPOINTSFile.KPOINTSWriter
VASPInputWriter = LegacyFileFactory("vaspinp", VASPInputFileDisk, VASPInputFileFrameDisk)


def register(registry: Registry) -> None:
    from molop.io.codecs._shared.writer_helpers import register_writer

    with registry._registration(__name__) as needed:
        if needed:
            register_writer(
                registry, "vaspinp", file_cls=VASPInputFileDisk, frame_cls=VASPInputFileFrameDisk
            )
            # Historically this entry point also installed the two standalone controls.
            INCARFile.register(registry)
            KPOINTSFile.register(registry)
