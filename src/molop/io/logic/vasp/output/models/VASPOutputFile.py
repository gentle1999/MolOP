"""VASP OUTCAR results in source order."""

from molop.io.base_models.ChemFile import BaseCalcFile
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.logic.qm.common import CommonQMFields
from molop.io.logic.vasp.output.frame_models.VASPOutputFileFrame import (
    VASPOutputFileFrameDisk,
    VASPOutputFileFrameMemory,
)


class VASPOutputFileMemory(
    MemoryStorageMixin, CommonQMFields, BaseCalcFile[VASPOutputFileFrameMemory]
): ...


class VASPOutputFileDisk(
    DiskStorageMixin, CommonQMFields, BaseCalcFile[VASPOutputFileFrameDisk]
): ...


VASPOutputFileMemory.model_rebuild()
VASPOutputFileDisk.model_rebuild()
