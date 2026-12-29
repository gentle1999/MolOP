from molop.io.base_models.ChemFile import BaseCalcFile
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.logic.qm.common import CommonQMFields
from molop.io.logic.vasp.xml.frame_models.VasprunFileFrame import (
    VasprunFileFrameDisk,
    VasprunFileFrameMemory,
)


class VasprunFileMemory(
    MemoryStorageMixin, CommonQMFields, BaseCalcFile[VasprunFileFrameMemory]
): ...


class VasprunFileDisk(DiskStorageMixin, CommonQMFields, BaseCalcFile[VasprunFileFrameDisk]): ...


VasprunFileMemory.model_rebuild()
VasprunFileDisk.model_rebuild()
