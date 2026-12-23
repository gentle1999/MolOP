from molop.io.base_models.ChemFile import BaseCalcFile
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.logic.pyscf.output.frame_models.PySCFFileFrame import (
    PySCFFileFrameDisk,
    PySCFFileFrameMemory,
)
from molop.io.logic.qm.common import CommonQMFields


class PySCFFileMemory(MemoryStorageMixin, CommonQMFields, BaseCalcFile[PySCFFileFrameMemory]): ...


class PySCFFileDisk(DiskStorageMixin, CommonQMFields, BaseCalcFile[PySCFFileFrameDisk]): ...


PySCFFileMemory.model_rebuild()
PySCFFileDisk.model_rebuild()
