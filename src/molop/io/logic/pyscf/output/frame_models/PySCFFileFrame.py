from molop.io.base_models.ChemFileFrame import BaseCalcFrame
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.logic.qm.common import CommonQMFields


class PySCFFileFrameMemory(
    MemoryStorageMixin, CommonQMFields, BaseCalcFrame["PySCFFileFrameMemory"]
): ...


class PySCFFileFrameDisk(DiskStorageMixin, CommonQMFields, BaseCalcFrame["PySCFFileFrameDisk"]): ...


PySCFFileFrameMemory.model_rebuild()
PySCFFileFrameDisk.model_rebuild()
