from molop.io.base_models.ChemFileFrame import BaseCalcFrame
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.logic.qm.common import CommonQMFields


class QChemFileFrameMemory(
    MemoryStorageMixin, CommonQMFields, BaseCalcFrame["QChemFileFrameMemory"]
): ...


class QChemFileFrameDisk(DiskStorageMixin, CommonQMFields, BaseCalcFrame["QChemFileFrameDisk"]): ...


QChemFileFrameMemory.model_rebuild()
QChemFileFrameDisk.model_rebuild()
