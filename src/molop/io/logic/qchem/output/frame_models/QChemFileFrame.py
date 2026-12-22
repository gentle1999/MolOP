from molop.io.base_models.ChemFileFrame import BaseCalcFrame
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.logic.qchem.output.common import QChemFields


class QChemFileFrameMemory(
    MemoryStorageMixin, QChemFields, BaseCalcFrame["QChemFileFrameMemory"]
): ...


class QChemFileFrameDisk(DiskStorageMixin, QChemFields, BaseCalcFrame["QChemFileFrameDisk"]): ...


QChemFileFrameMemory.model_rebuild()
QChemFileFrameDisk.model_rebuild()
