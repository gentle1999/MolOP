from molop.io.base_models.ChemFile import BaseCalcFile
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.logic.qchem.output.frame_models.QChemFileFrame import (
    QChemFileFrameDisk,
    QChemFileFrameMemory,
)
from molop.io.logic.qm.common import CommonQMFields


class QChemFileMemory(MemoryStorageMixin, CommonQMFields, BaseCalcFile[QChemFileFrameMemory]): ...


class QChemFileDisk(DiskStorageMixin, CommonQMFields, BaseCalcFile[QChemFileFrameDisk]): ...


QChemFileMemory.model_rebuild()
QChemFileDisk.model_rebuild()
