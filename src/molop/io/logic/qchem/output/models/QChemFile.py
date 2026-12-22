from molop.io.base_models.ChemFile import BaseCalcFile
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.logic.qchem.output.common import QChemFields
from molop.io.logic.qchem.output.frame_models.QChemFileFrame import (
    QChemFileFrameDisk,
    QChemFileFrameMemory,
)


class QChemFileMemory(MemoryStorageMixin, QChemFields, BaseCalcFile[QChemFileFrameMemory]): ...


class QChemFileDisk(DiskStorageMixin, QChemFields, BaseCalcFile[QChemFileFrameDisk]): ...


QChemFileMemory.model_rebuild()
QChemFileDisk.model_rebuild()
