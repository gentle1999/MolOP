from molop.io.base_models.ChemFile import BaseCalcFile
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.logic.psi4.output.frame_models.Psi4FileFrame import (
    Psi4FileFrameDisk,
    Psi4FileFrameMemory,
)
from molop.io.logic.qm.common import CommonQMFields


class Psi4FileMemory(MemoryStorageMixin, CommonQMFields, BaseCalcFile[Psi4FileFrameMemory]): ...


class Psi4FileDisk(DiskStorageMixin, CommonQMFields, BaseCalcFile[Psi4FileFrameDisk]): ...


Psi4FileMemory.model_rebuild()
Psi4FileDisk.model_rebuild()
