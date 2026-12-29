from molop.io.base_models.ChemFile import BaseCalcFile
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.logic.cp2k.common import CP2KFields
from molop.io.logic.cp2k.output.frame_models.CP2KOutputFileFrame import (
    CP2KOutputFileFrameDisk,
    CP2KOutputFileFrameMemory,
)


class CP2KOutputFileMemory(
    MemoryStorageMixin, CP2KFields, BaseCalcFile[CP2KOutputFileFrameMemory]
): ...


class CP2KOutputFileDisk(DiskStorageMixin, CP2KFields, BaseCalcFile[CP2KOutputFileFrameDisk]): ...


CP2KOutputFileMemory.model_rebuild()
CP2KOutputFileDisk.model_rebuild()
