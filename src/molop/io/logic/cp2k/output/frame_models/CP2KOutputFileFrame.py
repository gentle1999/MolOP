from molop.io.base_models.ChemFileFrame import BaseCalcFrame
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.logic.cp2k.common import CP2KFields
from molop.io.logic.qm.periodic import PeriodicResultFields


class CP2KOutputFileFrameMemory(
    MemoryStorageMixin,
    PeriodicResultFields,
    CP2KFields,
    BaseCalcFrame["CP2KOutputFileFrameMemory"],
): ...


class CP2KOutputFileFrameDisk(
    DiskStorageMixin, PeriodicResultFields, CP2KFields, BaseCalcFrame["CP2KOutputFileFrameDisk"]
): ...


CP2KOutputFileFrameMemory.model_rebuild()
CP2KOutputFileFrameDisk.model_rebuild()
