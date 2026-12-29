from molop.io.base_models.ChemFileFrame import BaseCalcFrame
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.logic.qm.common import CommonQMFields
from molop.io.logic.qm.periodic import PeriodicResultFields
from molop.io.logic.vasp.common import VASPEnergyFields


class VasprunFileFrameMemory(
    MemoryStorageMixin,
    PeriodicResultFields,
    VASPEnergyFields,
    CommonQMFields,
    BaseCalcFrame["VasprunFileFrameMemory"],
): ...


class VasprunFileFrameDisk(
    DiskStorageMixin,
    PeriodicResultFields,
    VASPEnergyFields,
    CommonQMFields,
    BaseCalcFrame["VasprunFileFrameDisk"],
): ...


VasprunFileFrameMemory.model_rebuild()
VasprunFileFrameDisk.model_rebuild()
