"""An ionic step in VASP's Cartesian reference frame."""

from molop.io.base_models.ChemFileFrame import BaseCalcFrame
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.logic.qm.common import CommonQMFields
from molop.io.logic.qm.periodic import PeriodicResultFields
from molop.io.logic.vasp.common import VASPEnergyFields


class VASPOutputFileFrameMemory(
    MemoryStorageMixin,
    CommonQMFields,
    PeriodicResultFields,
    VASPEnergyFields,
    BaseCalcFrame["VASPOutputFileFrameMemory"],
): ...


class VASPOutputFileFrameDisk(
    DiskStorageMixin,
    CommonQMFields,
    PeriodicResultFields,
    VASPEnergyFields,
    BaseCalcFrame["VASPOutputFileFrameDisk"],
): ...


VASPOutputFileFrameMemory.model_rebuild()
VASPOutputFileFrameDisk.model_rebuild()
