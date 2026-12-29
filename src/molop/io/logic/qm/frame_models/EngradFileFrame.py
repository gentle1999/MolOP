"""Energy, geometry and gradient records shared by ORCA and xTB."""

from molop.io.base_models.ChemFileFrame import BaseCalcFrame
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin


class EngradFileFrameMemory(MemoryStorageMixin, BaseCalcFrame["EngradFileFrameMemory"]): ...


class EngradFileFrameDisk(DiskStorageMixin, BaseCalcFrame["EngradFileFrameDisk"]): ...


__all__ = ["EngradFileFrameDisk", "EngradFileFrameMemory"]
