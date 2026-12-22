"""Wavefunction interchange files."""

from molop.io.base_models.ChemFile import BaseCalcFile
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.logic.wavefunction.frame_models.WavefunctionFileFrame import (
    WavefunctionFileFrameDisk,
    WavefunctionFileFrameMemory,
)


class WavefunctionFileMemory(MemoryStorageMixin, BaseCalcFile[WavefunctionFileFrameMemory]): ...


class WavefunctionFileDisk(DiskStorageMixin, BaseCalcFile[WavefunctionFileFrameDisk]): ...


__all__ = ["WavefunctionFileDisk", "WavefunctionFileMemory"]
