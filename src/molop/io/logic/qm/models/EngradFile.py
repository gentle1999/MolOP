"""Standalone energy and Cartesian gradient files."""

from molop.io.base_models.ChemFile import BaseCalcFile
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.logic.qm.frame_models.EngradFileFrame import (
    EngradFileFrameDisk,
    EngradFileFrameMemory,
)


class EngradFileMemory(MemoryStorageMixin, BaseCalcFile[EngradFileFrameMemory]): ...


class EngradFileDisk(DiskStorageMixin, BaseCalcFile[EngradFileFrameDisk]): ...


__all__ = ["EngradFileDisk", "EngradFileMemory"]
