"""Coordinate-bearing wavefunction, grid or vibrational interchange data."""

from typing import Any, cast

from pydantic import model_validator
from typing_extensions import Self

from molop.io.base_models.ChemFileFrame import BaseCalcFrame
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin


class WavefunctionFileFrameMixin:
    @model_validator(mode="after")
    def physical_check(self) -> Self:
        # Molden also allows selected modes or all 3N unprojected modes.
        frame = cast(Any, self)
        if frame.vibrations and len(frame.vibrations) > 3 * len(frame.atoms):
            raise ValueError("More vibrational modes than Cartesian coordinates")
        return self


class WavefunctionFileFrameMemory(
    MemoryStorageMixin, WavefunctionFileFrameMixin, BaseCalcFrame["WavefunctionFileFrameMemory"]
): ...


class WavefunctionFileFrameDisk(
    DiskStorageMixin, WavefunctionFileFrameMixin, BaseCalcFrame["WavefunctionFileFrameDisk"]
): ...


WavefunctionFileFrameMemory.model_rebuild()
WavefunctionFileFrameDisk.model_rebuild()

__all__ = ["WavefunctionFileFrameDisk", "WavefunctionFileFrameMemory"]
