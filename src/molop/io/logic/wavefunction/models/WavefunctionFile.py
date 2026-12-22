"""Wavefunction interchange files."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

from molop.io.base_models.ChemFile import BaseCalcFile
from molop.io.base_models.DataClasses import ScalarGrid
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.codec_types import StructureLevel, WriterCodec
from molop.io.codecs._shared.writer_helpers import render_single_records
from molop.io.frame_selection import FrameSelector
from molop.io.logic.wavefunction._cube_writer import render_cube
from molop.io.logic.wavefunction._writers import render_wavefunction
from molop.io.logic.wavefunction.frame_models.WavefunctionFileFrame import (
    WavefunctionFileFrameDisk,
    WavefunctionFileFrameMemory,
)


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class WavefunctionFileMemory(MemoryStorageMixin, BaseCalcFile[WavefunctionFileFrameMemory]): ...


class WavefunctionFileDisk(DiskStorageMixin, BaseCalcFile[WavefunctionFileFrameDisk]): ...


@dataclass
class _WavefunctionWriter:
    format_id: str
    required_level: StructureLevel = StructureLevel.COORDS
    priority: int = 100

    def write(
        self,
        value: object,
        *,
        frame: FrameSelector = -1,
        embed_in_one_file: bool = True,
        occupied_only: bool = False,
        **kwargs: Any,
    ) -> str | list[str]:
        """Write the Gaussian basis and orbitals. Set occupied_only to omit virtual orbitals."""
        return render_single_records(
            value,
            frame,
            embed_in_one_file,
            lambda selected: render_wavefunction(selected, self.format_id, occupied_only),
            "wavefunction",
        )


@dataclass
class _CubeWriter:
    format_id: str = "cube"
    required_level: StructureLevel = StructureLevel.COORDS
    priority: int = 100

    def write(
        self,
        value: object,
        *,
        frame: FrameSelector = -1,
        embed_in_one_file: bool = True,
        grid: ScalarGrid | None = None,
        **kwargs: Any,
    ) -> str | list[str]:
        """Write a Cube from the frame's grid or an explicitly supplied scalar field.

        Parameters
        ----------
        grid : ScalarGrid, optional
            Sampled field to write. The CLI accepts a JSON object for small grids.
        """
        return render_single_records(
            value, frame, embed_in_one_file, lambda selected: render_cube(selected, grid), "grid"
        )


def register(registry: Registry) -> None:
    """Expose orbital and real-space output without reconstructing a molecular graph."""

    @registry.writer_factory(
        format_id="cube",
        required_level=StructureLevel.COORDS,
        domain="file",
        default_graph_policy="coords",
        priority=100,
    )
    def _cube_file() -> WriterCodec:
        return _CubeWriter()

    @registry.writer_factory(
        format_id="cube",
        required_level=StructureLevel.COORDS,
        domain="frame",
        default_graph_policy="coords",
        priority=100,
    )
    def _cube_frame() -> WriterCodec:
        return _CubeWriter()

    @registry.writer_factory(
        format_id="molden",
        required_level=StructureLevel.COORDS,
        domain="file",
        default_graph_policy="coords",
        priority=100,
    )
    def _molden_file() -> WriterCodec:
        return _WavefunctionWriter("molden")

    @registry.writer_factory(
        format_id="molden",
        required_level=StructureLevel.COORDS,
        domain="frame",
        default_graph_policy="coords",
        priority=100,
    )
    def _molden_frame() -> WriterCodec:
        return _WavefunctionWriter("molden")

    @registry.writer_factory(
        format_id="wfn",
        required_level=StructureLevel.COORDS,
        domain="file",
        default_graph_policy="coords",
        priority=100,
    )
    def _wfn_file() -> WriterCodec:
        return _WavefunctionWriter("wfn")

    @registry.writer_factory(
        format_id="wfn",
        required_level=StructureLevel.COORDS,
        domain="frame",
        default_graph_policy="coords",
        priority=100,
    )
    def _wfn_frame() -> WriterCodec:
        return _WavefunctionWriter("wfn")


__all__ = ["WavefunctionFileDisk", "WavefunctionFileMemory"]
