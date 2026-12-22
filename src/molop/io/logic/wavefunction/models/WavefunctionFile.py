"""Wavefunction interchange files."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

from molop.io.base_models.ChemFile import BaseCalcFile
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.codec_types import StructureLevel, WriterCodec
from molop.io.frame_selection import FrameSelector, normalize_frame_selector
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
        frames = getattr(value, "frames", None)
        if frames is None:
            return render_wavefunction(value, self.format_id, occupied_only)
        ids = normalize_frame_selector(frame, len(frames), validate_range=True)
        if embed_in_one_file:
            if len(ids) != 1:
                raise ValueError("Select one wavefunction or set embed_in_one_file=False")
            return render_wavefunction(frames[ids[0]], self.format_id, occupied_only)
        return [render_wavefunction(frames[i], self.format_id, occupied_only) for i in ids]


def register(registry: Registry) -> None:
    """Expose wavefunction output without reconstructing a molecular graph."""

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
