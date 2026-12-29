"""File selection, trajectory assembly and registration for wavefunction models."""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, Any

from molop.io.base_models.ChemFile import BaseCalcFile
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.codec_types import WriterPlan
from molop.io.codecs._shared.writer_helpers import SingleRecordFileMixin, prepare_selected_records
from molop.io.logic.wavefunction import _molden_renderer
from molop.io.logic.wavefunction.frame_models.WavefunctionFileFrame import (
    CubeFileFrameDisk,
    CubeFileFrameMemory,
    MoldenFileFrameDisk,
    MoldenFileFrameMemory,
    WavefunctionFileFrameDisk,
    WavefunctionFileFrameMemory,
    WFNFileFrameDisk,
    WFNFileFrameMemory,
)


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class WavefunctionFileMemory(MemoryStorageMixin, BaseCalcFile[WavefunctionFileFrameMemory]): ...


class WavefunctionFileDisk(DiskStorageMixin, BaseCalcFile[WavefunctionFileFrameDisk]): ...


class CubeFileDisk(SingleRecordFileMixin, WavefunctionFileDisk):
    _frame_type = CubeFileFrameDisk


class CubeFileMemory(SingleRecordFileMixin, WavefunctionFileMemory):
    _frame_type = CubeFileFrameMemory


class WFNFileDisk(SingleRecordFileMixin, WavefunctionFileDisk):
    _frame_type = WFNFileFrameDisk


class WFNFileMemory(SingleRecordFileMixin, WavefunctionFileMemory):
    _frame_type = WFNFileFrameMemory


class MoldenFileMixin(SingleRecordFileMixin):
    @classmethod
    def _plan_export(
        cls,
        frames: Sequence[Any],
        indices: Sequence[int],
        *,
        embed_in_one_file: bool,
        **options: Any,
    ) -> WriterPlan[str | list[str]]:
        prepare = cls._frame_type._prepare_record(**options)
        if options.get("structure_only") and embed_in_one_file and len(indices) > 1:
            return _molden_renderer.prepare_molden_trajectory(frames, indices=indices)
        return prepare_selected_records(
            frames, indices, embed_in_one_file, prepare, cls._frame_type.single_record_name
        )


class MoldenFileDisk(MoldenFileMixin, WavefunctionFileDisk):
    _frame_type = MoldenFileFrameDisk


class MoldenFileMemory(MoldenFileMixin, WavefunctionFileMemory):
    _frame_type = MoldenFileFrameMemory


def register(registry: Registry) -> None:
    from molop.io.codecs._shared.writer_helpers import register_writer

    register_writer(registry, "cube", file_cls=CubeFileDisk, frame_cls=CubeFileFrameDisk)
    register_writer(registry, "molden", file_cls=MoldenFileDisk, frame_cls=MoldenFileFrameDisk)
    register_writer(registry, "wfn", file_cls=WFNFileDisk, frame_cls=WFNFileFrameDisk)


__all__ = [
    "CubeFileDisk",
    "CubeFileMemory",
    "MoldenFileDisk",
    "MoldenFileMemory",
    "WavefunctionFileDisk",
    "WavefunctionFileMemory",
    "WFNFileDisk",
    "WFNFileMemory",
]
