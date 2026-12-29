"""Combine selected CML records in one XML document with distinct atom and bond IDs."""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, Any, ClassVar

from molop.io.base_models.ChemFile import BaseCoordsFile
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.codec_types import StructureLevel, WriterPlan
from molop.io.codecs._export.records import prepare_part, render_records
from molop.io.codecs._shared.writer_helpers import (
    FileRendererWriter,
    FrameRendererWriter,
    PlannedFileMixin,
)
from molop.io.logic.coords._diagnostics import CMLLosses, warn_cml_losses
from molop.io.logic.coords._requirements import graph_engine
from molop.io.logic.coords.frame_models._coords_renderers import combine_cml_frames
from molop.io.logic.coords.frame_models.CMLFileFrame import (
    CMLFileFrameDisk,
    CMLFileFrameMemory,
    CMLFileFrameMixin,
)


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class CMLFileMixin(PlannedFileMixin):
    _frame_type: ClassVar[type[CMLFileFrameMixin]]

    @classmethod
    def _plan_export(
        cls,
        frames: Sequence[Any],
        indices: Sequence[int],
        *,
        embed_in_one_file: bool,
        **options: Any,
    ) -> WriterPlan[str | list[str]]:
        engine = graph_engine(options.get("engine", "rdkit"))

        def prepare_one(index: int) -> tuple[CMLLosses | None, WriterPlan[tuple[str, CMLLosses]]]:
            return cls._frame_type._plan_record(frames[index], engine)

        records = {i: prepare_part(i, prepare_one) for i in dict.fromkeys(indices)}
        plans = {i: work for i, (_, work) in records.items()}
        # Report one combined warning when every graph is available.
        assessed = all(losses is not None for losses, _ in records.values())
        if assessed:
            warn_cml_losses(losses for losses, _ in records.values())

        def render() -> str | list[str]:
            rendered = list(render_records(indices, plans))
            if not assessed:
                warn_cml_losses(losses for _, losses in rendered)
            blocks = [text for text, _ in rendered]
            return combine_cml_frames(blocks, engine) if embed_in_one_file else blocks

        return WriterPlan(
            render,
            graph_frames=tuple(item for plan in plans.values() for item in plan.graph_frames),
            before_graph=tuple(check for plan in plans.values() for check in plan.before_graph),
            in_process=any(plan.in_process for plan in plans.values()),
        )


class CMLFileMemory(MemoryStorageMixin, CMLFileMixin, BaseCoordsFile[CMLFileFrameMemory]):
    _frame_type = CMLFileFrameMemory


class CMLFileDisk(DiskStorageMixin, CMLFileMixin, BaseCoordsFile[CMLFileFrameDisk]):
    _frame_type = CMLFileFrameDisk


class _LegacyFrame(CMLFileFrameDisk):
    # Only the historical write() accepted backend-specific proxy objects.
    _allow_backend_proxies = True


class _LegacyFile(CMLFileDisk):
    _frame_type = _LegacyFrame


def CMLWriter(
    format_id: str = "cml",
    required_level: StructureLevel = StructureLevel.GRAPH,
    priority: int = 100,
) -> FileRendererWriter:
    return FileRendererWriter(format_id, required_level, _LegacyFile, _LegacyFrame, priority)


def CMLFrameWriter(
    format_id: str = "cml",
    required_level: StructureLevel = StructureLevel.GRAPH,
    priority: int = 100,
) -> FrameRendererWriter:
    return FrameRendererWriter(format_id, required_level, _LegacyFrame, priority)


def register(registry: Registry) -> None:
    from molop.io.codecs._shared.writer_helpers import register_writer

    register_writer(
        registry,
        "cml",
        file_cls=CMLFileDisk,
        frame_cls=CMLFileFrameDisk,
        required_level=StructureLevel.GRAPH,
        default_graph_policy="prefer",
    )
