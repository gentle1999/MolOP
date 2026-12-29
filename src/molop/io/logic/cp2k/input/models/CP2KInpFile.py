"""Static CP2K input with one frame per explicit force evaluation."""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, Any, ClassVar

from molop.io.base_models.ChemFile import BaseQMInputFile
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_types import StructureLevel, WriterPlan
from molop.io.codecs._export.records import prepare_part, prepare_record, render_records
from molop.io.codecs._shared.writer_helpers import FileRendererWriter, PlannedFileMixin
from molop.io.logic.cp2k.common import CP2KFields
from molop.io.logic.cp2k.input import renderer
from molop.io.logic.cp2k.input._diagnostics import discarded_cp2k_fields
from molop.io.logic.cp2k.input.frame_models.CP2KInpFileFrame import (
    CP2KInpFields,
    CP2KInpFileFrameDisk,
    CP2KInpFileFrameMemory,
)


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry
    from molop.io.logic.cp2k.input.locators import Section


class CP2KInpFileMixin(PlannedFileMixin, CP2KFields):
    accepts_single_frame: ClassVar[bool] = True
    _frame_type: ClassVar[type[CP2KInpFields]] = CP2KInpFields

    @classmethod
    def _plan_export(
        cls,
        frames: Sequence[Any],
        indices: Sequence[int],
        *,
        embed_in_one_file: bool,
        **options: Any,
    ) -> WriterPlan[str | list[str]]:
        """Share GLOBAL and other common sections only for compatible jobs."""
        if not indices:
            raise MissingExportData("No CP2K force evaluations selected", "frames")
        if not embed_in_one_file:

            def project(index: int) -> WriterPlan[str]:
                return cls._frame_type._plan_export(frames[index], **options)

            jobs = {i: prepare_record(i, project) for i in dict.fromkeys(indices)}
            return WriterPlan(lambda: list(render_records(indices, jobs)))

        def evaluation(index: int) -> tuple[list[Section], WriterPlan[str]]:
            return cls._frame_type._prepare_evaluation(frames[index], **options)

        shared = None
        evaluations = {}
        for index in dict.fromkeys(indices):
            common, part = prepare_part(index, evaluation)
            if shared is not None and common != shared:
                raise ValueError(
                    "Selected CP2K frames disagree on shared sections. Use embed_in_one_file=False"
                )
            shared = common
            evaluations[index] = part

        assert shared is not None
        return renderer.prepare_document(
            shared, indices, evaluations, template=options.get("structure_only", False)
        )


class CP2KInpFileMemory(
    MemoryStorageMixin, CP2KInpFileMixin, BaseQMInputFile[CP2KInpFileFrameMemory]
):
    _frame_type = CP2KInpFileFrameMemory


class CP2KInpFileDisk(DiskStorageMixin, CP2KInpFileMixin, BaseQMInputFile[CP2KInpFileFrameDisk]):
    _frame_type = CP2KInpFileFrameDisk


CP2KInpFileMemory.model_rebuild()
CP2KInpFileDisk.model_rebuild()


def CP2KInputWriter(
    format_id: str = "cp2kinp",
    output_extension: str = "inp",
    required_level: StructureLevel = StructureLevel.COORDS,
    priority: int = 100,
) -> FileRendererWriter:
    """Preserve the old constructor while using the registered file and frame models."""
    return FileRendererWriter(
        format_id, required_level, CP2KInpFileDisk, CP2KInpFileFrameDisk, priority, output_extension
    )


def register(registry: Registry) -> None:
    from molop.io.codecs._shared.writer_helpers import register_writer

    registry.register_export_metadata(discarded_cp2k_fields)
    register_writer(
        registry,
        "cp2kinp",
        file_cls=CP2KInpFileDisk,
        frame_cls=CP2KInpFileFrameDisk,
        output_extension="inp",
    )
