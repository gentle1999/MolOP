"""Coordinate-level VASP structure and trajectory files."""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, Any, ClassVar

from molop.io.base_models.ChemFile import BaseCoordsFile
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_types import WriterPlan
from molop.io.codecs._export.records import (
    prepare_part,
    prepare_record,
    render_records,
    reusing_records,
)
from molop.io.codecs._shared.writer_helpers import LegacyFileFactory, PlannedFileMixin
from molop.io.logic.vasp.structure import renderer
from molop.io.logic.vasp.structure._diagnostics import discarded_vasp_fields
from molop.io.logic.vasp.structure.frame_models.VASPStructureFileFrame import (
    POSCARFileFrameDisk,
    POSCARFileFrameMemory,
    VASPStructureFileFrameDisk,
    VASPStructureFileFrameMemory,
    XDATCARFileFrameDisk,
    XDATCARFileFrameMemory,
)


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class VASPStructureFileMemory(MemoryStorageMixin, BaseCoordsFile[VASPStructureFileFrameMemory]): ...


class VASPStructureFileDisk(DiskStorageMixin, BaseCoordsFile[VASPStructureFileFrameDisk]): ...


class _StructureFileMixin(PlannedFileMixin):
    accepts_single_frame: ClassVar[bool] = True

    @classmethod
    def _plan_export(
        cls,
        frames: Sequence[Any],
        indices: Sequence[int],
        *,
        embed_in_one_file: bool,
        **options: Any,
    ) -> WriterPlan[str | list[str]]:
        """Assemble a single structure, a trajectory or separate documents."""
        if not indices:
            raise MissingExportData("No frames selected for VASP export", "frames")
        if not embed_in_one_file:

            def select(index: int) -> WriterPlan[str]:
                return WriterPlan(
                    cls._frame_type._prepare_document([(index, frames[index])], **options).render
                )

            documents = {i: prepare_record(i, select) for i in dict.fromkeys(indices)}

            def render() -> list[str]:
                return list(render_records(indices, documents))

            return WriterPlan(render)
        if not cls._frame_type._trajectory and len(indices) != 1:
            raise ValueError("Select one POSCAR frame or set embed_in_one_file=False")
        unique = dict.fromkeys(indices)
        if reusing_records() or len(unique) != len(indices):

            def prepare_image(
                index: int,
            ) -> tuple[Sequence[int], WriterPlan[tuple[str, tuple[str]]]]:
                doc = cls._frame_type._prepare_document([(index, frames[index])], **options)
                image = doc.images[0]

                def render_image() -> tuple[str, tuple[str]]:
                    return renderer._header(image, doc.groups), (
                        "\n".join(renderer._configuration(image)),
                    )

                return image.structure.atoms, WriterPlan(render_image)

            atoms = None
            images = {}
            for i in unique:
                numbers, work = prepare_part(i, prepare_image)
                if atoms is not None:
                    renderer._check_order(atoms, numbers)
                atoms = numbers
                images[i] = work
            return WriterPlan(lambda: renderer._join_images(render_records(indices, images)))
        return WriterPlan(
            cls._frame_type._prepare_document(((i, frames[i]) for i in indices), **options).render
        )


class POSCARFileMemory(_StructureFileMixin, VASPStructureFileMemory):
    _frame_type = POSCARFileFrameMemory


class POSCARFileDisk(_StructureFileMixin, VASPStructureFileDisk):
    _frame_type = POSCARFileFrameDisk


class XDATCARFileMemory(_StructureFileMixin, VASPStructureFileMemory):
    _frame_type = XDATCARFileFrameMemory


class XDATCARFileDisk(_StructureFileMixin, VASPStructureFileDisk):
    _frame_type = XDATCARFileFrameDisk


POSCARWriter = LegacyFileFactory("poscar", POSCARFileDisk, POSCARFileFrameDisk)
XDATCARWriter = LegacyFileFactory("xdatcar", XDATCARFileDisk, XDATCARFileFrameDisk)


def register(registry: Registry) -> None:
    from molop.io.codecs._shared.writer_helpers import register_writer

    registry.register_export_metadata(discarded_vasp_fields)
    register_writer(registry, "poscar", file_cls=POSCARFileDisk, frame_cls=POSCARFileFrameDisk)
    register_writer(registry, "xdatcar", file_cls=XDATCARFileDisk, frame_cls=XDATCARFileFrameDisk)
