from __future__ import annotations

from typing import TYPE_CHECKING

from molop.io.base_models.ChemFile import BaseQMInputFile
from molop.io.base_models.Mixins import (
    DiskStorageMixin,
    FileMixin,
    MemoryStorageMixin,
)
from molop.io.logic.qchem.input.frame_models.QChemInpFileFrame import (
    QChemInpFileFrameDisk,
    QChemInpFileFrameMemory,
)


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class QChemInpFileMixin(FileMixin):
    """Structured and renderable Q-Chem input file model."""

    file_frame_separator = "\n@@@\n\n"


class QChemInpFileMemory(
    MemoryStorageMixin, QChemInpFileMixin, BaseQMInputFile[QChemInpFileFrameMemory]
): ...


class QChemInpFileDisk(
    DiskStorageMixin, QChemInpFileMixin, BaseQMInputFile[QChemInpFileFrameDisk]
): ...


def register(registry: Registry) -> None:
    """Register Q-Chem input file and frame writer codecs."""

    from typing import cast

    from molop.io.codecs._shared.writer_helpers import (
        FileRendererWriter,
        FrameRendererWriter,
        StructureLevel,
        WriterCodec,
    )

    priority = 100

    @registry.writer_factory(
        format_id="qcheminp",
        required_level=StructureLevel.COORDS,
        domain="file",
        default_graph_policy="coords",
        priority=priority,
    )
    def _factory() -> WriterCodec:
        return cast(
            WriterCodec,
            FileRendererWriter(
                format_id="qcheminp",
                output_extension="in",
                required_level=StructureLevel.COORDS,
                file_cls=QChemInpFileDisk,
                frame_cls=QChemInpFileFrameDisk,
                priority=priority,
            ),
        )

    @registry.writer_factory(
        format_id="qcheminp",
        required_level=StructureLevel.COORDS,
        domain="frame",
        default_graph_policy="coords",
        priority=priority,
    )
    def _frame_factory() -> WriterCodec:
        return cast(
            WriterCodec,
            FrameRendererWriter(
                format_id="qcheminp",
                output_extension="in",
                required_level=StructureLevel.COORDS,
                frame_cls=QChemInpFileFrameDisk,
                priority=priority,
            ),
        )
