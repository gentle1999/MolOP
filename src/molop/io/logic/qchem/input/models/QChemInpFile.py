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
    from molop.io.codecs._shared.writer_helpers import register_writer

    register_writer(
        registry,
        "qcheminp",
        file_cls=QChemInpFileDisk,
        frame_cls=QChemInpFileFrameDisk,
        output_extension="in",
    )
