"""Reader for the ORCA $orca_hessian_file format."""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, Any, ClassVar

from molop.io.base_models.FileParser import BaseFileParserDisk, BaseFileParserMemory
from molop.io.base_models.source import LocatedSourceSegment, LocatedTextBlock
from molop.io.codecs._shared.reader_helpers import register_parser_reader
from molop.io.logic.orca.hessian.frame_models.ORCAHessianFileFrame import (
    ORCAHessianFileFrameDisk,
    ORCAHessianFileFrameMemory,
)
from molop.io.logic.orca.hessian.frame_parsers._orca_hessian import check_orca_hessian
from molop.io.logic.orca.hessian.frame_parsers.ORCAHessianFileFrameParser import (
    ORCAHessianFileFrameParserDisk,
    ORCAHessianFileFrameParserMemory,
)
from molop.io.logic.orca.hessian.models.ORCAHessianFile import (
    ORCAHessianFileDisk,
    ORCAHessianFileMemory,
)


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class ORCAHessianFileParserMixin:
    format_id: ClassVar[str] = "orcahess"

    @classmethod
    def _quick_check_file_format(cls, file_content: str) -> None:
        check_orca_hessian(file_content)

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        block = LocatedTextBlock(0, len(file_content))
        return (LocatedSourceSegment(segment=block, frames=(block,)),)

    def _parse_artifact_metadata(self, file_content: str) -> dict[str, Any]:
        return {"qm_software": "ORCA"}


class ORCAHessianFileParserMemory(
    ORCAHessianFileParserMixin,
    BaseFileParserMemory[
        ORCAHessianFileMemory, ORCAHessianFileFrameMemory, ORCAHessianFileFrameParserMemory
    ],
):
    _chem_file = ORCAHessianFileMemory
    _frame_parser = ORCAHessianFileFrameParserMemory


class ORCAHessianFileParserDisk(
    ORCAHessianFileParserMixin,
    BaseFileParserDisk[
        ORCAHessianFileDisk, ORCAHessianFileFrameDisk, ORCAHessianFileFrameParserDisk
    ],
):
    allowed_formats = (".hess",)
    _chem_file = ORCAHessianFileDisk
    _frame_parser = ORCAHessianFileFrameParserDisk


def register(registry: Registry) -> None:
    register_parser_reader(registry, ORCAHessianFileParserDisk, ORCAHessianFileParserMemory)
