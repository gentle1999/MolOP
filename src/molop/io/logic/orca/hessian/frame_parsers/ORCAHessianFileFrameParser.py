"""Parse one formatted ORCA Hessian as an independent calculation frame."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any, cast

from molop.io.base_models.FrameParser import BaseFrameParser, FrameParseContext, _HasParseMethod
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.logic.orca.hessian.frame_models.ORCAHessianFileFrame import (
    ORCAHessianFileFrameDisk,
    ORCAHessianFileFrameMemory,
)
from molop.io.logic.orca.hessian.frame_parsers._orca_hessian import extract_orca_hessian


class ORCAHessianFileFrameParserMixin:
    def _parse_block_to_result(self, block: str) -> ModelParseResult:
        parser = cast(_HasParseMethod, self)
        fields = extract_orca_hessian(block, structure_only=parser.only_extract_structure)
        if parser.capture_source_evidence:
            fields.update(
                coordinate_source="observed",
                coordinate_provenance="ORCA Hessian $atoms in source atom order",
            )
        return ModelParseResult(fields)

    def _parse_frame(self, block: str, *, context: FrameParseContext) -> Mapping[str, Any]:
        return self._parse_block_to_result(block).model_data()


class ORCAHessianFileFrameParserMemory(
    ORCAHessianFileFrameParserMixin, BaseFrameParser[ORCAHessianFileFrameMemory]
):
    _file_frame_class_ = ORCAHessianFileFrameMemory


class ORCAHessianFileFrameParserDisk(
    ORCAHessianFileFrameParserMixin, BaseFrameParser[ORCAHessianFileFrameDisk]
):
    _file_frame_class_ = ORCAHessianFileFrameDisk
