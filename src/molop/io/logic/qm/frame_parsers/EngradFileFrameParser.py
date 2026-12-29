"""Parse a standalone engrad record without assigning a program."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any, cast

from molop.io.base_models.FrameParser import BaseFrameParser, FrameParseContext, _HasParseMethod
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.logic.qm.frame_models.EngradFileFrame import (
    EngradFileFrameDisk,
    EngradFileFrameMemory,
)
from molop.io.logic.qm.frame_parsers._engrad import extract_engrad


class EngradFileFrameParserMixin:
    def _parse_block_to_result(self, block: str) -> ModelParseResult:
        parser = cast(_HasParseMethod, self)
        fields = extract_engrad(
            block,
            structure_only=parser.only_extract_structure,
            evidence=parser.capture_source_evidence,
        )
        if parser.capture_source_evidence:
            fields.update(
                coordinate_source="observed",
                coordinate_provenance="engrad coordinates in source atom order",
            )
        return ModelParseResult(fields)

    def _parse_frame(self, block: str, *, context: FrameParseContext) -> Mapping[str, Any]:
        return self._parse_block_to_result(block).model_data()


class EngradFileFrameParserMemory(
    EngradFileFrameParserMixin, BaseFrameParser[EngradFileFrameMemory]
):
    _file_frame_class_ = EngradFileFrameMemory


class EngradFileFrameParserDisk(EngradFileFrameParserMixin, BaseFrameParser[EngradFileFrameDisk]):
    _file_frame_class_ = EngradFileFrameDisk
