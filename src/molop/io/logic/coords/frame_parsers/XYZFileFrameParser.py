"""
Author: TMJ
Date: 2025-10-09 15:33:21
LastEditors: TMJ
LastEditTime: 2026-02-05 19:55:18
Description: 请填写简介
"""

from collections.abc import Mapping
from typing import Any

from molop.io.base_models.FrameParser import BaseFrameParser, FrameParseContext
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.logic.coords.frame_models.XYZFileFrame import (
    ExtendedXYZFileFrameDisk,
    ExtendedXYZFileFrameMemory,
    XYZFileFrameDisk,
    XYZFileFrameMemory,
)
from molop.io.logic.coords.frame_parsers._coords_extractors import extract_xyz_frame_payload


class XYZFileFrameParserMixin:
    def _parse_block_to_result(self, block: str) -> ModelParseResult:
        return ModelParseResult(extract_xyz_frame_payload(block, periodic=True))

    def _parse_frame(self, block: str, *, context: FrameParseContext) -> Mapping[str, Any]:
        _ = context
        return self._parse_block_to_result(block).model_data()


class XYZFileFrameParserMemory(XYZFileFrameParserMixin, BaseFrameParser[XYZFileFrameMemory]):
    _file_frame_class_ = XYZFileFrameMemory

    def _frame_model_for(self, fields: Mapping[str, Any]) -> type[XYZFileFrameMemory]:
        return ExtendedXYZFileFrameMemory if "pbc" in fields else XYZFileFrameMemory


class XYZFileFrameParserDisk(XYZFileFrameParserMixin, BaseFrameParser[XYZFileFrameDisk]):
    _file_frame_class_ = XYZFileFrameDisk

    def _frame_model_for(self, fields: Mapping[str, Any]) -> type[XYZFileFrameDisk]:
        return ExtendedXYZFileFrameDisk if "pbc" in fields else XYZFileFrameDisk
