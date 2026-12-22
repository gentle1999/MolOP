"""Decode a wavefunction artifact or a Molden geometry snapshot."""

from collections.abc import Mapping
from typing import Any, cast

from molop.io.base_models.FrameParser import BaseFrameParser, FrameParseContext, _HasParseMethod
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.logic.coords.frame_parsers._coords_extractors import extract_xyz_frame_payload
from molop.io.logic.wavefunction.frame_models.WavefunctionFileFrame import (
    WavefunctionFileFrameDisk,
    WavefunctionFileFrameMemory,
)
from molop.io.logic.wavefunction.parsers._cube import extract_cube
from molop.io.logic.wavefunction.parsers._molden import extract_molden
from molop.io.logic.wavefunction.parsers._orca_json import extract_orca_json
from molop.io.logic.wavefunction.parsers._wfn import extract_wfn


class WavefunctionFileFrameParserMixin:
    def _parse_block_to_result(self, block: str, context: FrameParseContext) -> ModelParseResult:
        parser = cast(_HasParseMethod, self)
        source = context.additional_data["source_format"]
        if source == "cube":
            fields = extract_cube(block, structure_only=parser.only_extract_structure)
        elif source == "wfn":
            fields = extract_wfn(
                block,
                structure_only=parser.only_extract_structure,
                evidence=parser.capture_source_evidence,
            )
        elif source == "orcajson":
            fields = extract_orca_json(
                (context.source_records or {})["molecule"],
                structure_only=parser.only_extract_structure,
            )
        elif block.lstrip()[:1].isdecimal():
            fields = extract_xyz_frame_payload(block)
        else:
            fields = extract_molden(block, structure_only=parser.only_extract_structure)
        if parser.capture_source_evidence:
            fields.update(
                coordinate_source="observed",
                coordinate_provenance=f"{source} coordinates in source atom order",
            )
        return ModelParseResult(fields)

    def _parse_frame(self, block: str, *, context: FrameParseContext) -> Mapping[str, Any]:
        return self._parse_block_to_result(block, context).model_data()


class WavefunctionFileFrameParserMemory(
    WavefunctionFileFrameParserMixin, BaseFrameParser[WavefunctionFileFrameMemory]
):
    _file_frame_class_ = WavefunctionFileFrameMemory


class WavefunctionFileFrameParserDisk(
    WavefunctionFileFrameParserMixin, BaseFrameParser[WavefunctionFileFrameDisk]
):
    _file_frame_class_ = WavefunctionFileFrameDisk


__all__ = ["WavefunctionFileFrameParserDisk", "WavefunctionFileFrameParserMemory"]
