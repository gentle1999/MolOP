"""Decode a wavefunction artifact or a Molden geometry snapshot."""

from abc import abstractmethod
from collections.abc import Mapping
from typing import Any, cast

from molop.io.base_models.FrameParser import BaseFrameParser, FrameParseContext, _HasParseMethod
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.logic.coords.frame_parsers._coords_extractors import extract_xyz_frame_payload
from molop.io.logic.wavefunction.frame_models.WavefunctionFileFrame import (
    CubeFileFrameDisk,
    CubeFileFrameMemory,
    MoldenFileFrameDisk,
    MoldenFileFrameMemory,
    WavefunctionFileFrameDisk,
    WavefunctionFileFrameMemory,
    WFNFileFrameDisk,
    WFNFileFrameMemory,
)
from molop.io.logic.wavefunction.parsers._common import export_flags, export_state
from molop.io.logic.wavefunction.parsers._cube import extract_cube
from molop.io.logic.wavefunction.parsers._molden import extract_molden
from molop.io.logic.wavefunction.parsers._molden_constants import MOLDEN_GEOMETRY_TITLE
from molop.io.logic.wavefunction.parsers._orca_json import extract_orca_json
from molop.io.logic.wavefunction.parsers._wfn import extract_wfn


class WavefunctionFileFrameParserMixin:
    @abstractmethod
    def _parse_block_to_result(self, block: str, context: FrameParseContext) -> ModelParseResult:
        """Decode a frame using the extractor selected by the artifact reader."""

    def _parse_frame(self, block: str, *, context: FrameParseContext) -> Mapping[str, Any]:
        fields = self._parse_block_to_result(block, context).model_data()
        if cast(_HasParseMethod, self).capture_source_evidence:
            source = context.additional_data["source_format"]
            fields.update(
                coordinate_source="observed",
                coordinate_provenance=f"{source} coordinates in source atom order",
            )
        return fields


class _CubeFrame(WavefunctionFileFrameParserMixin):
    def _parse_block_to_result(self, block: str, context: FrameParseContext) -> ModelParseResult:
        parser = cast(_HasParseMethod, self)
        return ModelParseResult(extract_cube(block, structure_only=parser.only_extract_structure))


class _WFNFrame(WavefunctionFileFrameParserMixin):
    def _parse_block_to_result(self, block: str, context: FrameParseContext) -> ModelParseResult:
        parser = cast(_HasParseMethod, self)
        return ModelParseResult(
            extract_wfn(
                block,
                structure_only=parser.only_extract_structure,
                evidence=parser.capture_source_evidence,
            )
        )


class _ORCAJSONFrame(WavefunctionFileFrameParserMixin):
    def _parse_block_to_result(self, block: str, context: FrameParseContext) -> ModelParseResult:
        parser = cast(_HasParseMethod, self)
        return ModelParseResult(
            extract_orca_json(
                (context.source_records or {})["molecule"],
                structure_only=parser.only_extract_structure,
            )
        )


class _MoldenFrame(WavefunctionFileFrameParserMixin):
    def _parse_block_to_result(self, block: str, context: FrameParseContext) -> ModelParseResult:
        parser = cast(_HasParseMethod, self)
        if block.lstrip().removeprefix("+")[:1].isdecimal():
            fields = extract_xyz_frame_payload(block)
            # An XYZ state prefix needs both values. A MolOP trajectory
            # with just one known value uses the single-frame title flags.
            fields.update(export_state(export_flags(fields["comment"], MOLDEN_GEOMETRY_TITLE)))
        else:
            fields = extract_molden(block, structure_only=parser.only_extract_structure)
        return ModelParseResult(fields)


class WavefunctionFileFrameParserMemory(
    WavefunctionFileFrameParserMixin, BaseFrameParser[WavefunctionFileFrameMemory]
):
    _file_frame_class_ = WavefunctionFileFrameMemory


class WavefunctionFileFrameParserDisk(
    WavefunctionFileFrameParserMixin, BaseFrameParser[WavefunctionFileFrameDisk]
):
    _file_frame_class_ = WavefunctionFileFrameDisk


class CubeFileFrameParserDisk(_CubeFrame, WavefunctionFileFrameParserDisk):
    _file_frame_class_ = CubeFileFrameDisk


class CubeFileFrameParserMemory(_CubeFrame, WavefunctionFileFrameParserMemory):
    _file_frame_class_ = CubeFileFrameMemory


class WFNFileFrameParserDisk(_WFNFrame, WavefunctionFileFrameParserDisk):
    _file_frame_class_ = WFNFileFrameDisk


class WFNFileFrameParserMemory(_WFNFrame, WavefunctionFileFrameParserMemory):
    _file_frame_class_ = WFNFileFrameMemory


class ORCAJSONFileFrameParserDisk(_ORCAJSONFrame, WavefunctionFileFrameParserDisk): ...


class ORCAJSONFileFrameParserMemory(_ORCAJSONFrame, WavefunctionFileFrameParserMemory): ...


class MoldenFileFrameParserDisk(_MoldenFrame, WavefunctionFileFrameParserDisk):
    _file_frame_class_ = MoldenFileFrameDisk


class MoldenFileFrameParserMemory(_MoldenFrame, WavefunctionFileFrameParserMemory):
    _file_frame_class_ = MoldenFileFrameMemory


__all__ = [
    "CubeFileFrameParserDisk",
    "CubeFileFrameParserMemory",
    "MoldenFileFrameParserDisk",
    "MoldenFileFrameParserMemory",
    "ORCAJSONFileFrameParserDisk",
    "ORCAJSONFileFrameParserMemory",
    "WFNFileFrameParserDisk",
    "WFNFileFrameParserMemory",
    "WavefunctionFileFrameParserDisk",
    "WavefunctionFileFrameParserMemory",
]
