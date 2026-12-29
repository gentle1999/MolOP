"""Project one already selected plugin molecule, without reopening the file."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

from molop.io.base_models.FrameParser import BaseFrameParser, FrameParseContext
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.codec_exceptions import ParseError
from molop.io.logic.coords.frame_models.OpenBabelFileFrame import (
    OpenBabelFileFrameDisk,
    OpenBabelFileFrameMemory,
)
from molop.io.logic.coords.frame_parsers._coords_extractors import (
    extract_sdf_frame_payload,
    extract_smi_frame_payload,
)
from molop.io.logic.coords.frame_parsers._openbabel import (
    extract_inchi_frame,
    extract_mol2_frame,
    extract_openbabel_frame,
    extract_pdb_frame,
)
from molop.io.logic.coords.frame_parsers.CMLFileFrameParser import extract_cml_frame


class OpenBabelFileFrameParserMixin:
    def _parse_block_to_result(self, *, context: FrameParseContext) -> ModelParseResult:
        # Some plugins supply binary records with no textual representation.
        record = context.source_records
        if record is None:
            raise ParseError("The Open Babel frame parser requires a selected plugin record")
        if "mol" in record:
            return ModelParseResult(extract_sdf_frame_payload(record["mol"]))
        if "smiles" in record:
            return ModelParseResult(extract_smi_frame_payload(record["smiles"]))
        if "mol2" in record:
            return extract_mol2_frame(record["mol2"])
        if "pdb_atoms" in record:
            return extract_pdb_frame(record["pdb_atoms"], record["conect"])
        if record["format"] == "inchi":
            return extract_inchi_frame(record["molecule"])
        if record["format"] == "cml":
            return extract_cml_frame(record["layout"])
        return extract_openbabel_frame(record["molecule"], record.get("xyz"))

    def _parse_frame(self, block: str, *, context: FrameParseContext) -> Mapping[str, Any]:
        return self._parse_block_to_result(context=context).model_data()


class OpenBabelFileFrameParserDisk(
    OpenBabelFileFrameParserMixin, BaseFrameParser[OpenBabelFileFrameDisk]
):
    _file_frame_class_ = OpenBabelFileFrameDisk


class OpenBabelFileFrameParserMemory(
    OpenBabelFileFrameParserMixin, BaseFrameParser[OpenBabelFileFrameMemory]
):
    _file_frame_class_ = OpenBabelFileFrameMemory
