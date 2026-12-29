"""Read a molecule using the namespace and encoding of its enclosing CML document."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any
from xml.etree import ElementTree as ET

from molop.io.base_models.FrameParser import BaseFrameParser, FrameParseContext
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.base_models.source import normalize_parser_line_endings
from molop.io.codec_exceptions import ParseError
from molop.io.logic.coords._cml import GENERATED_DRAWING, CMLLayout, drawing_checksum, locate_cml
from molop.io.logic.coords.frame_models.CMLFileFrame import CMLFileFrameDisk, CMLFileFrameMemory
from molop.io.logic.coords.frame_parsers._cml_graph import cml_graph_fields
from molop.io.logic.coords.frame_parsers._cml_tables import one_molecule
from molop.io.logic.coords.frame_parsers._openbabel import (
    extract_openbabel_frame,
    plugin_molecules,
)


def extract_cml_frame(layout: CMLLayout) -> ModelParseResult:
    """Project one outer molecule and retain its explicitly supplied graph."""
    if layout.molecule is None:
        raise ParseError("Missing selected CML molecule")
    record = one_molecule(layout.molecule)
    generated = record.find(f"scalar[@title='{GENERATED_DRAWING}']")
    if generated is not None and generated.text:
        atoms = record.findall("atomArray/atom")
        if generated.text == drawing_checksum(atoms):
            for row in atoms:
                del row.attrib["x2"], row.attrib["y2"]
    # A plugin may enumerate the components of a salt as separate frames.
    # Select at the XML level first and pass only that record if necessary.
    payload = ET.tostring(record, encoding="unicode")
    text = f"<cml>{payload}</cml>"
    molecule = next(plugin_molecules("cml", text), None)
    if molecule is None:
        raise ParseError("Cannot read selected CML molecule")
    result = extract_openbabel_frame(molecule)
    cml_graph_fields(record, result.fields, mrv=payload if layout.marvin else None)
    return result


class CMLFileFrameParserMixin:
    def _parse_block_to_result(self, block: str, *, context: FrameParseContext) -> ModelParseResult:
        last = context.parse_options is not None and context.parse_options.only_last_frame
        records = context.source_records
        if records is None:
            # Direct frame parsing has no file locator to validate the XML envelope.
            document = normalize_parser_line_endings(block)
            layout = locate_cml(document, capture=-1 if last else 0)
        else:
            layout = records["layout"]
        return extract_cml_frame(layout)

    def _parse_frame(self, block: str, *, context: FrameParseContext) -> Mapping[str, Any]:
        return self._parse_block_to_result(block, context=context).model_data()


class CMLFileFrameParserDisk(CMLFileFrameParserMixin, BaseFrameParser[CMLFileFrameDisk]):
    _file_frame_class_ = CMLFileFrameDisk


class CMLFileFrameParserMemory(CMLFileFrameParserMixin, BaseFrameParser[CMLFileFrameMemory]):
    _file_frame_class_ = CMLFileFrameMemory
