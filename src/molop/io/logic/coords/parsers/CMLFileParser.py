"""Locate CML molecules and register the disk and memory parsers."""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path
from typing import TYPE_CHECKING, Any, ClassVar

from molop.io.base_models.FileParser import (
    BaseFileParserDisk,
    BaseFileParserMemory,
    _FileParseState,
)
from molop.io.base_models.source import (
    DecodedSource,
    LocatedSourceSegment,
    normalize_parser_line_endings,
)
from molop.io.codec_exceptions import FormatMismatchError
from molop.io.codec_types import ParseOptions, ReaderDetection
from molop.io.codecs._shared.reader_helpers import register_parser_reader
from molop.io.logic.coords._cml import CMLLayout, is_cml, locate_cml, plugin_text
from molop.io.logic.coords.frame_models.CMLFileFrame import CMLFileFrameDisk, CMLFileFrameMemory
from molop.io.logic.coords.frame_parsers.CMLFileFrameParser import (
    CMLFileFrameParserDisk,
    CMLFileFrameParserMemory,
)
from molop.io.logic.coords.models.CMLFile import CMLFileDisk, CMLFileMemory


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


def load_cml_source(path: Path, options: ParseOptions) -> DecodedSource | None:
    """Recognize a CML document when the fallback adapter is used directly."""
    if path.suffix.lower() not in {".xml", ".cml"}:
        return None
    source = DecodedSource.from_bytes(
        path.read_bytes(), options.source_encoding, errors=options.source_decode_errors
    )
    return source if is_cml(source.parser_text()) else None


def read_cml_document(path: Path, options: ParseOptions) -> tuple[DecodedSource, str] | None:
    """Compatibility helper for callers that need decoded XML and the original bytes."""
    source = load_cml_source(path, options)
    if source is None:
        return None
    text = normalize_parser_line_endings(source.parser_text())
    locate_cml(text)
    return source, plugin_text(text)


class CMLFileParserMixin:
    if TYPE_CHECKING:
        only_last_frame: bool

    format_id: ClassVar[str] = "cml"

    @classmethod
    def _quick_check_file_format(cls, file_content: str) -> None:
        if not is_cml(file_content):
            raise FormatMismatchError("Expected a CML or molecule root element")

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        return (locate_cml(file_content, capture=-1 if self.only_last_frame else 0),)

    def _default_frame_indices(self, frame_count: int) -> range:
        # Keep the historical first-molecule default. Last-frame selection takes precedence.
        return range(frame_count)[:1]

    def _parse_located_segment_metadata(
        self, state: _FileParseState[Any], layout: LocatedSourceSegment
    ) -> dict[str, Any]:
        assert isinstance(layout, CMLLayout)
        return {"_source_records": {"layout": layout}}


class CMLFileParserDisk(
    CMLFileParserMixin,
    BaseFileParserDisk[CMLFileDisk, CMLFileFrameDisk, CMLFileFrameParserDisk],
):
    allowed_formats = (".cml", ".xml")
    _frame_parser = CMLFileFrameParserDisk
    _chem_file = CMLFileDisk


class CMLFileParserMemory(
    CMLFileParserMixin,
    BaseFileParserMemory[CMLFileMemory, CMLFileFrameMemory, CMLFileFrameParserMemory],
):
    _frame_parser = CMLFileFrameParserMemory
    _chem_file = CMLFileMemory


def register(registry: Registry) -> None:
    register_parser_reader(
        registry,
        CMLFileParserDisk,
        CMLFileParserMemory,
        detection=ReaderDetection(confirm_header=is_cml),
    )
