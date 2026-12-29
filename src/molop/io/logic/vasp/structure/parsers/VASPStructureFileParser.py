"""Locate POSCAR structures and fixed-cell or variable-cell XDATCAR trajectories."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import TYPE_CHECKING, Any, ClassVar

from molop.io.base_models.DataClasses import CommentContainer
from molop.io.base_models.FileParser import BaseFileParserDisk, BaseFileParserMemory
from molop.io.base_models.ParseContainers import TextParseContext
from molop.io.base_models.source import LocatedSourceSegment, LocatedTextBlock
from molop.io.codec_exceptions import FormatMismatchError
from molop.io.codecs._shared.reader_helpers import register_parser_reader
from molop.io.logic.vasp.structure._header import CONFIGURATION, read_header
from molop.io.logic.vasp.structure.frame_models.VASPStructureFileFrame import (
    VASPStructureFileFrameDisk,
    VASPStructureFileFrameMemory,
)
from molop.io.logic.vasp.structure.frame_parsers.VASPStructureFileFrameParser import (
    POSCARFileFrameParserDisk,
    POSCARFileFrameParserMemory,
    VASPStructureFileFrameParserDisk,
    VASPStructureFileFrameParserMemory,
    XDATCARFileFrameParserDisk,
    XDATCARFileFrameParserMemory,
)
from molop.io.logic.vasp.structure.models.VASPStructureFile import (
    POSCARFileDisk,
    POSCARFileMemory,
    VASPStructureFileDisk,
    VASPStructureFileMemory,
    XDATCARFileDisk,
    XDATCARFileMemory,
)


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


def _trajectory_segments(source: str) -> list[LocatedSourceSegment]:
    """Each repeated header starts a segment with its own cell and species."""
    segments = []
    text = TextParseContext(source)
    blank_title: int | None = None
    while text.cursor < len(source):
        start = frame_start = text.cursor
        try:
            header = read_header(text)
        except FormatMismatchError:
            if blank_title is None:
                raise
            # The last separator may itself be an empty title. Check the
            # two layouts instead of guessing from the title's first byte.
            start = frame_start = text.cursor = blank_title
            header = read_header(text)
        if not CONFIGURATION.match(header.mode):
            raise FormatMismatchError("Expected XDATCAR configuration number")
        frames = []
        while True:
            for _ in range(sum(header.counts)):
                row = text.readline().strip()
                if not row or row[0].isalpha():
                    raise FormatMismatchError("Incomplete XDATCAR configuration")
            frames.append(LocatedTextBlock(frame_start, text.cursor))
            # A fixed-cell step starts at its configuration marker. Keep
            # the header with the first step when the lattice changes.
            end = text.cursor
            blank_title = None
            while text.cursor < len(source):
                frame_start = text.cursor
                line = text.readline()
                if line.strip():
                    break
                blank_title = frame_start
            else:
                break
            if not CONFIGURATION.match(line):
                text.cursor = frame_start
                break
        segments.append(
            LocatedSourceSegment(segment=LocatedTextBlock(start, end), frames=tuple(frames))
        )
    return segments


class VASPStructureFileParserMixin:
    format_id: ClassVar[str]

    @classmethod
    def _quick_check_file_format(cls, file_content: str) -> None:
        header = read_header(TextParseContext(file_content))
        if cls.format_id == "xdatcar":
            if not CONFIGURATION.match(header.mode):
                raise FormatMismatchError("Expected an XDATCAR configuration marker")
        elif "configuration" in header.mode.lower():
            raise FormatMismatchError("Expected POSCAR coordinate mode instead of XDATCAR")

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        if self.format_id == "xdatcar":
            return _trajectory_segments(file_content)
        block = LocatedTextBlock(0, len(file_content))
        return (LocatedSourceSegment(segment=block, frames=(block,)),)

    def _parse_segment_metadata(
        self, segment_content: str, *, artifact_metadata: Mapping[str, Any]
    ) -> dict[str, Any]:
        header = read_header(TextParseContext(segment_content))
        comments = CommentContainer()
        if header.title:
            comments.add(header.title, kind="title", source_format=self.format_id, source_line=0)
        return {"comments": comments, "_source_records": {"header": header}}


class _StructureMemory(
    VASPStructureFileParserMixin,
    BaseFileParserMemory[
        VASPStructureFileMemory, VASPStructureFileFrameMemory, VASPStructureFileFrameParserMemory
    ],
):
    _chem_file = VASPStructureFileMemory
    _frame_parser = VASPStructureFileFrameParserMemory


class _StructureDisk(
    VASPStructureFileParserMixin,
    BaseFileParserDisk[
        VASPStructureFileDisk,
        VASPStructureFileFrameDisk,
        VASPStructureFileFrameParserDisk,
    ],
):
    _chem_file = VASPStructureFileDisk
    _frame_parser = VASPStructureFileFrameParserDisk


class POSCARFileParserMemory(_StructureMemory):
    _chem_file = POSCARFileMemory
    _frame_parser = POSCARFileFrameParserMemory
    format_id = "poscar"


class POSCARFileParserDisk(_StructureDisk):
    _chem_file = POSCARFileDisk
    _frame_parser = POSCARFileFrameParserDisk
    format_id = "poscar"
    allowed_formats = (".poscar", ".contcar", ".vasp")
    allowed_filenames = ("poscar", "contcar", "poscar.*", "contcar.*", "poscar-*", "contcar-*")


class XDATCARFileParserMemory(_StructureMemory):
    _release_frame_text_early: ClassVar[bool] = True
    _chem_file = XDATCARFileMemory
    _frame_parser = XDATCARFileFrameParserMemory
    format_id = "xdatcar"


class XDATCARFileParserDisk(_StructureDisk):
    _release_frame_text_early: ClassVar[bool] = True
    _chem_file = XDATCARFileDisk
    _frame_parser = XDATCARFileFrameParserDisk
    format_id = "xdatcar"
    allowed_formats = (".xdatcar",)
    allowed_filenames = ("xdatcar", "xdatcar.*", "xdatcar-*")


def register(registry: Registry) -> None:
    # A valid lattice, counts and coordinate mode are stronger evidence than
    # a program banner or an SCF energy in the free-form first line.
    register_parser_reader(registry, POSCARFileParserDisk, POSCARFileParserMemory, priority=160)
    register_parser_reader(registry, XDATCARFileParserDisk, XDATCARFileParserMemory, priority=160)
