"""Standalone text companions written by xtb and gxtb."""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path
from typing import TYPE_CHECKING, Any, ClassVar

from molop.io.base_models.source import LocatedSourceSegment, LocatedTextBlock
from molop.io.codec_types import ReaderDetection
from molop.io.codecs._shared.reader_helpers import register_parser_reader
from molop.io.logic.coords.parsers._coords_file_extractors import locate_xyz_frames
from molop.io.logic.xtb.output.parsers._xtb_auxiliary import (
    AUXILIARY_NAMES,
    NAMED_TABLES,
    auxiliary_kind,
)
from molop.io.logic.xtb.output.parsers._xtb_derivatives import xyz_version
from molop.io.logic.xtb.output.parsers.XTBOutputFileParser import (
    XTBMetadataParsePhase,
    XTBOutputFileParserDisk,
    XTBOutputFileParserMemory,
    XTBOutputFileParserMixin,
)


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class XTBAuxiliaryFileParserMixin(XTBOutputFileParserMixin):
    format_id: ClassVar[str] = "xtbaux"
    _initial_metadata_phase = XTBMetadataParsePhase.AUXILIARY
    _assess_segment_calculation_status = False

    @staticmethod
    def confirms_header(prefix: str) -> bool:
        # Once tagged, a malformed result line must not become a plain XYZ comment.
        return xyz_version(prefix[:1024]) is not None

    @classmethod
    def _quick_check_file_format(cls, file_content: str) -> None:
        auxiliary_kind(file_content)

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        block = LocatedTextBlock(0, len(file_content))
        frames = locate_xyz_frames(file_content) if xyz_version(file_content) else (block,)
        return (LocatedSourceSegment(segment=block, frames=frames),)

    def _source_frame_role(self, frame: Any, *, frame_index: int, frame_count: int) -> str:
        return "optimization_step" if frame.auxiliary_kind == "xyz" else "auxiliary"


class XTBAuxiliaryFileParserMemory(XTBAuxiliaryFileParserMixin, XTBOutputFileParserMemory): ...


class XTBAuxiliaryFileParserDisk(XTBAuxiliaryFileParserMixin, XTBOutputFileParserDisk):
    allowed_filenames = (*AUXILIARY_NAMES, "xtbopt.xyz", "xtbopt.log", "xtbhess.xyz")
    allowed_formats = (
        *(f".{name}" for name in AUXILIARY_NAMES),
        ".hess",
        ".xtbopt.xyz",
        ".xtbhess.xyz",
        ".xtbopt.log",
        ".json",
    )

    @classmethod
    def _quick_check_file_format(cls, file_content: str) -> None:
        # The auxiliary metadata phase has the filename
        # needed to identify unlabeled numeric tables.
        if file_content.lstrip()[:1] in tuple("+-0123456789."):
            return
        super()._quick_check_file_format(file_content)

    @classmethod
    def probe_file_format(cls, file_path: str | Path) -> bool:
        path = Path(file_path)
        if path.name.lower().rsplit(".", 1)[-1] in NAMED_TABLES:
            return True
        if path.suffix.lower() == ".json":
            # Native JSON places this key in the footer. A reserialized
            # object can put it anywhere, even across two probe windows.
            key = b'"xtb version"'
            with path.open("rb") as stream:
                prefix = stream.read(cls.probe_bytes)
                if not prefix.removeprefix(b"\xef\xbb\xbf").lstrip().startswith(b"{"):
                    return False
                if key in prefix.lower():
                    return True
                if len(prefix) < cls.probe_bytes:
                    return False
                stream.seek(-cls.probe_bytes, 2)
                if key in stream.read().lower():
                    return True
                stream.seek(cls.probe_bytes)
                while chunk := stream.read(cls.probe_bytes):
                    prefix = prefix[1 - len(key) :] + chunk
                    if key in prefix.lower():
                        return True
                return False
        if path.suffix.lower() in {".log", ".xyz", ".hess"}:
            with path.open(encoding="utf-8-sig", errors="ignore") as stream:
                text_prefix = stream.read(1024)
            if path.suffix.lower() == ".hess":
                # Only named tables may start with bare numbers. A matrix
                # without a header is ambiguous with a damaged ORCA file.
                return text_prefix.lstrip().partition("\n")[0].strip().lower() == "$hessian"
            return cls.confirms_header(text_prefix)
        return super().probe_file_format(path)


def register(registry: Registry) -> None:
    register_parser_reader(
        registry,
        XTBAuxiliaryFileParserDisk,
        XTBAuxiliaryFileParserMemory,
        priority=120,
        detection=ReaderDetection(confirm_header=XTBAuxiliaryFileParserMixin.confirms_header),
    )


__all__ = ["XTBAuxiliaryFileParserDisk", "XTBAuxiliaryFileParserMemory"]
