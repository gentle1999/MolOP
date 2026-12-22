"""Standalone text companions written by xtb and gxtb."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import TYPE_CHECKING, Any, ClassVar, cast

from molop.io.base_models.source import LocatedSourceSegment, LocatedTextBlock
from molop.io.codecs._shared.reader_helpers import register_parser_reader
from molop.io.logic.coords.parsers._coords_file_extractors import locate_xyz_frames
from molop.io.logic.xtb.output.parsers._xtb_auxiliary import (
    AUXILIARY_NAMES,
    NAMED_TABLES,
    auxiliary_kind,
    auxiliary_metadata,
)
from molop.io.logic.xtb.output.parsers._xtb_derivatives import xyz_version
from molop.io.logic.xtb.output.parsers.XTBOutputFileParser import (
    XTBOutputFileParserDisk,
    XTBOutputFileParserMemory,
    XTBOutputFileParserMixin,
)


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class XTBAuxiliaryFileParserMixin(XTBOutputFileParserMixin):
    format_id: ClassVar[str] = "xtbaux"
    _assess_segment_calculation_status = False

    @classmethod
    def _quick_check_file_format(cls, file_content: str) -> None:
        auxiliary_kind(file_content)

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        block = LocatedTextBlock(0, len(file_content))
        frames = locate_xyz_frames(file_content) if xyz_version(file_content) else (block,)
        return (LocatedSourceSegment(segment=block, frames=frames),)

    def _parse_segment_metadata(
        self, segment_content: str, *, artifact_metadata: Mapping[str, Any]
    ) -> dict[str, Any]:
        kind = auxiliary_kind(segment_content, cast(Any, self)._file_path)
        return auxiliary_metadata(kind, segment_content)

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
        # The full disk check in _parse_segment_metadata has the filename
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
            # Native JSON identifies the program in its footer, which can
            # follow a large orbital or multipole table.
            with path.open("rb") as stream:
                prefix = stream.read(cls.probe_bytes)
                if not prefix.lstrip().startswith(b"{"):
                    return False
                if b'"xtb version"' in prefix:
                    return True
                if len(prefix) < cls.probe_bytes:
                    return False
                stream.seek(-cls.probe_bytes, 2)
                return b'"xtb version"' in stream.read()
        if path.suffix.lower() in {".log", ".xyz"}:
            with path.open(encoding="utf-8", errors="ignore") as stream:
                return xyz_version(stream.read(1024)) is not None
        return super().probe_file_format(path)


def register(registry: Registry) -> None:
    register_parser_reader(
        registry, XTBAuxiliaryFileParserDisk, XTBAuxiliaryFileParserMemory, priority=120
    )


__all__ = ["XTBAuxiliaryFileParserDisk", "XTBAuxiliaryFileParserMemory"]
