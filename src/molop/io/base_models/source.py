"""Format-independent source decoding and location values."""

from __future__ import annotations

import codecs
import json
import re
import sys
from array import array
from bisect import bisect_right
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from enum import Enum
from hashlib import sha256
from typing import Any, ClassVar, Literal, TypeAlias

from pydantic import BaseModel, ConfigDict, Field, model_validator
from typing_extensions import Self


def normalize_parser_line_endings(text: str) -> str:
    """Return a platform-independent text view for scientific parsing."""

    if "\r" not in text:
        return text
    return text.replace("\r\n", "\n").replace("\r", "\n")


def normalize_locator_line_endings(text: str) -> str:
    """Recognize bare CR lines while keeping every character offset unchanged."""
    if "\r" not in text:
        return text
    return re.sub(r"\r(?!\n)", "\n", text)


class _ArtifactSource(BaseModel):
    """Identity and merge decisions for an artifact in a calculation."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    kind: str = Field(min_length=1)
    size_bytes: int = Field(ge=0)
    sha256: str | None = Field(
        default=None, pattern=r"^[0-9a-f]{64}$", exclude_if=lambda value: value is None
    )
    provided_fields: tuple[str, ...] = Field(default=(), exclude_if=lambda value: not value)
    merged_fields: tuple[str, ...] = Field(default=(), exclude_if=lambda value: not value)
    checked_fields: tuple[str, ...] = Field(default=(), exclude_if=lambda value: not value)


class PrimarySource(_ArtifactSource):
    """The parsed input can be an in-memory source without a path."""

    role: ClassVar[Literal["primary"]] = "primary"
    path: str | None = None


class SidecarSource(_ArtifactSource):
    """Identity of a companion file used to supplement a calculation frame."""

    role: ClassVar[Literal["sidecar"]] = "sidecar"
    path: str = Field(min_length=1)


CalculationSource: TypeAlias = PrimarySource | SidecarSource


class SourceSpan(BaseModel):
    """Half-open byte, character, and line offsets in one decoded source."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    start_byte: int = Field(ge=0)
    end_byte: int = Field(ge=0)
    start_char: int = Field(ge=0)
    end_char: int = Field(ge=0)
    start_line: int = Field(ge=1)
    end_line: int = Field(ge=1)

    @model_validator(mode="after")
    def validate_half_open_ranges(self) -> Self:
        if self.end_byte <= self.start_byte:
            raise ValueError("end_byte must be greater than start_byte")
        if self.end_char <= self.start_char:
            raise ValueError("end_char must be greater than start_char")
        if self.end_line <= self.start_line:
            raise ValueError("end_line must be greater than start_line")
        return self


class ParsePresence(str, Enum):
    """Why an optional parsed value is present or missing."""

    NOT_REQUESTED = "not_requested"
    ABSENT_IN_SOURCE = "absent_in_source"
    PARSED = "parsed"
    PARSE_FAILED = "parse_failed"
    UNSUPPORTED = "unsupported"


class ParseCompleteness(str, Enum):
    """Whether the requested scientific parsing work was fully assessed."""

    NOT_ASSESSED = "not_assessed"
    COMPLETE = "complete"
    PARTIAL = "partial"


class ParseDiagnostic(BaseModel):
    """Stable structured diagnostic emitted by the normal parser lifecycle."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    code: str = Field(min_length=1)
    severity: Literal["info", "warning", "error"]
    scope: str = Field(min_length=1)
    message: str = Field(min_length=1)
    segment_index: int | None = Field(default=None, ge=0)
    segment_frame_index: int | None = Field(default=None, ge=0)
    field: str | None = Field(default=None, min_length=1)


def canonical_json_sha256(value: Mapping[str, Any]) -> str:
    """Hash a JSON mapping with the calculation-export canonical encoding."""

    canonical_json = json.dumps(
        value,
        sort_keys=True,
        separators=(",", ":"),
        allow_nan=False,
    )
    return sha256(canonical_json.encode("utf-8")).hexdigest()


class ParserProvenance(BaseModel):
    """Version and effective-configuration snapshot for one file parse."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    parser_id: str = Field(min_length=1)
    parser_version: str = Field(min_length=1)
    molop_version: str = Field(min_length=1)
    molgr_version: str = Field(min_length=1)
    rdkit_version: str = Field(min_length=1)
    effective_config: dict[str, Any]
    effective_config_sha256: str = Field(pattern=r"^[0-9a-f]{64}$")

    @model_validator(mode="after")
    def validate_effective_config_sha256(self) -> Self:
        try:
            expected_hash = canonical_json_sha256(self.effective_config)
        except (TypeError, ValueError) as exc:
            raise ValueError(
                "effective_config must contain only finite canonical JSON values"
            ) from exc
        if self.effective_config_sha256 != expected_hash:
            raise ValueError("effective_config_sha256 does not match effective_config")
        return self


class SourceSegmentEvidence(BaseModel):
    """Located segment identity plus evidence whose scope is the whole segment."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    segment_index: int = Field(ge=0)
    source_span: SourceSpan
    source_block_sha256: str = Field(pattern=r"^[0-9a-f]{64}$")
    frame_count: int = Field(ge=0)
    captured_frame_indices: list[int] = Field(default_factory=list)
    qm_software: str | None = Field(default=None, min_length=1)
    qm_software_version: str | None = Field(default=None, min_length=1)
    protocol: dict[str, Any] | None = None
    task_requests: list[dict[str, Any]] = Field(default_factory=list)
    task_types: list[str] = Field(default_factory=list)
    termination_status: bool | None = None
    scf_status: bool | None = None
    parse_presence: dict[str, ParsePresence] = Field(default_factory=dict)
    parse_completeness: ParseCompleteness = ParseCompleteness.NOT_ASSESSED
    diagnostics: list[ParseDiagnostic] = Field(default_factory=list)

    @model_validator(mode="after")
    def validate_frame_indices(self) -> Self:
        if self.captured_frame_indices != sorted(set(self.captured_frame_indices)):
            raise ValueError("captured_frame_indices must be sorted and unique")
        if any(index >= self.frame_count for index in self.captured_frame_indices):
            raise ValueError("captured_frame_indices must be smaller than frame_count")
        return self

    def __getitem__(self, key: str) -> Any:
        """Keep legacy mapping-style reads while exposing a typed model."""

        return getattr(self, key)


@dataclass(frozen=True, slots=True)
class LocatedTextBlock:
    """A non-empty half-open character range in one decoded artifact."""

    start_char: int
    end_char: int

    def __post_init__(self) -> None:
        if self.start_char < 0 or self.end_char <= self.start_char:
            raise ValueError("located text blocks must be non-empty half-open ranges")

    def text(self, source_text: str) -> str:
        if self.end_char > len(source_text):
            raise ValueError("located text block exceeds its source text")
        return source_text[self.start_char : self.end_char]


@dataclass(frozen=True, slots=True)
class LocatedSourceSegment:
    """One exact source segment and the parser frame blocks it contains."""

    segment: LocatedTextBlock
    frames: tuple[LocatedTextBlock, ...]

    def __post_init__(self) -> None:
        for frame in self.frames:
            if frame.start_char < self.segment.start_char or frame.end_char > self.segment.end_char:
                raise ValueError("source frame blocks must be contained by their segment")


@dataclass(slots=True)
class DecodedSource:
    """One decoded artifact with exact character-to-byte mapping."""

    raw_bytes: bytes
    text: str
    encoding: str
    offset_encoding: str
    content_start_byte: int
    byte_offsets: dict[int, int] = field(default_factory=dict)
    decode_errors: Literal["strict", "surrogateescape"] = "strict"
    _line_starts_cache: Sequence[int] | None = field(default=None, init=False, repr=False)
    _ascii_offsets: bool = field(default=False, init=False, repr=False, compare=False)

    @staticmethod
    def _offset_codec(raw_bytes: bytes, encoding: str) -> tuple[str, int]:
        """Return a stateless codec and content offset for BOM-aware encodings."""

        if encoding == "utf-8-sig":
            offset = len(codecs.BOM_UTF8) if raw_bytes.startswith(codecs.BOM_UTF8) else 0
            return "utf-8", offset
        if encoding == "utf-16":
            if raw_bytes.startswith(codecs.BOM_UTF16_LE):
                return "utf-16-le", len(codecs.BOM_UTF16_LE)
            if raw_bytes.startswith(codecs.BOM_UTF16_BE):
                return "utf-16-be", len(codecs.BOM_UTF16_BE)
        if encoding == "utf-32":
            if raw_bytes.startswith(codecs.BOM_UTF32_LE):
                return "utf-32-le", len(codecs.BOM_UTF32_LE)
            if raw_bytes.startswith(codecs.BOM_UTF32_BE):
                return "utf-32-be", len(codecs.BOM_UTF32_BE)
        if encoding in ("utf-16", "utf-32"):
            # bytes.decode uses native byte order for a BOM-less stream.
            # The generic incremental encoders would prepend a new BOM.
            return f"{encoding}-{'le' if sys.byteorder == 'little' else 'be'}", 0
        return encoding, 0

    @staticmethod
    def _line_starts(text: str) -> Sequence[int]:
        # Store 64-bit offsets directly, avoiding a Python integer per line.
        pattern = r"\r\n?|\n" if "\r" in text else "\n"
        starts = array("Q", [0])
        starts.extend(match.end() for match in re.finditer(pattern, text))
        return starts

    @classmethod
    def from_bytes(
        cls,
        raw_bytes: bytes,
        encoding: str = "utf-8",
        errors: Literal["strict", "surrogateescape"] = "strict",
    ) -> DecodedSource:
        if errors not in {"strict", "surrogateescape"}:
            raise ValueError("errors must be 'strict' or 'surrogateescape'")
        canonical_encoding = codecs.lookup(encoding).name
        if canonical_encoding == "utf-8" and raw_bytes.startswith(codecs.BOM_UTF8):
            # Decode the signature outside the first record. Keep the original
            # bytes and use the BOM-aware offsets for evidence and hashes.
            canonical_encoding = "utf-8-sig"
        text = raw_bytes.decode(canonical_encoding, errors=errors)
        offset_encoding, content_start_byte = cls._offset_codec(
            raw_bytes,
            canonical_encoding,
        )
        # Endian-specific Python codecs retain a matching signature as U+FEFF.
        # Exclude only that first marker, keeping offsets in the original file.
        if text.startswith("\ufeff") and canonical_encoding in (
            "utf-16-le",
            "utf-16-be",
            "utf-32-le",
            "utf-32-be",
        ):
            content_start_byte = len("\ufeff".encode(canonical_encoding))
            text = text[1:]
        # For ASCII decoded as UTF-8 each character corresponds to its original
        # byte after the optional BOM. Other codecs can consume shift sequences
        # even when the decoded string contains only ASCII.
        ascii_offsets = offset_encoding in ("utf-8", "ascii") and text.isascii()
        if errors == "surrogateescape" and not ascii_offsets:
            encoder = codecs.getincrementalencoder(offset_encoding)(errors=errors)
            encoded = encoder.encode(text, final=True)
            if len(encoded) + content_start_byte != len(raw_bytes) or not raw_bytes.startswith(
                encoded, content_start_byte
            ):
                raise ValueError(
                    f"surrogateescape cannot preserve exact source bytes for {encoding!r}"
                )
        source = cls(
            raw_bytes=raw_bytes,
            text=text,
            encoding=canonical_encoding,
            offset_encoding=offset_encoding,
            content_start_byte=content_start_byte,
            decode_errors=errors,
            byte_offsets={0: content_start_byte},
        )
        source._ascii_offsets = ascii_offsets
        return source

    @classmethod
    def from_text(
        cls,
        text: str,
        encoding: str = "utf-8",
        errors: Literal["strict", "surrogateescape"] = "strict",
    ) -> DecodedSource:
        if errors not in {"strict", "surrogateescape"}:
            raise ValueError("errors must be 'strict' or 'surrogateescape'")
        canonical_encoding = codecs.lookup(encoding).name
        return cls.from_bytes(
            text.encode(canonical_encoding, errors=errors),
            canonical_encoding,
            errors=errors,
        )

    def prepare_blocks(self, blocks: tuple[LocatedTextBlock, ...]) -> None:
        positions = sorted(
            {
                position
                for block in blocks
                for position in (block.start_char, block.end_char)
                if position not in self.byte_offsets
            }
        )
        if not positions:
            return
        if positions[0] < 0 or positions[-1] > len(self.text):
            raise ValueError("source block boundary is outside the decoded artifact")
        if self._ascii_offsets:
            for position in positions:
                self.byte_offsets[position] = self.content_start_byte + position
            return

        encoder = codecs.getincrementalencoder(self.offset_encoding)(errors=self.decode_errors)
        previous_char = 0
        previous_byte = self.content_start_byte
        for position in positions:
            encoded_chunk = encoder.encode(self.text[previous_char:position], final=False)
            end_byte = previous_byte + len(encoded_chunk)
            if not self.raw_bytes.startswith(encoded_chunk, previous_byte):
                raise ValueError(
                    f"encoding {self.encoding!r} cannot reproduce exact source byte offsets"
                )
            if position == len(self.text) and end_byte != len(self.raw_bytes):
                # Some stateful codecs emit a final shift back to ASCII.
                # Include it in the last span only if present in the artifact.
                if self.raw_bytes[end_byte:] != encoder.encode("", final=True):
                    raise ValueError(
                        f"encoding {self.encoding!r} cannot reproduce exact source byte offsets"
                    )
                end_byte = len(self.raw_bytes)
            self.byte_offsets[position] = end_byte
            previous_char = position
            previous_byte = end_byte

    def parser_text(self) -> str:
        """Give native readers and metadata a Unicode view with unchanged character offsets."""
        if self.decode_errors == "surrogateescape" and not self.text.isascii():
            return re.sub(r"[\udc80-\udcff]", "\ufffd", self.text)
        return self.text

    def _byte_offset(self, char_offset: int) -> int:
        if not 0 <= char_offset <= len(self.text):
            raise ValueError("character offset is outside the decoded artifact")
        if char_offset not in self.byte_offsets:
            self.prepare_blocks((LocatedTextBlock(0, char_offset),))
        return self.byte_offsets[char_offset]

    def _line_at_char(self, char_offset: int) -> int:
        line_starts = self._line_starts_cache
        if line_starts is None:
            line_starts = self._line_starts(self.text)
            self._line_starts_cache = line_starts
        return bisect_right(line_starts, char_offset)

    def span(self, block: LocatedTextBlock) -> SourceSpan:
        if not 0 <= block.start_char < block.end_char <= len(self.text):
            raise ValueError("source block must be a non-empty range within the decoded artifact")
        return SourceSpan(
            start_byte=self._byte_offset(block.start_char),
            end_byte=self._byte_offset(block.end_char),
            start_char=block.start_char,
            end_char=block.end_char,
            start_line=self._line_at_char(block.start_char),
            end_line=self._line_at_char(block.end_char - 1) + 1,
        )

    def block_sha256(self, span: SourceSpan) -> str:
        return sha256(memoryview(self.raw_bytes)[span.start_byte : span.end_byte]).hexdigest()


__all__ = [
    "DecodedSource",
    "LocatedSourceSegment",
    "LocatedTextBlock",
    "ParseCompleteness",
    "ParseDiagnostic",
    "ParsePresence",
    "ParserProvenance",
    "SidecarSource",
    "SourceSegmentEvidence",
    "SourceSpan",
    "canonical_json_sha256",
    "normalize_locator_line_endings",
    "normalize_parser_line_endings",
]
