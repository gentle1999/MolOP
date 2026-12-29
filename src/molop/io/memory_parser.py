"""Public automatic parsers for already-loaded text and byte sources."""

from __future__ import annotations

from typing import Any, BinaryIO, TextIO, TypeAlias, cast, overload

from typing_extensions import Unpack

from molop.config import moloplogger
from molop.io import codec_registry
from molop.io.base_models.ChemFile import BaseChemFile
from molop.io.base_models.source import normalize_parser_line_endings
from molop.io.codec_exceptions import (
    FormatMismatchError,
    ParseError,
    UnsupportedFormatError,
    UnsupportedVersionError,
)

from .codec_types import (
    PROBE_CHARS,
    MemoryReaderCodec,
    ParseOptions,
    ParseResult,
    ParseSettings,
    resolve_parse_options,
)


TextSource: TypeAlias = str | TextIO
BytesSource: TypeAlias = bytes | bytearray | memoryview | BinaryIO
MemorySource: TypeAlias = TextSource | BytesSource


def _coerce_text(source: TextSource) -> str:
    if isinstance(source, str):
        return source
    read = getattr(source, "read", None)
    if not callable(read):
        raise TypeError("text source must be str or a text stream")
    value = read()
    if not isinstance(value, str):
        raise TypeError("text stream must return str")
    return value


def _coerce_bytes(source: BytesSource) -> bytes:
    if isinstance(source, bytes):
        return source
    if isinstance(source, (bytearray, memoryview)):
        return bytes(source)
    read = getattr(source, "read", None)
    if not callable(read):
        raise TypeError("byte source must be bytes-like or a binary stream")
    value = read()
    if not isinstance(value, (bytes, bytearray, memoryview)):
        raise TypeError("binary stream must return bytes-like data")
    return bytes(value)


def _reader_name(reader: MemoryReaderCodec) -> str:
    return getattr(reader, "format_id", reader.__class__.__name__)


def _filter_readers_by_text(
    text: str,
    readers: tuple[MemoryReaderCodec, ...],
) -> tuple[MemoryReaderCodec, ...]:
    matching: list[MemoryReaderCodec] = []
    for reader in readers:
        probe = getattr(reader, "probe_text", None)
        if not callable(probe):
            matching.append(reader)
            continue
        try:
            if probe(text):
                matching.append(reader)
        except Exception as exc:
            moloplogger.debug(
                "Reader %s text probe failed; keeping it as a candidate. %s",
                _reader_name(reader),
                exc,
            )
            matching.append(reader)
    return tuple(matching) or readers


def _parse_with_readers(
    source: str | bytes,
    *,
    source_kind: str,
    readers: tuple[MemoryReaderCodec, ...],
    options: ParseOptions,
    allow_parse_fallback: bool,
) -> BaseChemFile[Any]:
    unsupported: UnsupportedFormatError | None = None
    mismatches: list[str] = []
    parse_failure: ParseError | UnsupportedVersionError | None = None
    empty_failure: ParseError | None = None
    deferred: BaseChemFile[Any] | None = None
    for reader in readers:
        reader_name = _reader_name(reader)
        detection = codec_registry.reader_detection(reader)
        if deferred is not None and detection.fallback_only:
            continue
        read = getattr(reader, f"read_{source_kind}", None)
        if not callable(read):
            continue
        try:
            result = cast(
                ParseResult[object],
                read(source, parse_options=options),
            )
        except FormatMismatchError as exc:
            mismatches.append(f"{reader_name}: {exc}")
            continue
        except (ParseError, UnsupportedVersionError) as exc:
            if not allow_parse_fallback:
                raise
            # Overlapping probes can select an input reader for a log that
            # echoes its input. Keep the first real error if none succeeds.
            if parse_failure is None:
                parse_failure = exc
            continue
        except UnsupportedFormatError as exc:
            # A disk-only plugin says nothing about the source's format.
            if unsupported is None:
                unsupported = exc
            continue
        except StopIteration as exc:
            # Open Babel-backed coordinate readers use StopIteration when a
            # text block is not a valid record for their format.
            mismatches.append(f"{reader_name}: {exc}")
            continue
        except ValueError as exc:
            # A simple coordinate locator can recognize a broad text block,
            # then reject it while validating frame coverage. Treat that
            # locator-only failure as a candidate mismatch so output readers
            # can still be tried when the source has no filename extension.
            if "Located source frames must cover" in str(exc):
                mismatches.append(f"{reader_name}: {exc}")
                continue
            if allow_parse_fallback:
                mismatches.append(f"{reader_name}: {exc}")
                continue
            raise ParseError(
                f"Failed to parse loaded {source_kind} with {reader_name}: {exc}"
            ) from exc
        except Exception as exc:
            if allow_parse_fallback:
                mismatches.append(f"{reader_name}: {exc}")
                continue
            raise ParseError(
                f"Failed to parse loaded {source_kind} with {reader_name}: {exc}"
            ) from exc

        value = result.value
        if not isinstance(value, BaseChemFile):
            raise ParseError(
                f"Reader {reader_name} returned unexpected value type: {type(value).__name__}"
            )
        # A weaker probe can mistake an input comment for a banner or a
        # route line. An empty fallback must not hide a specific parse error.
        if parse_failure is not None and not any(frame.atoms for frame in value):
            continue
        if len(value) == 0:
            if empty_failure is None:
                empty_failure = ParseError(
                    f"Reader {reader_name} returned a file model with no frames."
                )
            if not allow_parse_fallback:
                raise empty_failure
            continue
        if getattr(value, "source_format", None) is None and result.detected_format:
            value.source_format = result.detected_format
        if (
            allow_parse_fallback
            and detection.defer_result is not None
            and detection.defer_result(value)
        ):
            if deferred is None:
                deferred = value
            continue
        return value

    if parse_failure is not None:
        raise parse_failure
    if deferred is not None:
        return deferred
    if empty_failure is not None:
        raise empty_failure
    if not mismatches:
        if unsupported is not None:
            raise unsupported
        raise UnsupportedFormatError(
            "No selected reader supports parsing the loaded source in memory."
        )
    details = "; ".join(mismatches)
    raise FormatMismatchError(f"No reader accepted the loaded {source_kind} format. {details}")


def _parse_loaded_source(
    source: str | bytes,
    *,
    source_kind: str,
    parser_detection: str,
    options: ParseOptions,
) -> BaseChemFile[Any]:
    parser_detection = parser_detection.strip().lower()
    hint_format = None if parser_detection == "auto" else parser_detection
    readers = codec_registry.select_memory_reader(hint_format=hint_format)
    if hint_format is not None:
        readers = tuple(reader for reader in readers if reader.format_id == hint_format)
        if not readers:
            raise UnsupportedFormatError(
                f"No reader codec is registered for format {hint_format!r}."
            )
    if parser_detection == "auto":
        probe_text = (
            source
            if isinstance(source, str)
            else source.decode(
                options.source_encoding,
                errors=options.source_decode_errors,
            )
        )
        # Share a single normalized view across probes. Only the original
        # source is passed to readers for decoding, hashing and byte offsets.
        probe_text = normalize_parser_line_endings(probe_text.removeprefix("\ufeff"))
        readers = _filter_readers_by_text(probe_text, readers)
        confirmed = codec_registry.default_registry.confirmed_memory_readers(
            readers, lambda: probe_text[:PROBE_CHARS]
        )
        if confirmed:
            readers = confirmed
            hint_format = _reader_name(confirmed[0])
        del probe_text
    return _parse_with_readers(
        source,
        source_kind=source_kind,
        readers=readers,
        options=options,
        allow_parse_fallback=hint_format is None,
    )


@overload
def AutoMemoryParser(
    source: TextSource,
    *,
    total_charge: int | None = None,
    total_multiplicity: int | None = None,
    only_extract_structure: bool = False,
    only_last_frame: bool = False,
    capture_source_evidence: bool = False,
    source_encoding: str = "utf-8",
    release_file_content: bool = True,
    parser_detection: str = "auto",
    parse_options: ParseOptions | None = None,
    **settings: Unpack[ParseSettings],
) -> BaseChemFile[Any]: ...


@overload
def AutoMemoryParser(
    source: BytesSource,
    *,
    total_charge: int | None = None,
    total_multiplicity: int | None = None,
    only_extract_structure: bool = False,
    only_last_frame: bool = False,
    capture_source_evidence: bool = False,
    source_encoding: str = "utf-8",
    release_file_content: bool = True,
    parser_detection: str = "auto",
    parse_options: ParseOptions | None = None,
    **settings: Unpack[ParseSettings],
) -> BaseChemFile[Any]: ...


def AutoMemoryParser(
    source: MemorySource,
    *,
    total_charge: int | None = None,
    total_multiplicity: int | None = None,
    only_extract_structure: bool = False,
    only_last_frame: bool = False,
    capture_source_evidence: bool = False,
    source_encoding: str = "utf-8",
    release_file_content: bool = True,
    parser_detection: str = "auto",
    parse_options: ParseOptions | None = None,
    **settings: Unpack[ParseSettings],
) -> BaseChemFile[Any]:
    """Parse already-loaded text or bytes with automatic format detection.

    A string is treated as source text, never as a path. Use `AutoFileParser`
    for path input. Binary and text streams are consumed from their current position.
    """

    options = resolve_parse_options(
        total_charge=total_charge,
        total_multiplicity=total_multiplicity,
        only_extract_structure=only_extract_structure,
        only_last_frame=only_last_frame,
        capture_source_evidence=capture_source_evidence,
        source_encoding=source_encoding,
        release_file_content=release_file_content,
        parse_options=parse_options,
        **settings,
    )
    if options.sidecars:
        raise ValueError("sidecars requires a disk-backed file")
    if isinstance(source, str):
        return _parse_loaded_source(
            source,
            source_kind="text",
            parser_detection=parser_detection,
            options=options,
        )
    if isinstance(source, (bytes, bytearray, memoryview)):
        return _parse_loaded_source(
            bytes(source),
            source_kind="bytes",
            parser_detection=parser_detection,
            options=options,
        )
    read = getattr(source, "read", None)
    if callable(read):
        value = read()
        if isinstance(value, str):
            return _parse_loaded_source(
                value,
                source_kind="text",
                parser_detection=parser_detection,
                options=options,
            )
        if isinstance(value, (bytes, bytearray, memoryview)):
            return _parse_loaded_source(
                bytes(value),
                source_kind="bytes",
                parser_detection=parser_detection,
                options=options,
            )
        raise TypeError("source stream must return str or bytes-like data")
    return _parse_loaded_source(
        _coerce_bytes(cast(BytesSource, source)),
        source_kind="bytes",
        parser_detection=parser_detection,
        options=options,
    )


def AutoTextParser(
    text: TextSource,
    *,
    total_charge: int | None = None,
    total_multiplicity: int | None = None,
    only_extract_structure: bool = False,
    only_last_frame: bool = False,
    capture_source_evidence: bool = False,
    source_encoding: str = "utf-8",
    release_file_content: bool = True,
    parser_detection: str = "auto",
    parse_options: ParseOptions | None = None,
    **settings: Unpack[ParseSettings],
) -> BaseChemFile[Any]:
    """Parse text already held by the caller without creating a temporary file."""

    return AutoMemoryParser(
        _coerce_text(text),
        total_charge=total_charge,
        total_multiplicity=total_multiplicity,
        only_extract_structure=only_extract_structure,
        only_last_frame=only_last_frame,
        capture_source_evidence=capture_source_evidence,
        source_encoding=source_encoding,
        release_file_content=release_file_content,
        parser_detection=parser_detection,
        parse_options=parse_options,
        **settings,
    )


def AutoBytesParser(
    raw_bytes: BytesSource,
    *,
    total_charge: int | None = None,
    total_multiplicity: int | None = None,
    only_extract_structure: bool = False,
    only_last_frame: bool = False,
    capture_source_evidence: bool = False,
    source_encoding: str = "utf-8",
    release_file_content: bool = True,
    parser_detection: str = "auto",
    parse_options: ParseOptions | None = None,
    **settings: Unpack[ParseSettings],
) -> BaseChemFile[Any]:
    """Parse bytes already held by the caller without a filesystem round trip."""

    return AutoMemoryParser(
        _coerce_bytes(raw_bytes),
        total_charge=total_charge,
        total_multiplicity=total_multiplicity,
        only_extract_structure=only_extract_structure,
        only_last_frame=only_last_frame,
        capture_source_evidence=capture_source_evidence,
        source_encoding=source_encoding,
        release_file_content=release_file_content,
        parser_detection=parser_detection,
        parse_options=parse_options,
        **settings,
    )


AutoParserMemory = AutoMemoryParser


__all__ = [
    "AutoBytesParser",
    "AutoMemoryParser",
    "AutoParserMemory",
    "AutoTextParser",
    "BytesSource",
    "MemorySource",
    "TextSource",
]
