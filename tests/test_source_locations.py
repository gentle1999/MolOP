from __future__ import annotations

import codecs
import sys
from hashlib import sha256

import pytest

from molop.io.base_models import source as source_module
from molop.io.base_models.source import (
    DecodedSource,
    LocatedSourceSegment,
    LocatedTextBlock,
)


@pytest.mark.parametrize(
    ("encoding", "prefix"),
    [
        ("ASCII", b""),
        ("UTF8", b""),
        ("utf-8", codecs.BOM_UTF8),
        ("utf-8-sig", b""),
        ("utf-8-sig", codecs.BOM_UTF8),
    ],
)
def test_ascii_offsets_and_hash_avoid_copying_source_bytes(monkeypatch, encoding, prefix):
    text = b"first\r\n" + b"x" * 131_072 + b"\nlast"
    raw = prefix + text

    def unexpected_encoder(*args):
        pytest.fail("ASCII offsets must not require re-encoding the source")

    def hash_view(data):
        assert isinstance(data, memoryview) and data.obj is raw
        return sha256(data)

    monkeypatch.setattr(codecs, "getincrementalencoder", unexpected_encoder)
    monkeypatch.setattr(source_module, "sha256", hash_view)
    source = DecodedSource.from_bytes(raw, encoding, "surrogateescape")
    middle = LocatedTextBlock(7, len(text) - 5)
    source.prepare_blocks((middle, LocatedTextBlock(0, len(text))))
    span = source.span(middle)
    assert (span.start_byte, span.end_byte) == (len(prefix) + 7, len(raw) - 5)
    assert (span.start_line, span.end_line) == (2, 3)
    assert source.block_sha256(span) == sha256(text[7:-5]).hexdigest()
    with pytest.raises(ValueError, match="outside the decoded artifact"):
        source.prepare_blocks((LocatedTextBlock(0, len(text) + 1),))


def test_ascii_text_from_a_stateful_codec_still_requires_exact_bytes():
    # A redundant switch to ASCII disappears when the text is encoded again.
    raw = b"abc\x1b(Bdef"
    with pytest.raises(ValueError, match="cannot preserve exact source bytes"):
        DecodedSource.from_bytes(raw, "iso2022_jp", "surrogateescape")
    source = DecodedSource.from_bytes(raw, "iso2022_jp")
    assert source.text == "abcdef"
    with pytest.raises(ValueError, match="cannot reproduce exact source byte offsets"):
        source.prepare_blocks((LocatedTextBlock(0, len(source.text)),))


def test_utf8_bom_multibyte_and_escaped_bytes_use_original_boundaries():
    prefix = codecs.BOM_UTF8 + "首行\n".encode()
    payload = b"bad\xff" + "🧪".encode()
    source = DecodedSource.from_bytes(prefix + payload, errors="surrogateescape")
    block = LocatedTextBlock(3, len(source.text))
    span = source.span(block)
    assert (span.start_byte, span.end_byte) == (len(prefix), len(prefix) + len(payload))
    assert source.block_sha256(span) == sha256(payload).hexdigest()


def test_utf8_bom_offsets_hashes_and_crlf_lines_are_exact() -> None:
    payload = b"alpha\r\nbeta"
    source = DecodedSource.from_bytes(codecs.BOM_UTF8 + payload, "utf-8-sig")
    complete = LocatedTextBlock(0, len(source.text))
    second_line = LocatedTextBlock(source.text.index("beta"), len(source.text))

    source.prepare_blocks((complete, second_line))
    complete_span = source.span(complete)
    second_line_span = source.span(second_line)

    assert complete_span.start_byte == len(codecs.BOM_UTF8)
    assert complete_span.end_byte == len(codecs.BOM_UTF8) + len(payload)
    assert complete_span.start_line == 1
    assert complete_span.end_line == 3
    assert source.block_sha256(complete_span) == sha256(payload).hexdigest()
    assert second_line_span.start_byte == len(codecs.BOM_UTF8) + len(b"alpha\r\n")
    assert second_line_span.end_byte == len(codecs.BOM_UTF8) + len(payload)
    assert second_line_span.start_line == 2
    assert second_line_span.end_line == 3


def test_decoded_source_builds_line_index_only_when_span_is_requested() -> None:
    source = DecodedSource.from_bytes(b"alpha\r\nbeta")
    block = LocatedTextBlock(0, len(source.text))

    assert source._line_starts_cache is None

    source.prepare_blocks((block,))
    assert source._line_starts_cache is None

    span = source.span(block)

    assert span.start_line == 1
    assert span.end_line == 3
    assert source._line_starts_cache is not None
    assert tuple(source._line_starts_cache) == (0, len("alpha\r\n"))


@pytest.mark.parametrize(
    ("encoding", "bom", "payload_encoding"),
    [
        ("utf-16", codecs.BOM_UTF16_BE, "utf-16-be"),
        ("utf-32", codecs.BOM_UTF32_BE, "utf-32-be"),
    ],
)
def test_big_endian_bom_offsets_and_cr_only_lines_are_exact(
    encoding: str,
    bom: bytes,
    payload_encoding: str,
) -> None:
    text = "alpha\rbeta"
    payload = text.encode(payload_encoding)
    source = DecodedSource.from_bytes(bom + payload, encoding)
    complete = LocatedTextBlock(0, len(text))
    second_line = LocatedTextBlock(text.index("beta"), len(text))

    source.prepare_blocks((complete, second_line))
    complete_span = source.span(complete)
    second_line_span = source.span(second_line)

    assert complete_span.start_byte == len(bom)
    assert complete_span.end_byte == len(bom) + len(payload)
    assert source.block_sha256(complete_span) == sha256(payload).hexdigest()
    assert second_line_span.start_byte == len(bom) + len("alpha\r".encode(payload_encoding))
    assert second_line_span.end_byte == len(bom) + len(payload)
    assert second_line_span.start_line == 2
    assert second_line_span.end_line == 3


def test_decoded_source_uses_strict_decoding() -> None:
    with pytest.raises(UnicodeDecodeError):
        DecodedSource.from_bytes(b"\xff", "utf-8")


@pytest.mark.parametrize("encoding", ["utf-16", "utf-32"])
@pytest.mark.parametrize("errors", ["strict", "surrogateescape"])
def test_bomless_native_unicode_has_no_artificial_offset(encoding, errors):
    codec = f"{encoding}-{'le' if sys.byteorder == 'little' else 'be'}"
    first = "中🧪\r\n"
    second = "第二帧"
    raw = (first + second).encode(codec)
    source = DecodedSource.from_bytes(raw, encoding, errors)
    block = LocatedTextBlock(len(first), len(first + second))
    span = source.span(block)
    assert span.start_byte == len(first.encode(codec))
    assert span.end_byte == len(raw)
    assert source.block_sha256(span) == sha256(second.encode(codec)).hexdigest()


@pytest.mark.parametrize("encoding", ["iso2022_jp", "hz"])
def test_last_source_block_includes_the_codec_reset_sequence(encoding):
    text = "one\r\n日本"
    raw = text.encode(encoding)
    source = DecodedSource.from_bytes(raw, encoding)
    blocks = LocatedTextBlock(0, 5), LocatedTextBlock(5, len(text))
    source.prepare_blocks(blocks)
    span = source.span(blocks[-1])
    assert (span.start_byte, span.end_byte) == (5, len(raw))
    assert source.block_sha256(span) == sha256(raw[5:]).hexdigest()


def test_surrogateescape_preserves_invalid_bytes_and_exact_offsets() -> None:
    raw_bytes = b"alpha\xffbeta\n"
    source = DecodedSource.from_bytes(raw_bytes, errors="surrogateescape")
    block = LocatedTextBlock(0, len(source.text))

    source.prepare_blocks((block,))
    span = source.span(block)

    assert "\udcff" in source.text
    assert span.start_byte == 0
    assert span.end_byte == len(raw_bytes)
    assert source.block_sha256(span) == sha256(raw_bytes).hexdigest()


def test_located_source_segment_rejects_frames_outside_segment() -> None:
    with pytest.raises(ValueError, match="contained by their segment"):
        LocatedSourceSegment(
            segment=LocatedTextBlock(2, 8),
            frames=(LocatedTextBlock(1, 4),),
        )
