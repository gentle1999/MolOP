"""ORCA printed-input and file metadata extraction.

Basis: ORCA-INPUT, ORCA-OUTPUT and output fixture headers. See
``docs/en/reference/formats/orcaout.md`` for verified
official manuals and tutorials. For field mappings and MolOP conventions, see
``docs/en/reference/data_model.md``.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

from molop.io.codec_exceptions import FormatMismatchError
from molop.io.logic.orca.input.parsers._orca_inp_metadata import parse_orca_input_metadata
from molop.io.logic.orca.log.parsers._orca_log_patterns import orca_log_patterns


_ORCA_PROBE_BYTES = 12000


def ensure_orca_output_content(file_content: str) -> None:
    prefix = file_content[:_ORCA_PROBE_BYTES]
    # An interrupted job may contain the spaced banner and version without
    # any later occurrence of the contiguous word ORCA.
    if "*" not in prefix or orca_log_patterns.BANNER.search(prefix) is None:
        raise FormatMismatchError("Not an ORCA output file: missing ORCA banner.")
    if "Program Version" not in file_content:
        raise FormatMismatchError("Not an ORCA output file: missing Program Version.")


def extract_orca_output_version(file_content: str) -> str | None:
    if matched := orca_log_patterns.VERSION.search(file_content):
        return matched.group("version")
    return None


def extract_orca_atom_count(segment_content: str) -> int | None:
    """Require a consistent declaration across all sections of this job."""
    counts = set(orca_log_patterns.ATOM_COUNT.find_named_group_values(segment_content, "count"))
    return int(counts.pop()) if len(counts) == 1 else None


def extract_orca_printed_input(file_content: str) -> tuple[str, str]:
    blocks = orca_log_patterns.INPUT_BLOCK.find_matches(file_content)
    if not blocks:
        return "", ""
    body = blocks[-1].group("body")
    name = ""
    if matched := orca_log_patterns.INPUT_NAME.search(body):
        name = matched.group("name").strip()
    lines: list[str] = []
    for raw_line in body.splitlines():
        matched = orca_log_patterns.INPUT_LINE.match(raw_line)
        if matched is None:
            continue
        line, marker, _ = matched.group("line").partition("****END OF INPUT****")
        if marker:
            # Without a final newline the last directive shares the marker line.
            if line.strip():
                lines.append("*" if line.strip() == "**" else line.rstrip())
            break
        lines.append(line.rstrip())
    return name, "\n".join(lines).strip() + ("\n" if lines else "")


def parse_orca_printed_input_metadata(input_text: str) -> dict[str, Any]:
    return parse_orca_input_metadata(input_text, printed=True)


def last_frame_value(frames: Sequence[Any], field: str) -> Any:
    for frame in reversed(frames):
        value = getattr(frame, field, None)
        if value is not None:
            return value
    return None


def first_frame_value(frames: Sequence[Any], field: str) -> Any:
    for frame in frames:
        value = getattr(frame, field, None)
        if value is not None:
            return value
    return None
