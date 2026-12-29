"""ORCA input file detection and exact source slicing.

Basis: ORCA-INPUT, ORCA-COORD. See
``docs/en/reference/formats/orcainp.md`` for verified
official manuals and tutorials. For field mappings and MolOP conventions, see
``docs/en/reference/data_model.md``.
"""

from __future__ import annotations

from molop.io.base_models.source import LocatedTextBlock
from molop.io.codec_exceptions import FormatMismatchError
from molop.io.logic.orca.input._orca_inp_tokens import (
    GEOMETRY_CLOSE_TOKENS,
    GEOMETRY_TYPES,
    INLINE_TYPES,
    is_coords_open_line,
    parse_percent_header,
    strip_orca_inline_comment,
)


_ORCA_INPUT_PROBE_CHARS = 20000


def is_orca_star_geometry_header(line: str) -> bool:
    stripped = line.strip()
    if not stripped.startswith("*"):
        return False
    header = stripped[1:].strip()
    if not header:
        return False
    ctype = header.split(maxsplit=1)[0].lower()
    return ctype in GEOMETRY_TYPES


def ensure_orca_input_content(file_content: str) -> None:
    lines = [
        strip_orca_inline_comment(line).lstrip()
        for line in file_content[:_ORCA_INPUT_PROBE_CHARS].splitlines()
    ]
    has_simple_input = any(line.startswith("!") for line in lines)
    has_orca_block = any(line.startswith("%") for line in lines)
    has_geometry = any(
        is_orca_star_geometry_header(line)
        or ((header := parse_percent_header(line)) is not None and header[0] == "coords")
        for line in lines
    )
    if not (has_simple_input or has_orca_block):
        raise FormatMismatchError("Not an ORCA input file: missing ORCA command or block.")
    if not has_geometry:
        raise FormatMismatchError("Not an ORCA input file: missing coordinate section.")


def locate_orca_input_frames(file_content: str) -> tuple[LocatedTextBlock, ...]:
    """Locate ORCA jobs while respecting geometry blocks containing delimiter-like text."""

    lines = file_content.splitlines(keepends=True)
    offsets = [0]
    for line in lines:
        offsets.append(offsets[-1] + len(line))

    frames: list[LocatedTextBlock] = []
    start_char = 0
    in_star_geometry = False
    in_percent_coords = False
    nested_coords_depth = 0
    has_content = False
    has_geometry = False

    for line_index, line in enumerate(lines):
        # Keep offsets in the original source, even when a delimiter carries a comment.
        stripped = strip_orca_inline_comment(line).strip()
        lowered = stripped.lower()
        if not in_star_geometry and not in_percent_coords and lowered.startswith("$new_job"):
            end_char = offsets[line_index]
            if not has_content or lowered != "$new_job":
                raise ValueError("ORCA $new_job must separate non-empty jobs on its own line")
            if not has_geometry:
                raise ValueError("Each ORCA job requires a coordinate section")
            frames.append(LocatedTextBlock(start_char, end_char))
            start_char = offsets[line_index + 1]
            has_content = has_geometry = False
            continue

        has_content = has_content or bool(stripped)
        if not in_percent_coords:
            if in_star_geometry:
                if lowered in GEOMETRY_CLOSE_TOKENS:
                    in_star_geometry = False
            elif is_orca_star_geometry_header(stripped):
                if has_geometry:
                    raise ValueError("Multiple ORCA geometries require separate jobs")
                has_geometry = True
                in_star_geometry = stripped[1:].split(maxsplit=1)[0].lower() in INLINE_TYPES

        if not in_star_geometry:
            if not in_percent_coords:
                percent = parse_percent_header(stripped)
                if percent is not None and percent[0] == "coords":
                    if has_geometry:
                        raise ValueError("Multiple ORCA geometries require separate jobs")
                    has_geometry = True
                    in_percent_coords = True
                    nested_coords_depth = int(is_coords_open_line(percent[1]))
            else:
                if is_coords_open_line(lowered):
                    nested_coords_depth += 1
                elif lowered == "end":
                    if nested_coords_depth > 0:
                        nested_coords_depth -= 1
                    else:
                        in_percent_coords = False

    if has_content:
        if not has_geometry:
            raise ValueError("Each ORCA job requires a coordinate section")
        frames.append(LocatedTextBlock(start_char, len(file_content)))
    elif frames:
        raise ValueError("ORCA $new_job must separate non-empty jobs")
    if not frames:
        raise FormatMismatchError("Not an ORCA input file: no non-empty jobs found.")
    return tuple(frames)
