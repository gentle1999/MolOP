"""Exact source locators for Gaussian Link1 sections and geometry frames."""

from molop.io.base_models.source import LocatedTextBlock
from molop.io.logic.gaussian.log.parsers._g16_log_patterns import g16_log_patterns


INPUT_ORIENTATION_MARKER = "Input orientation:"
STANDARD_ORIENTATION_MARKER = "Standard orientation:"


def locate_g16_sections(file_content: str) -> tuple[LocatedTextBlock, ...]:
    """Locate Gaussian Link1 sections without rebuilding their source text."""

    matches = (
        match
        for header in g16_log_patterns.SECTION_HEADERS
        for match in header.find_iter(file_content) or ()
    )
    starts = [0]
    for matched in sorted(matches, key=lambda match: match.start()):
        start = matched.start("leading")
        # A run can print several banners before the first orientation. A
        # banner after a calculation also starts a job in a concatenated log
        # whose first run was copied without its Entering Link 1 line.
        if not matched.group().startswith("Link1:") and not (
            g16_log_patterns.ORIENTATION_HEADER.search(file_content, starts[-1], start)
            or g16_log_patterns.ORIENTATION_RESULT.search(file_content, starts[-1], start)
        ):
            continue
        if start > starts[-1]:
            starts.append(start)

    return tuple(
        LocatedTextBlock(start, starts[index + 1] if index + 1 < len(starts) else len(file_content))
        for index, start in enumerate(starts)
    )


def locate_g16_section_frames(
    file_content: str,
    section: LocatedTextBlock,
) -> tuple[LocatedTextBlock, ...]:
    """Locate geometry frames within one Link1 section as exact source slices."""

    # Normal Link1 sections start on a line boundary. Search the original
    # buffer so locating geometries does not copy an entire job. A caller
    # supplying a partial first line still gets the original slice semantics.
    start, end = section.start_char, section.end_char
    if end > len(file_content):
        raise ValueError("located text block exceeds its source text")
    base = 0
    if start and file_content[start - 1] != "\n":
        file_content = section.text(file_content)
        base = start
    starts: list[int] = []
    input_end: int | None = None
    cursor = start - base
    while header := g16_log_patterns.ORIENTATION_HEADER.search(file_content, cursor, end - base):
        cursor = header.end()
        # The search starts at the first literal. Retain indentation in the raw frame.
        offset = header.start("leading")
        is_input = header.group("kind") == "Input"
        # Pair adjacent input and standard tables for a single geometry.
        # External jobs and force-only evaluations may have no SCF Done line.
        paired = (
            not is_input
            and input_end is not None
            and not g16_log_patterns.ORIENTATION_RESULT.search(file_content, input_end, offset)
        )
        if not paired:
            starts.append(base + offset if starts else start)
        input_end = cursor if is_input else None
    return tuple(
        LocatedTextBlock(start, starts[index + 1] if index + 1 < len(starts) else section.end_char)
        for index, start in enumerate(starts)
    )


__all__ = [
    "INPUT_ORIENTATION_MARKER",
    "LocatedTextBlock",
    "STANDARD_ORIENTATION_MARKER",
    "locate_g16_section_frames",
    "locate_g16_sections",
]
