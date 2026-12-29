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
        for match in header.find_matches(file_content)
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

    section_content = section.text(file_content)
    starts: list[int] = []
    input_end: int | None = None
    for header in g16_log_patterns.ORIENTATION_HEADER.find_matches(section_content):
        # The search starts at the first literal. Retain indentation in the raw frame.
        offset = header.start("leading")
        is_input = header.group("kind") == "Input"
        # Pair adjacent input and standard tables for a single geometry.
        # External jobs and force-only evaluations may have no SCF Done line.
        paired = (
            not is_input
            and input_end is not None
            and not g16_log_patterns.ORIENTATION_RESULT.search(section_content, input_end, offset)
        )
        if not paired:
            starts.append(section.start_char + (offset if starts else 0))
        input_end = header.end() if is_input else None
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
