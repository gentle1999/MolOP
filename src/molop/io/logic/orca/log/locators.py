"""Exact source locators for ORCA jobs and coordinate-bearing frames.

Basis: ORCA-INPUT and fixture JOB NUMBER/banner/coordinate anchors, documented
in ``docs/en/reference/formats/orcaout.md``. Exact slice
boundaries and fallback ordering are MolOP policies, not manual guarantees.
"""

from molop.io.base_models.source import LocatedTextBlock
from molop.io.logic.orca.log.parsers._orca_log_patterns import orca_log_patterns


def _line_start(text: str, position: int) -> int:
    return text.rfind("\n", 0, position) + 1


def _job_starts(file_content: str) -> list[int]:
    numbered = {
        _line_start(file_content, matched.start()): int(matched.group("number"))
        for matched in orca_log_patterns.JOB_NUMBER_LINE.find_matches(file_content)
    }
    banners = {
        _line_start(file_content, match.start())
        for match in orca_log_patterns.BANNER.find_matches(file_content)
    }
    starts = [0]
    seen_banner = False
    for start in sorted(numbered.keys() | banners):
        # The first banner and JOB NUMBER 1 normally belong to the preamble.
        # A prior coordinate table or termination identifies a preceding run
        # even if that run's banner was omitted from a concatenated file.
        if start > 0 and (
            numbered.get(start, 0) > 1
            or (start in banners and seen_banner)
            or orca_log_patterns.COORD_HEADER.search(file_content, starts[-1], start)
            or orca_log_patterns.TERMINATION.search(file_content, starts[-1], start)
        ):
            starts.append(start)
            seen_banner = False
        if start in banners:
            seen_banner = True
    return starts


def locate_orca_jobs(file_content: str) -> tuple[LocatedTextBlock, ...]:
    """Locate independent ORCA jobs without rebuilding or copying their text."""

    if not file_content:
        return ()
    starts = _job_starts(file_content)
    return tuple(
        LocatedTextBlock(start, starts[index + 1] if index + 1 < len(starts) else len(file_content))
        for index, start in enumerate(starts)
    )


def locate_orca_job_frames(
    file_content: str,
    job: LocatedTextBlock,
) -> tuple[LocatedTextBlock, ...]:
    """Locate the exact parser blocks associated with ORCA coordinate prints."""

    job_content = job.text(file_content)
    matches = orca_log_patterns.COORD_HEADER.find_matches(job_content)
    if not matches:
        return ()
    starts = [0, *(header.start("rule") for header in matches[1:]), len(job_content)]
    frames = []
    for i, header in enumerate(matches):
        end = starts[i + 1]
        # Stay within this printout. A later complete table cannot supply
        # coordinates for an empty one, even when only the last frame is read.
        if orca_log_patterns.COORD_ROW.search(job_content, header.end(), end):
            frames.append(LocatedTextBlock(job.start_char + starts[i], job.start_char + end))
    return tuple(frames)


__all__ = ["locate_orca_job_frames", "locate_orca_jobs"]
