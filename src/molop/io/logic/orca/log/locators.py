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
    numbered_starts = [
        _line_start(file_content, matched.start())
        for matched in orca_log_patterns.JOB_NUMBER_LINE.find_matches(file_content)
        if int(matched.group("number")) > 1
    ]
    if numbered_starts:
        return [0, *numbered_starts]

    banner_matches = orca_log_patterns.BANNER.find_matches(file_content)
    return [
        0,
        *(
            _line_start(file_content, matched.start())
            for matched in banner_matches[1:]
            if matched.start() > 0
        ),
    ]


def locate_orca_jobs(file_content: str) -> tuple[LocatedTextBlock, ...]:
    """Locate independent ORCA jobs without rebuilding or copying their text."""

    if not file_content:
        return ()
    starts = list(dict.fromkeys(_job_starts(file_content)))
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
