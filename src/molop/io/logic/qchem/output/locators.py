"""Locate Q-Chem jobs and the geometries at which energies were evaluated."""

from collections.abc import Iterator
from itertools import pairwise

from molop.io.base_models.SearchPattern import MolOPMatch, MolOPPattern
from molop.io.base_models.source import LocatedSourceSegment, LocatedTextBlock
from molop.io.codec_exceptions import FormatMismatchError


_START = MolOPPattern(
    content_pattern=(
        r"(?i)^[ \t]*(?:(?P<run>(?:Running Job|User input:) +\d+ +of +\d+)\b"
        r"|(?P<welcome>Welcome to Q-Chem)\b|Q-Chem begins on\b)"
    ),
    content_repeat=0,
)
VERSION = MolOPPattern(
    content_pattern=r"(?i)^[ \t]*Q-Chem +(?P<version>\d+\.\d+(?:\.\d+)*)\b", content_repeat=0
)
ORIENTATION = MolOPPattern(
    content_pattern=(
        r"(?i)^[ \t]*Standard Nuclear Orientation[ \t]*"
        r"\((?P<units>Angstroms?|Bohrs?|a\.u\.)\)"
    ),
    content_repeat=0,
)
_DIFFERENCE = MolOPPattern(
    content_pattern=r"(?i)^[ \t#=*]*(?P<event>Starting|Finishing) finite difference calculation\b",
    content_repeat=0,
)


def check_qchem_output(text: str) -> None:
    if any(not marker.group("run") for marker in _START.find_iter(text) or ()) or VERSION.search(
        text
    ):
        return
    if ORIENTATION.search(text) and (
        "energy in the final basis set" in text or "Thank you very much for using Q-Chem" in text
    ):
        return
    raise FormatMismatchError("Missing Q-Chem output header or result markers")


def _job_starts(text: str) -> Iterator[int]:
    # Batch wrappers can print all three headers for the same job. A new
    # wrapper is significant even if the next job fails before its welcome.
    yield 0
    previous = 0
    for marker in _START.find_iter(text) or ():
        rank = 1 if marker.group("run") else 2 if marker.group("welcome") else 3
        if rank <= previous:
            yield marker.start()
        previous = rank


def _principal_ranges(text: str) -> Iterator[tuple[int, int]]:
    """Exclude displaced geometries and auxiliary SCFs, retaining the spectrum."""
    start: int | None = 0
    for event in _DIFFERENCE.find_iter(text) or ():
        if event.group("event").lower() == "starting":
            if start is not None:
                yield start, event.start()
            start = None
        else:
            start = event.end()
    if start is not None:
        yield start, len(text)


def principal_output(text: str) -> str:
    return "\n".join(text[start:end] for start, end in _principal_ranges(text))


def orientations(text: str) -> list[MolOPMatch]:
    """Keep evaluated and unfinished geometries, including repeated SCF attempts."""
    markers = ORIENTATION.find_matches(text)
    # LIBOPT3 prints the input before optimizer setup and prints the optimized
    # coordinates again after verification. Neither table starts a new step.
    if (
        len(markers) > 1
        and "STARTING GEOMETRY OPTIMIZER USING LIBOPT3"
        in text[markers[0].end() : markers[1].start()]
    ):
        markers.pop(0)
    if len(markers) > 1:
        before_last = text[markers[-2].end() : markers[-1].start()]
        if "OPTIMIZATION CONVERGED" in before_last and "Final energy is" in before_last:
            markers.pop()
    return markers


def locate_qchem_jobs(text: str) -> tuple[LocatedSourceSegment, ...]:
    jobs = []
    starts = [*_job_starts(text), len(text)]
    for begin, end in pairwise(starts):
        segment = LocatedTextBlock(begin, end)
        content = segment.text(text)
        # Optimization Cycle and the final Coordinates table repeat geometries
        # already printed in Standard Nuclear Orientation.
        positions = [
            begin + offset + match.start()
            for offset, stop in _principal_ranges(content)
            for match in orientations(content[offset:stop])
        ]
        if positions:
            positions[0] = begin
        frames = tuple(LocatedTextBlock(left, right) for left, right in pairwise([*positions, end]))
        jobs.append(LocatedSourceSegment(segment=segment, frames=frames))
    return tuple(jobs)
