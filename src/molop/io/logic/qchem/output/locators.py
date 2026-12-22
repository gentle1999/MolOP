"""Locate Q-Chem jobs and the geometries at which energies were evaluated."""

from bisect import bisect_left
from collections.abc import Iterator
from itertools import pairwise

from molop.io.base_models.SearchPattern import MolOPMatch, MolOPPattern
from molop.io.base_models.source import LocatedSourceSegment, LocatedTextBlock
from molop.io.codec_exceptions import FormatMismatchError
from molop.io.logic.qchem.output._shared import NUMBER


# Keep a fixed literal at the front of each search. The regex engine can
# skip straight to it before checking the beginning of the line.
_LINE = r"(?i)(?<=^[ \t]*)"
_WRAPPERS = tuple(
    (rank, MolOPPattern(content_pattern=_LINE + pattern, content_repeat=0))
    for rank, pattern in (
        (1, r"Running Job +\d+ +of +\d+\b"),
        (1, r"User input: +\d+ +of +\d+\b"),
        (2, r"Welcome to Q-Chem\b"),
        (3, r"Q-Chem begins on\b"),
    )
)
VERSION = MolOPPattern(
    content_pattern=r"(?i)^[ \t]*Q-Chem +(?P<version>\d+\.\d+(?:\.\d+)*)\b", content_repeat=0
)
ORIENTATION = MolOPPattern(
    content_pattern=(
        _LINE + r"Standard Nuclear Orientation[ \t]*"
        r"\((?P<units>Angstroms?|Bohrs?|a\.u\.)\)"
    ),
    content_repeat=0,
)
OPT_COORDS = MolOPPattern(
    content_pattern=_LINE + r"Coordinates[ \t]*\((?P<units>Angstroms?|Bohrs?|a\.u\.)\)[ \t]*\r?$"
)
SCAN_REPORT = MolOPPattern(
    content_pattern=(
        _LINE + rf"PES scan,?[ \t]+values?:[ \t]*(?P<values>{NUMBER}(?:[ \t]+{NUMBER})?)"
        rf"[ \t]+energy:[ \t]*(?P<energy>{NUMBER})[ \t]*\r?(?:\n|$)"
    ),
    content_repeat=0,
)
_DIFFERENCE = MolOPPattern(
    content_pattern=r"(?i)(?<=^[ \t#=*]*)(?P<event>Starting|Finishing) finite difference calculation\b",
    content_repeat=0,
)
_FINAL_HESSIAN = MolOPPattern(
    content_pattern=(
        r"(?i)^[ \t]*Final Hessian\.[ \t]*\r?\n"
        r"(?:[ \t]*\d[0-9EeDd+.\- \t]*\r?(?:\n|$))+"
    )
)


def check_qchem_output(text: str) -> None:
    if any(pattern.search(text) for rank, pattern in _WRAPPERS if rank > 1) or VERSION.search(text):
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
    headers = sorted(
        (marker.start(), rank)
        for rank, pattern in _WRAPPERS
        for marker in pattern.find_iter(text) or ()
    )
    for start, rank in headers:
        if rank <= previous:
            yield text.rfind("\n", 0, start) + 1
        previous = rank


def _principal_ranges(text: str) -> Iterator[tuple[int, int]]:
    """Exclude displaced geometries and auxiliary SCFs, retaining final results."""
    start = 0
    displaced: int | None = None
    for event in _DIFFERENCE.find_iter(text) or ():
        if event.group("event").lower() == "starting":
            if displaced is None:
                yield start, event.start()
            displaced = event.end()
        elif displaced is not None:
            # IDERIV prints the assembled Cartesian matrix before restoring
            # the reference geometry and closing the finite-difference block.
            if matrix := _FINAL_HESSIAN.search(text[displaced : event.start()]):
                yield displaced + matrix.start(), displaced + matrix.end()
            displaced = None
            start = event.end()
    if displaced is None:
        yield start, len(text)


def principal_output(text: str) -> str:
    return "\n".join(text[start:end] for start, end in _principal_ranges(text))


def orientations(text: str) -> list[MolOPMatch]:
    """Keep evaluated and unfinished geometries, including repeated SCF attempts."""
    markers = ORIENTATION.find_matches(text)
    if len(markers) < 2:
        return markers
    # LIBOPT3 repeats the input and output tables. A scan can run this
    # optimizer many times in one job and may start the next point directly.
    skip = set()
    if "STARTING GEOMETRY OPTIMIZER USING LIBOPT3" in text or "OPTIMIZATION CONVERGED" in text:
        for index, (previous, current) in enumerate(pairwise(markers)):
            left, right = previous.end(), current.start()
            if text.find("STARTING GEOMETRY OPTIMIZER USING LIBOPT3", left, right) >= 0:
                skip.add(index)
            if (
                text.find("OPTIMIZATION CONVERGED", left, right) >= 0
                and text.find("Final energy is", left, right) >= 0
                and not SCAN_REPORT.search(text[left:right])
            ):
                skip.add(index + 1)
    # Some RPATH drivers restore the starting TS to print the trajectory.
    # A restart in the other direction also prints the TS, with a new SCF.
    last = text[markers[-1].end() :]
    if (
        "summarize the reaction path" in last
        and "Starting direction for rxn path" not in last
        and "Reaction path following" not in last
        and "Convergence criterion met" not in last
    ):
        skip.add(len(markers) - 1)
    return [marker for index, marker in enumerate(markers) if index not in skip]


def frame_starts(text: str) -> list[int]:
    """Locate evaluations, including the reused geometry at a scan restart."""
    starts = [text.rfind("\n", 0, marker.start()) + 1 for marker in orientations(text)]
    restarts = []
    for report in SCAN_REPORT.find_iter(text) or ():
        following = bisect_left(starts, report.end())
        stop = starts[following] if following < len(starts) else len(text)
        # The first SCF of the next constrained optimization may only print
        # its geometry later, in the optimizer's Coordinates table.
        block = text[report.end() : stop]
        if "Optimization Cycle" in block and OPT_COORDS.search(block):
            restarts.append(report.end())
    return sorted(starts + restarts) if restarts else starts


def locate_qchem_jobs(text: str) -> tuple[LocatedSourceSegment, ...]:
    jobs = []
    starts = [*_job_starts(text), len(text)]
    for begin, end in pairwise(starts):
        segment = LocatedTextBlock(begin, end)
        content = segment.text(text)
        # Optimization Cycle and the final Coordinates table repeat geometries
        # already printed in Standard Nuclear Orientation.
        positions = [
            begin + offset + position
            for offset, stop in _principal_ranges(content)
            for position in frame_starts(content[offset:stop])
        ]
        if positions:
            positions[0] = begin
        frames = tuple(LocatedTextBlock(left, right) for left, right in pairwise([*positions, end]))
        jobs.append(LocatedSourceSegment(segment=segment, frames=frames))
    return tuple(jobs)
