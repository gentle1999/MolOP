"""Locate CP2K invocations and individual force evaluations in original offsets."""

from dataclasses import dataclass
from itertools import pairwise

from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.base_models.source import LocatedSourceSegment, LocatedTextBlock
from molop.io.codec_exceptions import FormatMismatchError, ParseError


_VERSION = MolOPPattern(content_pattern=r"^[ \t]*CP2K\| version string:", content_repeat=0)
_START = MolOPPattern(content_pattern=r"^[ *\t]*PROGRAM STARTED AT\b", content_repeat=0)
TOTAL_ENERGY = r"ENERGY\|[ \t]+Total[ \t]+FORCE_EVAL\b"
TOTAL_HEADER = MolOPPattern(content_pattern=rf"(?i)^[ \t]*{TOTAL_ENERGY}")
COORDINATES = r"(?:MODULE[ \t]+[\w-]+:[ \t]+)?ATOMIC[ \t]+COORDINATES[ \t]+IN\b"
_EVENT = MolOPPattern(
    content_pattern=rf"(?i)^[ \t]*(?:(?P<coords>{COORDINATES})|"
    r"(?P<start>SCF WAVEFUNCTION OPTIMIZATION|OPTIMIZATION STEP:|Reevaluating energy at|"
    rf"\*+ +SCF run |CELL\|[ \t]+Vector[ \t]+a[ \t])|(?P<energy>{TOTAL_ENERGY}))",
    content_repeat=0,
)


def check_output(text: str) -> None:
    if _VERSION.search(text) or TOTAL_HEADER.search(text):
        return
    if "GLOBAL| Run type" in text and "MODULE QUICKSTEP:" in text:
        return
    raise FormatMismatchError("Missing CP2K version or FORCE_EVAL output")


@dataclass(frozen=True, slots=True)
class CP2KRun(LocatedSourceSegment):
    unfinished: LocatedTextBlock | None


def _run(text: str, start: int, end: int) -> CP2KRun:
    # A convergence summary can follow the forces. Start the next block only
    # at a fresh evaluation. The first coordinates belong to the first energy.
    blocks = []
    begin = start
    evaluated = observed = False
    for marker in _EVENT.find_iter(text[start:end]) or ():
        if evaluated:
            boundary = start + marker.start()
            blocks.append(LocatedTextBlock(begin, boundary))
            begin = boundary
            observed = False
        evaluated = marker.lastgroup == "energy"
        observed = observed or evaluated or marker.lastgroup == "coords"
    # A job may fail in setup or start a new SCF cycle and never print a
    # result. Its status belongs to the run, not to an invented empty frame.
    unfinished = None
    if observed:
        blocks.append(LocatedTextBlock(begin, end))
    elif blocks:
        unfinished = LocatedTextBlock(begin, end)
        blocks[-1] = LocatedTextBlock(blocks[-1].start_char, end)
    return CP2KRun(LocatedTextBlock(start, end), tuple(blocks), unfinished)


def locate_runs(text: str) -> tuple[LocatedSourceSegment, ...]:
    starts = _START.find_matches(text)
    if len(starts) < 2:
        starts = _VERSION.find_matches(text)
    offsets = [0, *(m.start() for m in starts[1:]), len(text)]
    runs = tuple(_run(text, a, b) for a, b in pairwise(offsets))
    if not any(run.frames for run in runs):
        raise ParseError("No CP2K coordinates or FORCE_EVAL energy")
    return runs
