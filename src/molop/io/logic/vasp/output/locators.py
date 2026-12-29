"""Keep each OUTCAR force table with its electronic loop and ionic energy summary."""

from __future__ import annotations

from dataclasses import dataclass
from itertools import pairwise

from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.base_models.source import LocatedSourceSegment, LocatedTextBlock
from molop.io.codec_exceptions import FormatMismatchError


VERSION = MolOPPattern(
    content_pattern=r"(?i)^[ \t]*vasp\.(?P<version>[0-9]+(?:\.[0-9]+)+)",
    content_repeat=0,
)
COUNTS = MolOPPattern(
    content_pattern=r"(?i)(?<=^[ \t]*)ions[ \t]+per[ \t]+type[ \t]*=(?P<counts>[^\n]*)",
    content_repeat=0,
)
POSITION = MolOPPattern(
    content_pattern=r"(?i)^[ \t]*POSITION[ \t]+TOTAL-FORCE\b[ \t]*(?P<label>[^\n]*)"
)
INITIAL = MolOPPattern(
    content_pattern=r"(?i)^[ \t]*position of ions in (?P<mode>cartesian|fractional) coordinates(?P<label>[^\n]*)",
    content_repeat=0,
)
LATTICE = MolOPPattern(
    content_pattern=r"(?i)^[ \t]*direct[ \t]+lattice[ \t]+vectors\b[ \t]*"
    r"(?P<unit>\([^\r\n)]*\)|\[[^\r\n\]]*\])?[^\n]*",
    content_repeat=0,
)
ITERATION = MolOPPattern(content_pattern=r"(?i)^[ \t-]*Iteration[ \t]+[0-9*]+[ \t]*\(")
# Some NWRITE settings omit the electronic iterations. In that case, the
# stress, lattice and Fermi level still precede the next POSITION table.
_NEXT = MolOPPattern(
    content_pattern=r"(?i)^[ \t-]*(?:Iteration[ \t]+[0-9*]+[ \t]*\(|E-fermi[ \t]*:|"
    r"EDIFF[ \t]+(?:is|was)[ \t]+(?:not[ \t]+)?reached\b|"
    r"electronic self-consistency was not achieved\b|"
    r"aborting loop\b|FORCE on cell\b|in[ \t]+kB\b|direct[ \t]+lattice[ \t]+vectors\b|"
    r"(?P<total>free[ \t]+energy[ \t]+TOTEN[ \t]*=))"
)


def ionic_step_end(text: str, after_position: int, stop: int) -> int:
    """Exclude the next electronic loop, even if it never prints a force table."""
    # Only the first TOTEN following POSITION is the ionic free energy.
    # Subsequent electronic iterations can print TOTEN before E-fermi even
    # when their Iteration lines have been omitted.
    seen_total = False
    while marker := _NEXT.search(text, after_position, stop):
        if seen_total or not marker["total"]:
            return marker.start()
        seen_total = True
        after_position = marker.end()
    return stop


def check_outcar(text: str) -> None:
    if VERSION.search(text, 0, 8192):
        return
    if COUNTS.search(text) and (POSITION.search(text) or INITIAL.search(text)):
        return
    raise FormatMismatchError("Missing VASP OUTCAR banner or ionic records")


@dataclass(frozen=True, slots=True)
class OutcarSegment(LocatedSourceSegment):
    header: LocatedTextBlock
    inherited_cell: LocatedTextBlock | None


def _segment(text: str, start: int, end: int) -> OutcarSegment:
    segment = LocatedTextBlock(start, end)
    position = POSITION.search(text, start, end)
    if position is None and not INITIAL.search(text, start, end):
        # A restarted calculation can fail during setup. Keep its own
        # status without assigning the preceding job's results to it.
        return OutcarSegment(segment=segment, frames=(), header=segment, inherited_cell=None)
    header_end = position.start() if position else end
    if iteration := ITERATION.search(text, start, header_end):
        header_end = iteration.start()
    header = LocatedTextBlock(start, header_end) if header_end > start else segment
    starts = [start]
    while position and (following := POSITION.search(text, position.end(), end)):
        starts.append(ionic_step_end(text, position.end(), following.start()))
        position = following
    # A fixed lattice may have been printed only on a skipped step. Keep
    # its exact range so that only_last_frame can skip the earlier tables.
    inherited = None
    if len(starts) > 1 and position and not LATTICE.search(text, starts[-1], position.start()):
        cursor = start
        latest = None
        while cell := LATTICE.search(text, cursor, starts[-1]):
            latest = cell
            cursor = cell.end()
        if latest:
            for _ in range(4):  # end of heading and three direct lattice vectors
                cursor = text.find("\n", cursor, starts[-1]) + 1 or starts[-1]
            inherited = LocatedTextBlock(latest.start(), cursor)
    return OutcarSegment(
        segment=segment,
        frames=tuple(LocatedTextBlock(a, b) for a, b in pairwise([*starts, end])),
        header=header,
        inherited_cell=inherited,
    )


def locate_outcar(text: str) -> tuple[LocatedSourceSegment, ...]:
    versions = [m.start() for m in VERSION.find_iter(text) or ()]
    # A first job copied without its banner can still contain complete
    # ionic records. Its successor must start a fresh calculation.
    if versions and not (
        COUNTS.search(text, 0, versions[0])
        and (POSITION.search(text, 0, versions[0]) or INITIAL.search(text, 0, versions[0]))
    ):
        versions.pop(0)
    starts = [0, *versions, len(text)]
    segments = tuple(_segment(text, start, end) for start, end in pairwise(starts))
    if not any(segment.frames for segment in segments):
        raise ValueError("VASP OUTCAR contains no ionic coordinates")
    return segments
