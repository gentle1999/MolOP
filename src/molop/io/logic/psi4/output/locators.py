"""Locate Psi4 runs, driver calls and evaluated geometries in source offsets."""

from collections.abc import Iterator
from itertools import pairwise

from molop.io.base_models.SearchPattern import MolOPMatch, MolOPPattern
from molop.io.base_models.source import LocatedSourceSegment, LocatedTextBlock
from molop.io.codec_exceptions import FormatMismatchError, ParseError
from molop.io.logic.psi4.output._shared import LINE, REFERENCE


_BANNER = MolOPPattern(
    content_pattern=LINE + r"Psi4: An Open-Source Ab Initio Electronic Structure Package",
    content_repeat=0,
)
VERSION = MolOPPattern(content_pattern=LINE + r"Psi4 +(?P<version>\d+\.\d+[\w.+-]*)")
_INPUT = MolOPPattern(content_pattern=LINE + r"==> Input File <==\s+(?P<rule>-{20,})[ \t]*\r?\n")
SCF = MolOPPattern(content_pattern=LINE + r"SCF[ \t]*\r?$", content_repeat=0)
SCF_REFERENCE = MolOPPattern(content_pattern=LINE + rf"(?P<reference>{REFERENCE}) Reference\b")
_GEOMETRY_LINE = MolOPPattern(content_pattern=LINE + r"Geometry[ \t]*\(in\b[^\r\n]*")
GEOMETRY = MolOPPattern(
    content_pattern=LINE + r"Geometry[ \t]*\(in[ \t]+(?P<unit>Angstroms?|Bohrs?)[ \t]*\),"
    r"[ \t]*charge[ \t]*=[ \t]*(?P<charge>[+-]?[0-9]+)[ \t]*,"
    r"[ \t]*multiplicity[ \t]*=[ \t]*(?P<mult>[0-9]+)[ \t]*:[ \t]*\r?$"
)
_COLUMNS = MolOPPattern(
    content_pattern=r"\s+Center\s+X\s+Y\s+Z(?P<mass>[ \t]+Mass)?[ \t]*\r?\n[ \t-]+\r?\n"
)
_BLANK = MolOPPattern(content_pattern=r"\r?\n[ \t]*\r?\n")
_DISPLACEMENT = MolOPPattern(
    content_pattern=r"// +Loading displacement +(?P<index>\d+) of (?P<count>\d+) +//",
    content_repeat=0,
)
_DRIVER = MolOPPattern(
    content_pattern=LINE + r"(?:(?:gradient|hessian)\(\) will perform |FINDIF[ \t]*\r?$)",
    content_repeat=0,
)


def geometry_table(
    text: str, start: int = 0, end: int | None = None
) -> tuple[MolOPMatch, MolOPMatch, MolOPMatch] | None:
    """Require a complete table before assigning an evaluation a source frame."""
    line = _GEOMETRY_LINE.search(text, start, end)
    if (
        line
        and (header := _COLUMNS.match(text, line.end()))
        and (stop := _BLANK.search(text, header.end(), end))
    ):
        # The optimizer can print another copy later. A corrupt SCF header
        # cannot be replaced by that copy or by the next step's geometry.
        marker = GEOMETRY.match(text, line.start())
        if not marker or int(marker["mult"]) < 1:
            raise ParseError("Invalid Psi4 geometry units, charge or multiplicity")
        return marker, header, stop
    return None


def check_psi4_output(text: str) -> None:
    # PsiAPI can write directly to a file without the Psithon banner.
    if (
        _BANNER.search(text)
        or "Psi4 started on:" in text
        or ("==> Geometry <==" in text and SCF_REFERENCE.search(text) and GEOMETRY.search(text))
    ):
        return
    raise FormatMismatchError("Missing Psi4 run header or SCF geometry")


def input_bounds(text: str, offset: int = 0, limit: int | None = None) -> tuple[int, int]:
    """Skip the echoed script even when a string in it resembles a result."""
    if text.find("==> Input File <==", offset, limit) >= 0 and (
        marker := _INPUT.search(text, offset, limit)
    ):
        start = marker.end()
        end = text.find("\n" + marker["rule"], start - 1)
        return start, len(text) if end < 0 else end + 1 + len(marker["rule"])
    return 0, 0


def _reference_ranges(text: str, start: int) -> Iterator[tuple[int, int]]:
    """Exclude nested Psi4 banners and all displaced QCSchema subtasks.

    Newer FINDIF runs the reference first. Its own stop time is not the
    enclosing driver's stop time. A truncated batch may have no Results.
    """
    while (opening := text.find("FiniteDifference Computations", start)) >= 0:
        yield start, opening + len("FiniteDifference Computations")
        close = text.find("FiniteDifference Results", opening)
        if close < 0:
            close = len(text)
        failure = text.find("*** Psi4 encountered an error", opening, close)
        if failure >= 0:
            close = failure
        # If the reference fails before SCF, a following displacement
        # must never be mistaken for the reference.
        reference = _BANNER.search(text, opening, close)
        nested = _BANNER.search(text, reference.end(), close) if reference else None
        close_reference = nested.start() if nested else close
        if title := SCF.search(text, opening, close_reference):
            stop = text.find("Psi4 stopped on:", title.end(), close_reference)
            if stop >= 0:
                close_reference = min(close_reference, stop)
            basis = text.rfind("=> Libint2 <=", opening, title.start())
            yield (basis if basis >= 0 else title.start()), close_reference
        start = close
    if start < len(text):
        yield start, len(text)


def _scf_titles(text: str, start: int) -> Iterator[MolOPMatch]:
    if text.find("FiniteDifference Computations", start) < 0:
        yield from SCF.find_iter(text) or ()
        return
    for begin, end in _reference_ranges(text, start):
        while match := SCF.search(text, begin, end):
            yield match
            begin = match.end()


def principal_output(text: str) -> str:
    """Keep reference properties and the driver's own summary and status."""
    _, start = input_bounds(text)
    if text.find("FiniteDifference Computations", start) >= 0:
        text = "\n".join(text[begin:end] for begin, end in _reference_ranges(text, start))
        start = 0
    # Older FINDIF prints the reference last. Never use an incomplete displacement.
    last = text.rfind("Loading displacement", start)
    if last >= 0 and (marker := _DISPLACEMENT.search(text, text.rfind("\n", start, last) + 1)):
        if marker["index"] != marker["count"]:
            return ""
        start = marker.end()
    if (guess := text.find("Guess SCF,", start)) >= 0:
        # A cast-up guess has its own geometry, levels and final energy.
        preliminary = SCF.search(text, guess)
        target = SCF.search(text, preliminary.end()) if preliminary else None
        if not target:
            return ""
        start = target.start()
    projection = text.find("Based on options and gradient", start)
    if projection >= 0 and SCF.search(text, projection):
        # A preceding gradient fixes the projection. Use only the second
        # SCF's energies, properties and status, even if it is interrupted.
        gradient = text.rfind("-Total Gradient:", start, projection)
        end = text.find("\n\n", gradient, projection) if gradient >= 0 else -1
        prelude = text[gradient:end] + "\n" if end >= 0 else ""
        # The repeated SCF can stop partway through printing the same geometry.
        if not geometry_table(text, projection) and (
            initial := geometry_table(text, start, projection)
        ):
            prelude = text[initial[0].start() : initial[2].end()] + prelude
        return prelude + text[projection:]
    return text[start:]


def _evaluations(text: str) -> Iterator[tuple[int, int]]:
    """Return driver start and SCF title, excluding displacement calculations."""
    _, start = input_bounds(text)
    previous = start
    displaced = False
    for title in _scf_titles(text, start):
        pos = title.start()
        if pos < start:
            continue
        displacement = _DISPLACEMENT.search(text, previous, pos)
        if displacement:
            displaced = displacement["index"] != displacement["count"]
        if displaced or text.find("Guess SCF,", previous, pos) >= 0:
            previous = pos
            continue
        # frequency() can evaluate a gradient to choose the projection
        # before repeating the SCF at the same geometry for the Hessian.
        if text.find("Based on options and gradient", start, pos) >= 0:
            start = previous = title.end()
            continue
        driver = _DRIVER.search(text, start, pos)
        begin = driver.start() if driver else text.rfind("*** tstart()", start, pos)
        scratch = text.rfind("Scratch directory:", start, begin if begin >= 0 else pos)
        if scratch >= 0:
            begin = scratch
        if begin < 0:
            begin = pos
        yield text.rfind("\n", 0, begin) + 1, pos
        start = previous = title.end()


def _continues_optimization(text: str, start: int, end: int) -> bool:
    return (
        (
            text.find("==> Convergence Check <==", start, end) >= 0
            or text.find("OPTKING ", start, end) >= 0
        )
        and text.find("Optimization is complete", start, end) < 0
        and text.find("Final optimized geometry", start, end) < 0
        and text.find("Could not converge geometry optimization", start, end) < 0
    )


def _run_jobs(text: str, offset: int) -> Iterator[LocatedSourceSegment]:
    evaluations = list(_evaluations(text))
    if not evaluations:
        output = principal_output(text)
        segment = LocatedTextBlock(offset, offset + len(text))
        lone = (segment,) if geometry_table(output) else ()
        yield LocatedSourceSegment(segment=segment, frames=lone)
        return
    # A later driver may fail in setup, before it prints a new SCF table.
    tail = text.rfind("Scratch directory:", evaluations[-1][1])
    if (
        tail >= 0
        and text.find("Traceback (most recent call last):", tail) >= 0
        and text.find("FiniteDifference Computations", evaluations[-1][0], tail) < 0
    ):
        evaluations.append((tail, tail))
    frames: list[LocatedTextBlock] = []
    job = offset
    previous_state = None
    for index, (begin, title) in enumerate(evaluations):
        following = index + 1 < len(evaluations)
        end = evaluations[index + 1][0] if following else len(text)
        geometry = geometry_table(text, title, end)
        state = (int(geometry[0]["charge"]), int(geometry[0]["mult"])) if geometry else None
        if frames and state != previous_state:
            # Charge and multiplicity are shared by an optimization segment.
            # Start a new one on a state change or an incomplete next step.
            yield LocatedSourceSegment(
                segment=LocatedTextBlock(job, offset + begin), frames=tuple(frames)
            )
            frames = []
            job = offset + begin
        previous_state = state
        if geometry is not None:
            frames.append(LocatedTextBlock(offset + begin if index else offset, offset + end))
        if geometry and following and _continues_optimization(text, title, end):
            continue
        yield LocatedSourceSegment(
            segment=LocatedTextBlock(job, offset + end), frames=tuple(frames)
        )
        frames = []
        job = offset + end


def _run_banners(text: str) -> Iterator[int]:
    previous = 0
    for banner in _BANNER.find_iter(text) or ():
        pos = banner.start()
        if pos < previous:
            continue
        _, end = input_bounds(text, previous, pos)
        previous = max(pos, end)
        if pos >= end:
            yield pos


def locate_psi4_jobs(text: str) -> tuple[LocatedSourceSegment, ...]:
    banners = list(_run_banners(text))
    if "FiniteDifference Computations" in text:
        # An interrupted batch has no Results delimiter. A new Psithon run
        # still starts a fresh job, even after such an interruption.
        banners = [
            begin
            for begin, end in pairwise([*banners, len(text)])
            if text.find("==> Input QCSchema <==", begin, end) < 0
        ]
    starts = [0, *(text.rfind("\n", 0, pos) + 1 for pos in banners[1:]), len(text)]
    return tuple(
        job for start, end in pairwise(starts) for job in _run_jobs(text[start:end], start)
    )
