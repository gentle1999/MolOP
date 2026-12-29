"""Separate Mole builds, distinct SCF calls and optimizer steps by source offset."""

from collections.abc import Iterator
from dataclasses import dataclass
from itertools import pairwise
from math import isfinite

from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.base_models.source import LocatedSourceSegment, LocatedTextBlock
from molop.io.codec_exceptions import FormatMismatchError, ParseError
from molop.io.logic.pyscf.output._shared import FINAL_SCF
from molop.io.logic.qm.numeric import number


_ECHO = MolOPPattern(content_pattern=r"^#INFO: \*+ input file is [^\n]*")
_ECHO_END = MolOPPattern(
    content_pattern=r"#INFO: \*+ input file end \*+(?=\s*(?:System:|PySCF version|\[INPUT\]|\[CONFIG\]|\Z))"
)
_VERSION = r"^PySCF version[ \t]+"
_INPUT = r"^\[INPUT\] num\. atoms =[ \t]*(?P<count>\S*)"
_RUN = MolOPPattern(
    content_pattern=rf"(?P<echo>{_ECHO.content_pattern})|(?P<version>{_VERSION})|{_INPUT}",
    content_repeat=0,
)
_FOOTER = r"^(?:converged )?SCF energy ="
_NEW_GEOMETRY = r"^[ \t]*New[ \t]+geometry[ \t]*\r?$"
_UPDATE = MolOPPattern(content_pattern=_NEW_GEOMETRY)
_EVENT = MolOPPattern(
    content_pattern=r"^[ \t]*Geometry[ \t]+optimization[ \t]+cycle[ \t]+(?P<cycle>\d+)"
    r"|^(?P<criteria>> Convergence Criteria:)"
    rf"|(?P<update>{_NEW_GEOMETRY})"
    r"|(?P<flags>^(?:\*+ <class '[^'\n]+'> \*+[ \t]*\r?\n)?method = *\w+"
    r"|^\*+ 1 electron system \*+)"
    rf"|(?P<failed>^SCF not converged\.)|(?P<energy>{_FOOTER})",
    content_repeat=0,
)
_ATOMS = MolOPPattern(content_pattern=r"^\[INPUT\] Symbol +X +Y +Z[^\n]*\n")
_ROWS = MolOPPattern(
    content_pattern=r"(?:(?:\[INPUT\])?[ \t]*\d+[ \t]+\S+[ \t]+[^\n]*? AA +[^\n]+? Bohr[^\n]*(?:\n(?:[ \t]*\r?\n)?|\Z))+"
)


def check_pyscf_output(text: str) -> None:
    if "[INPUT] num. atoms =" in text and ("[INPUT] Mole.unit" in text or "PySCF version" in text):
        return
    if (
        "SCF energy =" in text
        and FINAL_SCF.search(text)
        and any(
            marker in text
            for marker in (
                "converged SCF energy =",
                "SCF not converged.",
                "pyscf.",
                "PySCF version",
                "**** MO energy ****",
            )
        )
    ):
        return
    raise FormatMismatchError("Missing PySCF Mole header or SCF result")


def output_start(text: str, start: int, end: int) -> int:
    """Skip the script printed by Mole.dump_input, including embedded log literals."""
    if text.find("#INFO:", start, end) < 0 or not (echo := _ECHO.search(text, start, end)):
        return start
    stop = _ECHO_END.search(text, echo.end(), end)
    return stop.end() if stop else end


@dataclass(frozen=True, slots=True)
class PySCFSegment(LocatedSourceSegment):
    header: LocatedTextBlock | None
    geometry: LocatedTextBlock | None
    optimization: bool


@dataclass(slots=True)
class _Evaluation:
    start: int
    geometry: LocatedTextBlock | None
    cycle: int = 0
    flags: bool = False
    energy: bool = False
    valid_energy: bool = False
    updated: bool = False

    def readable(self, count: int) -> bool:
        # Quiet solvers can print the energy without any geometry. Once a
        # geometry was announced, wait for all the advertised atom rows.
        return self.geometry is not None or (self.valid_energy and not count and not self.updated)


def _runs(text: str) -> Iterator[tuple[int, int, int]]:
    """Return run start, start after the echoed script, and atom count."""
    start = body = position = count = 0
    version = False
    while marker := _RUN.search(text, position):
        position = marker.end()
        # A quiet SCF calculation may precede a verbose Mole build in stdout.
        if (
            count
            or (version and not marker["count"])
            or (not version and FINAL_SCF.search(text, body, marker.start()))
        ):
            yield start, body, count
            start = body = marker.start()
            count, version = 0, False
        if marker["echo"]:
            stop = _ECHO_END.search(text, position)
            position = body = stop.end() if stop else len(text)
        elif marker["version"]:
            version = True
        else:
            if not marker["count"].isdecimal() or int(marker["count"]) < 1:
                raise ParseError("Invalid PySCF atom count")
            count = int(marker["count"])
    yield start, body, count


def _rows(text: str, start: int, count: int, end: int) -> LocatedTextBlock | None:
    rows = _ROWS.match(text, start)
    if rows and rows.end() <= end and (not count or text.count("Bohr", start, rows.end()) == count):
        return LocatedTextBlock(start, rows.end())
    return None


def updated_coordinates(text: str) -> str:
    """Use the coordinates of this cycle if the optimizer prints them."""
    if not (marker := _UPDATE.search(text)):
        return ""
    rows = _ROWS.match(text, marker.end() + 1)
    return rows.group() if rows else ""


def _jobs(text: str, start: int, body: int, count: int, end: int) -> Iterator[PySCFSegment]:
    table = _ATOMS.search(text, body, end)
    coords = _rows(text, table.end(), count, end) if table else None
    current = _Evaluation(start, coords)
    steps = [current]
    position = body
    header_end = end
    criteria = None
    while event := _EVENT.search(text, position, end):
        position = event.end()
        header_end = min(header_end, event.start())
        if event["criteria"]:
            criteria = event.start()
        elif event["cycle"]:
            if current.flags or current.energy or current.cycle:
                current = _Evaluation(criteria or event.start(), None)
                steps.append(current)
            criteria = None
            current.cycle = int(event["cycle"])
            current.geometry = None
        elif event["update"]:
            coords = _rows(text, position + 1, count, end)
            if current.flags or current.energy:
                current = _Evaluation(event.start(), coords)
                steps.append(current)
            current.geometry = coords
            current.updated = True
        elif event["failed"]:
            # PySCF reports nonconvergence on the line before the energy.
            if current.energy:
                current = _Evaluation(event.start(), current.geometry)
                steps.append(current)
        elif event["flags"] or event["energy"]:
            if current.energy or (current.flags and event["flags"]):
                current = _Evaluation(event.start(), current.geometry)
                steps.append(current)
            if event["flags"]:
                current.flags = True
            else:
                current.energy = True
                # An unfinished footer starts a new stage, but cannot supply
                # a geometry-free result on its own.
                result = FINAL_SCF.match(text, event.start())
                current.valid_energy = bool(result and isfinite(number(result["energy"])))
    header = LocatedTextBlock(body, header_end) if body < header_end else None
    frames: list[LocatedTextBlock] = []
    first = steps[0]
    for index, step in enumerate(steps):
        following = steps[index + 1] if index + 1 < len(steps) else None
        stop = following.start if following else end
        if step.readable(count):
            frames.append(LocatedTextBlock(step.start, stop))
        if (
            following
            and step.cycle
            and following.cycle > step.cycle
            and step.readable(count)
            and following.readable(count)
        ):
            continue
        yield PySCFSegment(
            segment=LocatedTextBlock(first.start, stop),
            frames=tuple(frames),
            header=header,
            geometry=first.geometry,
            optimization=bool(first.cycle),
        )
        if following:
            first = following
            frames = []


def locate_pyscf_jobs(text: str) -> tuple[LocatedSourceSegment, ...]:
    runs = [*_runs(text), (len(text), len(text), 0)]
    return tuple(
        job
        for (start, body, count), (end, _, _) in pairwise(runs)
        for job in _jobs(text, start, body, count, end)
    )
