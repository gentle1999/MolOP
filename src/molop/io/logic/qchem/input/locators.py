"""Index section boundaries and batch jobs in one pass over Q-Chem headers."""

from dataclasses import dataclass

from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.base_models.source import LocatedSourceSegment, LocatedTextBlock
from molop.io.codec_exceptions import FormatMismatchError, ParseError
from molop.io.logic.qm.input_geometry import ChargeSpin
from molop.io.logic.qm.molecular_input import charge_spin


_MARKER = MolOPPattern(
    content_pattern=r"(?i)^[ \t]*(?:\$(?P<section>[a-z][\w-]*)|(?P<job>@@@)[^\n]*)",
    content_repeat=0,
)
_TERMINATOR = MolOPPattern(content_pattern=r"[ \t]*(?:[#!][^\n]*)?\r?$")
_START = MolOPPattern(content_pattern=r"(?i)^[ \t]*\$(?:rem|molecule)\b")
_FIRST = MolOPPattern(content_pattern=r"(?m)^[ \t]*(?P<line>[^!# \t\n\r][^!#\r\n]*)")


@dataclass(frozen=True, slots=True)
class QChemInputJob(LocatedSourceSegment):
    sections: dict[str, tuple[int, int]]
    inherited: ChargeSpin | None


def check_input(text: str) -> None:
    if "$" not in text or not (start := _START.search(text)):
        raise FormatMismatchError("Missing Q-Chem input sections")
    # Output banners precede the echoed deck. A leading $comment may itself
    # quote any of those strings, including the "User input:" label.
    header = _MARKER.search(text, 0, start.start())
    prefix = text[: header.start() if header else start.start()]
    if "Welcome to Q-Chem" in prefix or "User input:" in prefix or "Q-Chem, Inc." in prefix:
        raise FormatMismatchError("Q-Chem output contains an input echo")


def locate_jobs(text: str) -> tuple[QChemInputJob, ...]:
    jobs = []
    start = body = 0
    section = ""
    spans: dict[str, tuple[int, int]] = {}
    previous: ChargeSpin | None = None

    def finish(end: int) -> ChargeSpin | None:
        if "molecule" not in spans or "rem" not in spans:
            raise ParseError("Each Q-Chem job requires $molecule and $rem")
        span = LocatedTextBlock(start, end)
        jobs.append(QChemInputJob(span, (span,), spans, previous))
        # Only a bare READ can inherit a known charge and multiplicity. No
        # geometry is inferred from a preceding optimization's starting point.
        first = _FIRST.search(text, *spans["molecule"])
        line = first["line"].strip() if first else ""
        return previous if line.lower() == "read" else charge_spin(line)

    for marker in _MARKER.find_iter(text) or ():
        name = (marker["section"] or "").lower()
        if section:
            if name == "end":
                if not _TERMINATOR.match(text, marker.end()):
                    raise ParseError("Q-Chem $end must finish its own line")
                spans[section] = (body, marker.start())
                section = ""
            elif section != "comment" and (not name or name in {"rem", "molecule"}):
                raise ParseError(f"Unterminated Q-Chem ${section} section")
        elif name == "end":
            raise ParseError("Unexpected Q-Chem $end")
        elif name:
            if name.endswith("-") or (
                marker.end() < len(text) and text[marker.end()] not in " \t\r\n#!"
            ):
                raise ParseError(f"Invalid Q-Chem section header ${name}")
            if name in spans:
                raise ParseError(f"Duplicate Q-Chem ${name} section")
            section, body = name, marker.end()
        else:
            if not _TERMINATOR.match(text, marker.end("job")):
                raise ParseError("Q-Chem @@@ must separate jobs on its own line")
            previous = finish(marker.start())
            spans = {}
            start = marker.end()
    if section:
        raise ParseError(f"Missing $end for Q-Chem ${section}")
    finish(len(text))
    return tuple(jobs)
