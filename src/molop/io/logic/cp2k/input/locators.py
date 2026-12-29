"""Index the static section hierarchy without expanding CP2K input directives."""

from __future__ import annotations

from copy import deepcopy
from dataclasses import dataclass, field, replace
from shlex import shlex
from typing import Any

from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.base_models.source import LocatedSourceSegment, LocatedTextBlock
from molop.io.codec_exceptions import FormatMismatchError, ParseError
from molop.io.logic.cp2k.common import cp2k_task


_FORCE_EVAL = MolOPPattern(content_pattern=r"(?i)^[ \t]*&FORCE_EVAL(?=[\s!#,=]|\Z)")
_COORD_CONTROL = MolOPPattern(content_pattern=r"(?i)^\s*(?:&|(?:UNIT|SCALED)(?=[\s!#,=]|\Z))")
_OUTPUT = MolOPPattern(content_pattern=r"(?i)^[ \t]*(?:CP2K|GLOBAL)\|")
_ALIASES = {
    "WFN_OPT": "ENERGY",
    "WAVEFUNCTION_OPTIMIZATION": "ENERGY",
    "MOLECULAR_DYNAMICS": "MD",
    "GEOMETRY_OPTIMIZATION": "GEO_OPT",
    "NORMAL_MODES": "VIBRATIONAL_ANALYSIS",
}


def check_input(text: str) -> None:
    if not _FORCE_EVAL.search(text) or _OUTPUT.search(text):
        raise FormatMismatchError("Expected CP2K input with an &FORCE_EVAL section")


@dataclass(slots=True)
class Section:
    """Keep repeated keywords and child sections in source order."""

    name: str
    start: int = -1
    arguments: tuple[str, ...] = ()
    records: list[tuple[str, ...]] = field(default_factory=list)
    children: list[Section] = field(default_factory=list)

    def sections(self, name: str) -> list[Section]:
        return [child for child in self.children if child.name == name]

    def section(self, name: str, *, required: bool = False) -> Section:
        matches = self.sections(name)
        if len(matches) > 1:
            raise ParseError(f"Duplicate CP2K &{name} section in &{self.name}")
        if required and not matches:
            raise ParseError(f"Missing CP2K &{name} section in &{self.name}")
        return matches[0] if matches else Section(name)

    def values(self, *names: str) -> tuple[str, ...] | None:
        entries = [row[1:] for row in self.records if row[0].upper() in names]
        if len(entries) > 1:
            raise ParseError(f"Duplicate CP2K {names[0]} in &{self.name}")
        return entries[0] if entries else None

    def scalar(self, *names: str, default: str = "") -> str:
        entry = self.values(*names)
        if entry is None:
            return default
        if len(entry) != 1 or not entry[0]:
            raise ParseError(f"Expected one CP2K {names[0]} value in &{self.name}")
        return entry[0]

    def enabled(self, *names: str) -> bool:
        entry = self.values(*names)
        if entry is None:
            return False
        value = " ".join(entry).upper()
        if not entry or value in {"1", "T", ".T.", "TRUE", ".TRUE.", "Y", "YES", "ON"}:
            return True
        if value in {"0", "F", ".F.", "FALSE", ".FALSE.", "N", "NO", "OFF"}:
            return False
        raise ParseError(f"Invalid CP2K {names[0]} flag {value!r}")


@dataclass(frozen=True, slots=True)
class CP2KInputJob(LocatedSourceSegment):
    force_eval: Section
    project_name: str | None
    run_type: str
    shared: tuple[Section, ...]

    def controls(self) -> list[Section]:
        """Detach the input controls, keeping coordinates exclusively on the frame."""
        subsystem = self.force_eval.section("SUBSYS", required=True)
        coords = subsystem.section("COORD", required=True)
        # Keep the kind sequence and molecule tags even when only the
        # saved controls accompany a new set of Cartesian positions.
        records = []
        for row in coords.records:
            if row[0].upper() in {"UNIT", "SCALED"}:
                records.append(row)
            else:
                fields = tuple(row[0].split()) if len(row) == 1 else row
                records.append((fields[0], *fields[4:]))
        positions = replace(coords, records=records)
        updated = replace(
            subsystem, children=[positions if c is coords else c for c in subsystem.children]
        )
        evaluation = replace(
            self.force_eval,
            children=[updated if c is subsystem else c for c in self.force_eval.children],
        )
        return deepcopy(sorted([*self.shared, evaluation], key=lambda s: s.start))

    def metadata(self, structure_only: bool) -> dict[str, Any]:
        result: dict[str, Any] = {
            "qm_software": "CP2K",
            "qm_software_version": "Any",
            "project_name": self.project_name,
            "run_type": self.run_type,
        }
        if not structure_only:
            task = cp2k_task(_ALIASES.get(self.run_type, self.run_type))
            task.source_keywords = [self.run_type]
            result["task_requests"] = [task]
        return result


def _tokens(raw: str, line_number: int, *, coord: bool = False) -> list[str]:
    # CP2K treats commas and '=' like separators in keyword records. Inline
    # atom rows are raw text, and may carry tags containing the same characters.
    separators = ("=" in raw or "," in raw) and (not coord or bool(_COORD_CONTROL.match(raw)))
    if not separators and not any(c in raw for c in "\"'!#"):
        return raw.split()
    lexer = shlex(raw, posix=not separators, punctuation_chars="=," if separators else "")
    lexer.whitespace_split = True
    lexer.commenters = "!#"
    lexer.escape = ""
    try:
        tokens = list(lexer)
    except ValueError as exc:
        raise ParseError(f"Invalid CP2K quoting on line {line_number}") from exc
    if not separators:
        return tokens
    words = []
    after_separator = False
    for token in tokens:
        if token[0] in "=,":
            if len(token) != 1 or after_separator:
                raise ParseError(f"Missing CP2K value on line {line_number}")
            after_separator = True
            continue
        # Preserve quoted separators, including literal "=" and ",".
        words.append(token[1:-1] if token[0] in "\"'" else token)
        after_separator = False
    return words


def _sections(text: str) -> Section:
    root = Section("ROOT")
    stack = [root]
    offset = start = 0
    pending: list[str] | None = None
    for line_number, raw in enumerate(text.splitlines(keepends=True), 1):
        if pending is None:
            start = offset
        offset += len(raw)
        words = _tokens(raw, line_number, coord=stack[-1].name == "COORD")
        if not words:
            continue
        if any("\0" in token for token in words):
            raise ParseError(f"Null character in CP2K input on line {line_number}")
        if words[0].startswith("@") or any("$" in token for token in words):
            raise ParseError(f"Unresolved CP2K preprocessor directive on line {line_number}")
        if words[-1].endswith("\\"):
            words[-1] = words[-1][:-1]
            if pending is None:
                pending = []
            pending.extend(words if words[-1] else words[:-1])
            continue
        if pending is not None:
            words = pending + words
            pending = None
        key = words[0].upper()
        if not key.strip() or key == "&" or key.startswith("&&"):
            raise ParseError(f"Invalid CP2K section or keyword name on line {line_number}")
        if key == "&END":
            if (
                len(stack) == 1
                or len(words) > 2
                or (len(words) == 2 and words[1].upper() != stack[-1].name)
            ):
                raise ParseError(f"Mismatched CP2K &END on line {line_number}")
            stack.pop()
        elif key.startswith("&"):
            child = Section(key[1:], start, tuple(words[1:]))
            stack[-1].children.append(child)
            stack.append(child)
        elif len(stack) == 1:
            raise ParseError(f"Unexpected CP2K record outside a section on line {line_number}")
        else:
            stack[-1].records.append(tuple(words))
    if pending is not None:
        raise ParseError("Unterminated CP2K line continuation")
    if len(stack) != 1:
        raise ParseError(f"Unterminated CP2K &{stack[-1].name} section")
    return root


def locate_jobs(text: str) -> tuple[CP2KInputJob, ...]:
    root = _sections(text)
    if root.sections("EXT_RESTART"):
        raise ParseError("CP2K external restart geometry cannot be resolved from a single input")
    settings = root.section("GLOBAL")
    project = settings.scalar("PROJECT_NAME", "PROJECT") or None
    run_type = settings.scalar("RUN_TYPE", default="ENERGY_FORCE").upper()
    evaluations = root.sections("FORCE_EVAL")
    if not evaluations:
        raise ParseError("Missing top-level CP2K &FORCE_EVAL")
    shared = tuple(section for section in root.children if section.name != "FORCE_EVAL")
    jobs = []
    for i, section in enumerate(evaluations):
        start = section.start if i else 0
        stop = evaluations[i + 1].start if i + 1 < len(evaluations) else len(text)
        span = LocatedTextBlock(start, stop)
        jobs.append(CP2KInputJob(span, (span,), section, project, run_type, shared))
    return tuple(jobs)
