"""Numeric and termination records common to file and ionic-step parsing."""

from __future__ import annotations

from typing import Any

from molop.io.base_models.DataClasses import Status
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.qm.derivatives import finite_number
from molop.io.logic.qm.numeric import NUMBER
from molop.unit import atom_ureg


_VALUES = MolOPPattern(
    content_pattern=rf"(?:[ \t]+|(?=[+-])|^)(?P<value>{NUMBER})", content_repeat=0
)
_SCF = MolOPPattern(
    content_pattern=r"(?i)\bEDIFF[ \t]+(?:is|was)[ \t]+(?P<negated>not[ \t]+)?reached\b"
    r"|(?P<failed>electronic self-consistency was not achieved)",
    content_repeat=0,
)
_FAILURE = MolOPPattern(
    content_pattern=r"(?i)VERY BAD NEWS|I REFUSE TO CONTINUE|ZBRENT: fatal error|"
    r"internal error in subroutine|ERROR:.*?aborting|ERROR (?:FEXCP|EDDDAV|EDDRMM)\b"
)
_FOOTER = MolOPPattern(
    content_pattern=r"(?i)^[ \t]*General timing and accounting informations? for this job"
)
_TIMING = MolOPPattern(
    content_pattern=r"(?i)^[ \t]*(?P<label>Total CPU time used|Elapsed time) +\(sec\)\s*:"
    rf"[ \t]*(?P<seconds>{NUMBER})[ \t]*$",
    content_repeat=0,
)


def row_values(line: str, *, count: int, label: str, prefix: bool = False) -> list[float]:
    """Accept touching negative fields, never skip malformed table entries."""
    row = line.strip()
    fields = row.split()
    if len(fields) == count or (prefix and len(fields) >= count):
        try:
            return [finite_number(token) for token in fields[:count]]
        except ValueError:
            pass
    values = []
    cursor = 0
    for item in _VALUES.find_iter(row) or ():
        if item.start() != cursor:
            break
        cursor = item.end()
        values.append(finite_number(item["value"]))
        if len(values) == count:
            if cursor == len(row) or (prefix and row[cursor] in " \t+-*"):
                return values
            break
    raise ValueError(f"Invalid or incomplete VASP {label} row {line!r}")


def job_status(text: str) -> Status:
    terminated = None
    if _FAILURE.search(text):
        terminated = False
    elif _FOOTER.search(text):
        terminated = True
    scf = None
    for item in _SCF.find_iter(text) or ():
        scf = not (item["negated"] or item["failed"])
    return Status(scf_converged=scf, normal_terminated=terminated)


def timings(text: str) -> dict[str, Any]:
    fields: dict[str, Any] = {}
    for item in _TIMING.find_iter(text) or ():
        seconds = finite_number(item["seconds"]) * atom_ureg.second
        if item["label"].lower().startswith("total"):
            fields.update(cpu_time=seconds, cpu_time_source="observed")
        else:
            fields["wall_time"] = seconds
    return fields
