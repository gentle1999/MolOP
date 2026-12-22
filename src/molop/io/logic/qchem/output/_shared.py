"""Numeric fields and result markers shared by file and frame parsing."""

from typing import Any

from molop.io.base_models.DataClasses import Status
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.unit import atom_ureg


NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?"
ELECTRONS = MolOPPattern(
    content_pattern=r"There are\s+(?P<a>\d+) alpha and\s+(?P<b>\d+) beta electrons"
)
# Status can follow iteration numbers and timings in the middle of a line.
# Fixed prefixes let the matcher skip the numerical tables entirely.
_SCF = (
    MolOPPattern(
        content_pattern=r"(?i)Convergence criterion (?P<failure>not )?met\b", content_repeat=0
    ),
    MolOPPattern(
        content_pattern=(
            r"(?i)\bSCF (?:converged\b|(?P<failure>failed\b|did not converge"
            r"|not converged|convergence failure))"
        ),
        content_repeat=0,
    ),
)
_TERMINATION = (
    MolOPPattern(content_pattern=r"(?i)Thank you very much for using Q-Chem\b", content_repeat=0),
    MolOPPattern(
        content_pattern=r"(?i)Q-Chem (?P<failure>fatal error|terminated abnormally)",
        content_repeat=0,
    ),
    MolOPPattern(
        content_pattern=r"(?i)(?P<failure>fatal error occurred in Q-Chem)", content_repeat=0
    ),
)
_TIMING = MolOPPattern(
    content_pattern=(
        rf"(?i)(?<=^[ \t]*)Total job time:\s*(?P<wall>{NUMBER})\s*s\s*\(wall\),\s*"
        rf"(?P<cpu>{NUMBER})\s*s\s*\(cpu\)"
    )
)


def number(token: str) -> float:
    return float(token.replace("D", "E").replace("d", "e"))


def job_status(text: str) -> Status:
    fields = {}
    for key, patterns in (("scf_converged", _SCF), ("normal_terminated", _TERMINATION)):
        position = -1
        for pattern in patterns:
            for match in pattern.find_iter(text) or ():
                if match.start() > position:
                    fields[key] = match.lastgroup != "failure"
                    position = match.start()
    return Status(**fields)


def timing(text: str) -> dict[str, Any]:
    if match := _TIMING.search(text):
        return {
            "wall_time": number(match.group("wall")) * atom_ureg.second,
            "cpu_time": number(match.group("cpu")) * atom_ureg.second,
            "cpu_time_source": "observed",
        }
    return {}
