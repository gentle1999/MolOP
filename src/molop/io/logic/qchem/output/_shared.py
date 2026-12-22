"""Numeric fields and result markers shared by file and frame parsing."""

from typing import Any

from molop.io.base_models.DataClasses import Status
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.unit import atom_ureg


NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?"
_SCF = MolOPPattern(
    content_pattern=(
        r"(?i)(?P<yes>Convergence criterion met\b|\bSCF converged\b)"
        r"|(?P<no>\bSCF (?:failed to converge|did not converge|not converged|convergence failure)"
        r"|\bSCF failed\b|Convergence criterion not met\b)"
    ),
    content_repeat=0,
)
_TERMINATION = MolOPPattern(
    content_pattern=(
        r"(?i)(?P<yes>Thank you very much for using Q-Chem\b)"
        r"|(?P<no>Q-Chem fatal error|fatal error occurred in Q-Chem|Q-Chem terminated abnormally)"
    ),
    content_repeat=0,
)
_TIMING = MolOPPattern(
    content_pattern=(
        rf"(?i)^[ \t]*Total job time:\s*(?P<wall>{NUMBER})\s*s\s*\(wall\),\s*"
        rf"(?P<cpu>{NUMBER})\s*s\s*\(cpu\)"
    )
)


def number(token: str) -> float:
    return float(token.replace("D", "E").replace("d", "e"))


def job_status(text: str) -> Status:
    fields = {}
    for key, pattern in (("scf_converged", _SCF), ("normal_terminated", _TERMINATION)):
        for match in pattern.find_iter(text) or ():
            fields[key] = bool(match.group("yes"))
    return Status(**fields)


def timing(text: str) -> dict[str, Any]:
    if match := _TIMING.search(text):
        return {
            "wall_time": number(match.group("wall")) * atom_ureg.second,
            "cpu_time": number(match.group("cpu")) * atom_ureg.second,
            "cpu_time_source": "observed",
        }
    return {}
