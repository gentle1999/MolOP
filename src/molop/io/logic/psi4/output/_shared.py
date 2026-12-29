"""Scalars and completion markers shared by Psi4 job and frame parsing."""

from math import isfinite
from typing import Any

from molop.io.base_models.DataClasses import Status
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.qm.numeric import NUMBER, number
from molop.unit import atom_ureg


LINE = r"(?<=^[ \t]*)"
REFERENCE = r"(?:R|U|RO|CU)(?:HF|KS)"
HARTREE_END = r"(?:[ \t]+(?i:\[Eh\]|Eh|Hartrees?|a\.u\.))?[ \t]*\r?$"
FINAL_SCF = MolOPPattern(
    content_pattern=LINE
    + rf"@(?P<label>(?:[\w-]+-)?{REFERENCE} Final Energy):[ \t]*(?P<value>{NUMBER})"
    + HARTREE_END,
    content_repeat=0,
)
EOM_STATE_ROW = (
    rf"EOM State +(?P<root>\d+) +{NUMBER} +{NUMBER} +(?P<excitation>{NUMBER}) +(?P<total>{NUMBER})"
)
EOM_CURRENT = MolOPPattern(
    content_pattern=LINE
    + rf"Putting into environment (?P<label>CURRENT ENERGY): +(?P<value>{NUMBER})[ \t]*$"
)
_SCF_FAILURE = MolOPPattern(
    content_pattern=r"(?i)(?:SCF (?:energy )?(?:failed to converge|did not converge|not converged)"
    r"|Could not converge SCF|SCFConvergenceError|Energy (?:and/or wave function )?did not converge)",
)
_WALL = MolOPPattern(
    content_pattern=r"Psi4 wall time for execution:\s*(?:(?P<days>\d+) days?, )?"
    r"(?P<hours>\d+):(?P<minutes>\d+):(?P<seconds>\d+(?:\.\d+)?)"
)
_TOTAL = MolOPPattern(
    content_pattern=rf"Total time:\s+user time\s*=\s*(?P<user>{NUMBER}) seconds[^\n]*"
    rf"\s+system time\s*=\s*(?P<system>{NUMBER}) seconds[^\n]*"
    rf"\s+total time\s*=\s*(?P<wall>{NUMBER}) seconds"
)


def job_status(text: str) -> Status:
    fields = {}
    if _SCF_FAILURE.search(text):
        fields["scf_converged"] = False
    elif (
        "Energy and wave function converged." in text
        or "Energy converged." in text
        or FINAL_SCF.search(text)
    ):
        fields["scf_converged"] = True
    if "*** Psi4 exiting successfully" in text:
        fields["normal_terminated"] = True
    elif "*** Psi4 encountered an error" in text or "PsiException:" in text:
        fields["normal_terminated"] = False
    return Status(**fields)


def timing(text: str) -> dict[str, Any]:
    """Module timers print cumulative totals. Only use the last total for a run."""
    fields: dict[str, Any] = {}
    # The reference subtask in a finite-difference batch has its own CPU
    # clock. Only a total following the outer results belongs to the driver.
    start = text.rfind("FiniteDifference Results") if "FiniteDifference Computations" in text else 0
    position = text.rfind("Total time:", start) if start >= 0 else -1
    if position >= 0 and (total := _TOTAL.match(text, position)):
        user, system, elapsed = (number(total[key]) for key in ("user", "system", "wall"))
        if user >= 0 and system >= 0 and isfinite(user + system):
            fields.update(cpu_time=(user + system) * atom_ureg.second, cpu_time_source="observed")
        if elapsed >= 0 and isfinite(elapsed):
            fields["wall_time"] = elapsed * atom_ureg.second
    if wall := _WALL.search(text):
        seconds = (
            int(wall["days"] or 0) * 86400
            + int(wall["hours"]) * 3600
            + int(wall["minutes"]) * 60
            + number(wall["seconds"])
        )
        if isfinite(seconds):
            fields["wall_time"] = seconds * atom_ureg.second
    return fields
