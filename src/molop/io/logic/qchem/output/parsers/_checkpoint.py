"""Identify Q-Chem model chemistry from its formatted checkpoint header."""

from typing import Any

from molop.io.logic.gaussian.fchk.output.parsers._fchk_records import FCHKHeader
from molop.io.logic.qchem.output.parsers._metadata import model_chemistry, tasks
from molop.io.logic.qm.parsers.CheckpointFileParser import CheckpointReader


def _describe(header: FCHKHeader) -> dict[str, Any]:
    return {
        "model_chemistry": model_chemistry(header.method, header.basis_set),
        "task_requests": tasks(header.job_type),
    }


QCHEM_CHECKPOINT = CheckpointReader("Q-Chem", "qchemfchk", _describe)
