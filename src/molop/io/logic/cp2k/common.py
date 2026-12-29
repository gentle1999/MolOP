"""Shared CP2K run metadata."""

from __future__ import annotations

from molop.io.base_models.DataClasses import QMTaskRequest
from molop.io.logic.qm.common import CommonQMFields


class CP2KFields(CommonQMFields):
    project_name: str | None = None
    run_type: str | None = None


def cp2k_task(run_type: str) -> QMTaskRequest:
    key = run_type.upper()
    task = {
        "ENERGY": "sp",
        "ENERGY_FORCE": "gradient",
        "GEO_OPT": "opt",
        "CELL_OPT": "opt",
        "MD": "md",
        "VIBRATIONAL_ANALYSIS": "freq",
    }.get(key, key.lower())
    return QMTaskRequest(
        task_type=task,
        source_keywords=[key],
        derivative_order={"sp": 0, "gradient": 1, "opt": 1, "freq": 2}.get(task),
    )
