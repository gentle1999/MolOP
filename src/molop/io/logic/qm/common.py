from typing import Any, cast

from pydantic import model_validator
from typing_extensions import Self


class CommonQMFields:
    """Expose legacy fields for results already using the shared QM model."""

    @model_validator(mode="after")
    def _project_qm_fields(self) -> Self:
        cast(Any, self).project_common_qm_fields()
        return self


class QMFrameRoles:
    def _source_frame_role(self, frame: Any, *, frame_index: int, frame_count: int) -> str:
        if frame_count == 1 and any(t.task_type == "sp" for t in frame.task_requests):
            return "single_point"
        if frame_index == frame_count - 1:
            return "terminal"
        return "initial" if frame_index == 0 else "intermediate"
