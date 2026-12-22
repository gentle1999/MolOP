from typing import Any, cast

from pydantic import model_validator
from typing_extensions import Self


class QChemFields:
    @model_validator(mode="after")
    def _project_qchem_fields(self) -> Self:
        cast(Any, self).project_common_qm_fields()
        return self
