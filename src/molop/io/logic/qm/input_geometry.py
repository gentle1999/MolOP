"""Molecular input data that a plain list of real atoms cannot preserve."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any, Literal, cast

from pydantic import BaseModel, Field, model_validator
from typing_extensions import Self

from molop.io.base_models.ChemFileFrame import BaseQMInputFrame
from molop.io.logic.qm.common import CommonQMFields


Dialect = Literal["qcheminp", "psi4inp"]
ChargeSpin = tuple[int, int]


class InputCenter(BaseModel):
    label: str
    atomic_number: int
    is_ghost: bool = False
    # Coordinate tokens retain Z-matrix references, parameters and ghost positions.
    coordinates: tuple[str, ...] = ()

    @property
    def real(self) -> bool:
        return self.atomic_number > 0 and not self.is_ghost


class InputFragment(BaseModel):
    state: ChargeSpin | None = None
    centers: list[InputCenter] = Field(default_factory=list)


class InputGeometry(BaseModel):
    dialect: Dialect
    unit: Literal["angstrom", "bohr"] = "angstrom"
    state: ChargeSpin | None = None
    fragments: list[InputFragment] = Field(default_factory=list)
    variables: dict[str, float] = Field(default_factory=dict)
    directives: list[str] = Field(default_factory=list)
    # None is an inline geometry. An empty string means READ from scratch.
    read: str | None = None

    @property
    def requires_native_geometry(self) -> bool:
        return (
            self.read is not None
            or len(self.fragments) > 1
            or any(
                not atom.real or "@" in atom.label
                for part in self.fragments
                for atom in part.centers
            )
        )


class NativeInputFields(CommonQMFields):
    input_geometry: InputGeometry | None = None

    @model_validator(mode="after")
    def _save_input_projection(self) -> Self:
        frame = cast(BaseQMInputFrame, self)
        if frame._input_projection is None:
            frame._remember_input_projection()
        return self

    @classmethod
    def adapt_writer_payload(
        cls, data: dict[str, Any], *, geometry_edits: Mapping[str, Any] | None = None
    ) -> dict[str, Any]:
        # A writer receives its own copy. Never apply edits back to the source.
        native = data.get("input_geometry")
        if not native or not geometry_edits:
            return data
        if "charge" in geometry_edits or "multiplicity" in geometry_edits:
            # Materialize an omitted total only when the caller changed it.
            native["state"] = (data["charge"], data["multiplicity"])
        if "atoms" in geometry_edits:
            if InputGeometry.model_validate(native).requires_native_geometry:
                raise ValueError(
                    "Cannot change atom identities in a fragmented or special geometry"
                )
            native["fragments"] = []
            native["variables"] = {}
        elif "coords" in geometry_edits:
            if native["read"] is not None:
                raise ValueError("Cannot replace coordinates in a READ reference")
            for part in native["fragments"]:
                for atom in part["centers"]:
                    if not atom["atomic_number"] or atom["is_ghost"]:
                        raise ValueError("Cannot reposition a geometry with ghost or dummy centers")
                    atom["coordinates"] = ()
            native["variables"] = {}
        return data
