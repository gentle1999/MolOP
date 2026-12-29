"""Molecular input data that a plain list of real atoms cannot preserve."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any, Literal, cast

from pydantic import BaseModel, Field, PrivateAttr, ValidationInfo, field_validator, model_validator
from typing_extensions import Self

from molop.io.base_models.ChemFileFrame import BaseQMInputFrame
from molop.io.codecs._shared.export_diagnostics import StoredFields, has_items
from molop.io.codecs.writer_requirements import STATE, WriterMode
from molop.io.logic.qm._writer_data import (
    InputSource,
    MolecularInputFrameMixin,
    prepare_input_state,
)
from molop.io.logic.qm.common import CommonQMFields


Dialect = str
ChargeSpin = tuple[int, int]


def _dialect_schema(schema: dict[str, Any]) -> None:
    from molop.io.codecs.input_sources import INPUT_SOURCES

    syntaxes = (s for s in INPUT_SOURCES if isinstance(s, GeometrySyntax))
    schema["enum"] = [s.format_id for s in sorted(syntaxes, key=lambda s: s.schema_order)]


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
    _use_edited_positions: bool = PrivateAttr(default=False)
    dialect: Dialect = Field(strict=True, json_schema_extra=_dialect_schema)
    unit: Literal["angstrom", "bohr"] = "angstrom"
    state: ChargeSpin | None = None
    fragments: list[InputFragment] = Field(default_factory=list)
    variables: dict[str, float] = Field(default_factory=dict)
    directives: list[str] = Field(default_factory=list)
    # None means inline. A non-None string denotes a native reference.
    read: str | None = None

    def __setstate__(self, state: dict[str, Any]) -> None:
        # Pickles from before the writer projection had no private fields.
        if state.get("__pydantic_private__") is None:
            state["__pydantic_private__"] = {"_use_edited_positions": False}
        super().__setstate__(state)

    @field_validator("dialect")
    @classmethod
    def _known_syntax(cls, value: str) -> str:
        geometry_syntax(value)
        return value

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


class GeometrySyntax(InputSource):
    """Operations for a native molecule block with optional fragments and variables."""

    schema_order = 0
    reference_label = "external molecular reference"
    implicit_fragment_state = False
    mixed_coordinates = False

    def directive(self, geometry: InputGeometry, part: InputFragment, line: str) -> bool:
        return False

    def parameter_name(self, token: str) -> str:
        return token

    def builtin_value(self, name: str) -> float | None:
        return None

    def validate_inline(self, geometry: InputGeometry) -> None:
        """Apply any additional requirements for an inline molecule."""

    def effective_state(
        self, geometry: InputGeometry, inherited: ChargeSpin | None
    ) -> ChargeSpin | None:
        return geometry.state

    def requires_state(self, geometry: InputGeometry, options: Mapping[str, Any]) -> bool:
        return geometry.state is None and not self.implicit_fragment_state

    def native_paths(self, source: StoredFields, geometry: Any, state: set[str]) -> frozenset[str]:
        if type(geometry) is InputGeometry:
            # Even when overridden, a supplied pair must still unpack as a pair.
            pair = geometry.state
            if pair is not None and (not isinstance(pair, (tuple, list)) or len(pair) != 2):
                return frozenset({self.geometry_field})
            if (
                geometry.dialect != self.format_id
                and has_items(getattr(source, "atoms", None))
                and has_items(getattr(source, "coords", None))
                and all(
                    name in state or getattr(source, name, None) is not None
                    for name in STATE.attributes
                )
            ):
                # With complete Cartesian input, the other dialect only supplies
                # the special-center checks already in request_geometry_paths.
                return frozenset()
        return super().native_paths(source, geometry, state)

    def prepare_state(
        self, data: dict[str, Any], options: dict[str, Any], edits: dict[str, Any], mode: WriterMode
    ) -> None:
        native: bool | None = None
        if raw := data.get("input_geometry"):
            geometry = InputGeometry.model_validate(raw)
            if geometry.read is not None or geometry.fragments:
                native = geometry_syntax(geometry.dialect).requires_state(geometry, options)
            elif (
                geometry.state is not None and data.get("atoms") and data.get("coords") is not None
            ):
                native = False
        prepare_input_state(data, options, edits, mode=mode, native=native)

    def render_reference(self, path: str, state: ChargeSpin | None) -> str:
        raise ValueError("This molecule syntax does not support external references")

    def output_unit(self, geometry: InputGeometry, bohr: bool) -> str:
        return geometry.unit

    def trailing_directives(self, geometry: InputGeometry) -> list[str]:
        return []


def geometry_syntax(dialect: str) -> GeometrySyntax:
    """Resolve a serialized record through the same syntax used by its codec."""
    from molop.io.codecs.input_sources import INPUT_SOURCES

    for source in INPUT_SOURCES:
        if source.format_id == dialect and isinstance(source, GeometrySyntax):
            return source
    raise ValueError(f"Unsupported molecular coordinate dialect {dialect!r}")


class NativeInputFields(MolecularInputFrameMixin, CommonQMFields):
    input_geometry: InputGeometry | None = None

    @model_validator(mode="after")
    def _save_input_projection(self, info: ValidationInfo) -> Self:
        if info.context and info.context.get("defer_render"):
            return self
        frame = cast(BaseQMInputFrame, self)
        if frame._input_projection is None:
            frame._remember_input_projection()
        return self

    @classmethod
    def adapt_writer_payload(
        cls,
        data: dict[str, Any],
        *,
        geometry_edits: Mapping[str, Any] | None = None,
        defer_render: bool = False,
    ) -> dict[str, Any]:
        native = data.get("input_geometry")
        if not native:
            return data
        geometry = InputGeometry.model_validate(native)
        data["input_geometry"] = geometry
        if geometry.state is not None:
            for key, value in zip(("charge", "multiplicity"), geometry.state, strict=True):
                if data.get(key) is None:
                    data[key] = value
        if (
            geometry.fragments
            and geometry.read is None
            and any(data.get(key) is None for key in ("atoms", "coords", "charge", "multiplicity"))
        ):
            from molop.io.logic.qm.molecular_input import geometry_fields

            # A writer can reuse an internal-coordinate block verbatim. Do
            # not solve it just to obtain the element list or electronic state.
            for key, value in geometry_fields(geometry, include_positions=False).items():
                if data.get(key) is None:
                    data[key] = value
        if not geometry_edits:
            return data
        edited = data["input_geometry"] = geometry.model_copy()
        if "charge" in geometry_edits or "multiplicity" in geometry_edits:
            # Materialize an omitted total only when the caller changed it.
            edited.state = (data["charge"], data["multiplicity"])
        if "atoms" in geometry_edits:
            if geometry.requires_native_geometry:
                raise ValueError(
                    "Cannot change atom identities in a fragmented or special geometry"
                )
            edited.fragments = []
            edited.variables = {}
        elif "coords" in geometry_edits:
            if geometry.read is not None:
                raise ValueError("Cannot replace coordinates in an external molecular reference")
            if any(not atom.real for part in geometry.fragments for atom in part.centers):
                raise ValueError("Cannot reposition a geometry with ghost or dummy centers")
            edited._use_edited_positions = True
            edited.variables = {}
        return data
