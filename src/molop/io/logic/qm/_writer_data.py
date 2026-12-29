"""Resolve the electronic state required by a molecular input writer."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import replace
from typing import Any, ClassVar, cast

from pydantic import BaseModel

from molop.io.codec_exceptions import MissingExportData
from molop.io.codecs._shared.export_diagnostics import StoredFields
from molop.io.codecs._shared.frame_data import atom_paths, frame_fields
from molop.io.codecs.writer_requirements import ATOMS, COORDS, STATE, WriterField, WriterMode


INPUT_STATE = STATE.accepting(*STATE.attributes)
MODEL_CHEMISTRY = WriterField("settings", ("method", "basis_set"))
_CARTESIAN = ATOMS.paths | COORDS.paths | STATE.paths


def projection_names(paths: frozenset[str]) -> frozenset[str]:
    """Only project roots here. The shared renderer supplies positions and state."""
    return frozenset(path.partition(".")[0] for path in paths - _CARTESIAN)


def starts_input_request(options: Mapping[str, Any]) -> bool:
    """A new request supersedes stored job directives, even when incomplete."""
    return any(options.get(name) is not None for name in (*MODEL_CHEMISTRY.attributes, "task"))


def native_geometry(*positions: str, state: tuple[tuple[str, ...], ...]) -> tuple[WriterField, ...]:
    """Declare the native records that can supply a Cartesian geometry and its state."""
    alternatives = tuple((path,) for path in positions)
    return (
        replace(ATOMS, alternatives=ATOMS.alternatives + alternatives),
        replace(COORDS, alternatives=alternatives),
        replace(INPUT_STATE, alternatives=state),
    )


def job_settings(
    *attributes: str,
    arguments: tuple[str, ...] = (),
    alternatives: tuple[tuple[str, ...], ...] = (),
) -> WriterField:
    """A saved program request or an explicit method and basis set."""
    return WriterField(
        "settings",
        attributes,
        alternatives=alternatives,
        argument_groups=(MODEL_CHEMISTRY.attributes, *((name,) for name in arguments)),
    )


class InputSource:
    """Native rules contributed by a molecular input format."""

    format_id: str
    geometry_field: str = "input_geometry"
    geometry_state: tuple[str, str] = ("state", "state")
    new_job_fields: tuple[str, ...] = ()
    new_job_non_null_fields: tuple[str, ...] = ()
    method_aliases: tuple[tuple[str, str], ...] = ()

    def uses_source_geometry(self, options: Mapping[str, Any]) -> bool:
        return True

    def projects_source_geometry(self, options: Mapping[str, Any]) -> bool:
        """A reference can require transfer checks without using the source sites."""
        return self.uses_source_geometry(options)

    def uses_source_positions(self, options: Mapping[str, Any], *, validating: bool = True) -> bool:
        return True

    def validate_cartesian_export(self, source: Any) -> None:
        """Check source-specific centers before another writer projects only atoms."""

    def cartesian_paths(self, source: StoredFields | None) -> frozenset[str]:
        """Storage examined by this source's validate_cartesian_export."""
        return frozenset()

    def job_paths(
        self,
        source: StoredFields,
        options: Mapping[str, Any],
        paths: frozenset[str],
        geometry: Any,
    ) -> frozenset[str]:
        """Select the same saved instructions for projection and change detection."""
        return paths

    def _job_paths(
        self,
        source: StoredFields,
        options: Mapping[str, Any],
        paths: frozenset[str],
        geometry: Any,
    ) -> frozenset[str]:
        # Native coordinates are projected as a whole: units, variable definitions
        # and site annotations can all affect the output or make conversion unsafe.
        settings = frozenset(
            path for path in paths - _CARTESIAN if path.partition(".")[0] != self.geometry_field
        )
        return self.job_paths(source, options, settings, geometry)

    def project(
        self, source: Any, options: Mapping[str, Any], paths: frozenset[str]
    ) -> dict[str, Any]:
        saved = (
            frame_fields(source, (self.geometry_field,))
            if self.projects_source_geometry(options)
            else {}
        )
        fields = self._job_paths(
            StoredFields(source), options, paths, saved.get(self.geometry_field)
        )
        return {**saved, **frame_fields(source, projection_names(fields))}

    def dependencies(
        self, source: StoredFields, options: Mapping[str, Any], paths: frozenset[str]
    ) -> frozenset[str]:
        from molop.io.logic.qm.input import request_geometry_paths

        transfer = request_geometry_paths(self.format_id, options, source=source)
        if not self.projects_source_geometry(options):
            return self._job_paths(source, options, paths, None) | transfer
        geometry = getattr(source, self.geometry_field, None)
        fields = self._job_paths(source, options, paths, geometry)
        state = {name for name in STATE.attributes if options.get(name) is not None}
        return (
            fields
            | self.native_paths(source, geometry, state)
            | atom_paths(source, (paths & _CARTESIAN) - state)
            | transfer
        )

    def native_paths(self, source: StoredFields, geometry: Any, state: set[str]) -> frozenset[str]:
        """Select the native fields used in addition to the Cartesian transfer checks."""
        if state and isinstance(geometry, BaseModel):
            # A combined state pair is still needed after a partial override.
            omitted = set(self.geometry_state) - {
                key
                for name, key in zip(STATE.attributes, self.geometry_state, strict=True)
                if name not in state
            }
            if omitted:
                return frozenset(
                    f"{self.geometry_field}.{key}"
                    for key in type(geometry).model_fields
                    if key not in omitted
                )
        return frozenset({self.geometry_field})

    def prepare_state(
        self, data: dict[str, Any], options: dict[str, Any], edits: dict[str, Any], mode: WriterMode
    ) -> None:
        prepare_input_state(data, options, edits, mode=mode)


class MolecularInputFrameMixin:
    """Apply native rules without editing the borrowed source objects."""

    _input_source: ClassVar[InputSource]
    writer_requirements: ClassVar[tuple[WriterMode, ...]]

    @classmethod
    def _uses_source_geometry(cls, options: dict[str, Any]) -> bool:
        return cls._input_source.projects_source_geometry(options)

    @classmethod
    def _writer_fields_with_options(cls, source: Any, options: dict[str, Any]) -> dict[str, Any]:
        from molop.io.logic.qm.input import validate_request_geometry

        validate_request_geometry(source, cls._input_source.format_id, options)
        return cls._input_source.project(source, options, cls.writer_requirements[0].paths)

    @classmethod
    def _prepare_export_fields(
        cls, source: Any, data: dict[str, Any], options: dict[str, Any]
    ) -> dict[str, Any]:
        return cls._prepare_writer_fields(source, data, options, defer_render=True)

    @classmethod
    def _prepare_writer_fields(
        cls,
        source: Any,
        data: dict[str, Any],
        options: dict[str, Any],
        *,
        defer_render: bool = False,
    ) -> dict[str, Any]:
        get_edits = (
            getattr(source, "_input_geometry_edits", None)
            if cls._uses_source_geometry(options)
            else None
        )
        edits = dict(cast(Mapping[str, Any], get_edits())) if callable(get_edits) else {}
        # All modes of a molecular renderer share their geometry requirements.
        cls._input_source.prepare_state(data, options, edits, cls.writer_requirements[0])
        return cls.adapt_writer_payload(data, geometry_edits=edits, defer_render=defer_render)

    @classmethod
    def adapt_writer_payload(
        cls,
        data: dict[str, Any],
        *,
        geometry_edits: Mapping[str, Any] | None = None,
        defer_render: bool = False,
    ) -> dict[str, Any]:
        return data


# Compatibility for extensions that inherited the original projection mixin.
MolecularInputWriter = MolecularInputFrameMixin


def native_state_record(data: dict[str, Any], field: str, names: tuple[str, str]) -> dict[str, Any]:
    """A state pair alone does not replace Cartesian positions."""
    record = data.get(field)
    if isinstance(record, BaseModel):
        # The renderer applies any explicit state override to its own header.
        return {key: getattr(record, key, None) for key in names}
    if not isinstance(record, dict):
        return {}
    if record.keys() <= set(names):
        data.pop(field)
        for name, key in zip(INPUT_STATE.attributes, names, strict=True):
            if record.get(key) is not None:
                data.setdefault(name, record[key])
        return {}
    # prepare_input_state may complete or override the state. Borrow nested
    # geometry but never let that update propagate to the source mapping.
    data[field] = record.copy()
    return data[field]


def _prepare_geometry(data: dict[str, Any], mode: WriterMode, native: bool | None) -> bool:
    """An inline or referenced native geometry may supply its own electronic state."""
    atoms = bool(data.get("atoms"))
    coords = data.get("coords") is not None
    if native is not None:
        if atoms != coords:
            # The native record supplies the geometry or an explicit reference.
            # Do not mix one half of another geometry into that record.
            data.pop("atoms", None)
            data.pop("coords", None)
        return native
    # An entirely absent geometry may still be resolved by a native renderer.
    if (atoms or coords) and (missing := mode.missing_fields(data, groups=("atoms", "coords"))):
        raise MissingExportData(
            "Molecular input requires atoms and Cartesian coordinates. Missing "
            + ", ".join(missing),
            *missing,
        )
    return atoms


def prepare_input_state(
    data: dict[str, Any],
    options: dict[str, Any],
    edits: dict[str, Any],
    *,
    mode: WriterMode,
    native: bool | None = None,
    record: dict[str, Any] | None = None,
    names: tuple[str, str] = ("charge", "multiplicity"),
) -> None:
    """Resolve the state. Set native when geometry is supplied outside the Cartesian fields."""
    requires_state = _prepare_geometry(data, mode, native)
    resolved = {}
    for name, key in zip(INPUT_STATE.attributes, names, strict=True):
        if (override := options.get(name)) is not None:
            data[name] = override
            if name in edits:
                edits[name] = override
        elif data.get(name) is None:
            edits.pop(name, None)
        if (
            record
            and (override is not None or record.get(key) is None)
            and data.get(name) is not None
        ):
            record[key] = data[name]
        resolved[name] = data.get(name, record.get(key) if record else None)
    if requires_state and (missing := mode.missing_fields(resolved, options, groups=("state",))):
        raise MissingExportData(
            "Molecular input requires an electronic state. Missing " + ", ".join(missing),
            *missing,
            hint="Supply the charge and multiplicity of the molecule as writer options.",
        )
