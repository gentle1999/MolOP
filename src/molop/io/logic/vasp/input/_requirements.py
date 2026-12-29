"""Active POSCAR, INCAR and KPOINTS fields for VASP calculation inputs."""

from __future__ import annotations

from collections import UserDict
from collections.abc import Mapping
from types import MappingProxyType
from typing import Any

from molop.io.codecs._shared.export_diagnostics import StoredFields
from molop.io.codecs.writer_requirements import WriterField, WriterMode
from molop.io.logic.vasp.input.incar import uses_spacing
from molop.io.logic.vasp.input.kpoints import kpoints_option_error
from molop.io.logic.vasp.structure._requirements import POSCAR, structure_inputs


def _kpoint_columns(data: Any, title: object) -> frozenset[str]:
    if not isinstance(data, (dict, UserDict, MappingProxyType)):
        return frozenset({"kpoints"})
    if kpoints_option_error(data):
        return frozenset({"kpoints.*"})
    return frozenset(f"kpoints.{key}" for key in data if key != "title" or title is None)


def _sampling_paths(
    source: StoredFields, options: Mapping[str, Any], paths: frozenset[str]
) -> frozenset[str]:
    if options.get("kpoints") is not None:
        return frozenset()
    return _kpoint_columns(getattr(source, "kpoints", None), options.get("title"))


def _sampling_options(options: Mapping[str, Any]) -> frozenset[str]:
    keys = frozenset(options)
    if options.get("kpoints") is None:
        return keys
    return (keys - {"kpoints"}) | _kpoint_columns(options["kpoints"], options.get("title"))


INCAR = WriterMode("settings", (WriterField("settings", ("incar",)).accepting("incar"),))
KPOINTS = WriterMode(
    "settings",
    (WriterField("sampling", ("kpoints",)).accepting("kpoints"),),
    extra_args=("title",),
    dependencies=_sampling_paths,
    option_dependencies=_sampling_options,
)

_INPUT_ARGS = ("potcar", "potential_dir", "potentials", "require_potcar", "overwrite")
_INPUT_FIELDS = (*POSCAR.required, *INCAR.required)


def _input_paths(
    source: StoredFields, options: Mapping[str, Any], paths: frozenset[str]
) -> frozenset[str]:
    # The two bundle modes share the POSCAR and INCAR projections. Only
    # the mesh mode can depend on a separate sampling specification.
    present, structure = structure_inputs(source, options, POSCAR.paths)
    if not present:
        return structure
    shared = structure | INCAR.dependency_paths(source, options)
    if "kpoints" not in paths:
        return shared
    control = options.get("incar")
    if control is None:
        control = getattr(source, "incar", None)
    if (control is None and not source.is_dynamic("incar")) or uses_spacing(control):
        return shared
    return shared | KPOINTS.dependency_paths(
        source, {"kpoints": options.get("kpoints"), "title": options.get("kpoints_title")}
    )


def _input_options(options: Mapping[str, Any]) -> frozenset[str]:
    keys = frozenset(options)
    if options.get("kpoints") is None:
        return keys
    if uses_spacing(options.get("incar")):
        # Supplying both mechanisms fails before reading the point list.
        return keys - {"kpoints"}
    return (keys - {"kpoints"}) | _kpoint_columns(options["kpoints"], options.get("kpoints_title"))


_MESH = WriterMode(
    "mesh",
    (*_INPUT_FIELDS, *KPOINTS.required),
    POSCAR.optional,
    extra_args=("kpoints_title", *_INPUT_ARGS),
    dependencies=_input_paths,
    option_dependencies=_input_options,
)
_SPACING = WriterMode(
    "spacing",
    _INPUT_FIELDS,
    POSCAR.optional,
    extra_args=_INPUT_ARGS,
    dependencies=_input_paths,
    option_dependencies=_input_options,
)


INCAR_MODES = (INCAR,)
KPOINTS_MODES = (KPOINTS,)
VASPINP_MODES = (_MESH, _SPACING)
