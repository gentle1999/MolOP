"""Input data for a new Quickstep job, saved FORCE_EVAL or bare geometry."""

from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any

import numpy as np

from molop.io.base_models.data_classes.periodic_cell import PeriodicCell
from molop.io.codecs._shared.export_diagnostics import StoredFields, has_items
from molop.io.codecs._shared.frame_data import atom_paths
from molop.io.codecs.writer_requirements import (
    ATOMS,
    CELL,
    COORDS,
    PBC,
    STATE,
    WriterField,
    WriterMode,
)
from molop.io.logic.cp2k.input.locators import Section
from molop.io.logic.qm.input import request_geometry_paths


class _CellAxes(WriterField):
    """A replacement matrix retains the frame's axes. A PeriodicCell replaces both."""

    __slots__ = ()

    @staticmethod
    def resolve(data: Mapping[str, object], options: Mapping[str, object]) -> object:
        if options.get("pbc") is not None:
            return options["pbc"]
        replacement = options.get("cell")
        if isinstance(replacement, PeriodicCell):
            return replacement.pbc
        original = data.get("cell")
        nested = original.pbc if isinstance(original, PeriodicCell) else data.get("cell.pbc")
        if nested is not None:
            return nested
        if data.get("pbc") is not None:
            return data["pbc"]
        # Only a new box supplied as bare vectors gets the XYZ default.
        if replacement is not None and original is None:
            return (True, True, True)
        return None

    def missing(
        self, data: Mapping[str, object], options: Mapping[str, object] | None = None
    ) -> tuple[str, ...]:
        # With no box yet, supplying cell= can also provide its boundaries.
        if data.get("cell") is None and (options or {}).get("cell") is None:
            return ()
        return PBC.missing({"pbc": self.resolve(data, options or {})})


CELL_AXES = _CellAxes(PBC.name, PBC.attributes, PBC.alternatives, (("pbc",), ("cell",)))
_BOX = (CELL.accepting("cell"), CELL_AXES)
_STATE = STATE.accepting("charge", "multiplicity")
_SITES = WriterField("metadata", ("kind_labels", "coordinate_suffixes"))
_PROJECT = WriterField("additional_settings", ("project_name",)).accepting("project_name")
_KIND_ENTRIES = "model_chemistry.basis_sets"
_KIND_FIELDS = ("name", "raw", "options.kind")
_SAVED_CONTROLS = (
    WriterField(
        "additional_settings",
        (
            "project_name",
            "run_type",
            "model_chemistry.functional",
            "model_chemistry.basis_set",
            _KIND_ENTRIES,
        ),
        extra_paths=tuple(f"{_KIND_ENTRIES}.{key}" for key in _KIND_FIELDS),
    )
    .accepting("project_name")
    .accepting("run_type")
)
_LIBRARIES = ("basis_set_file", "potential_file")
_ELECTRONIC = ("method", "basis_set", "potential")


_ABSENT = object()
_CONTROL_FIELDS = (
    "cell",
    "pbc",
    "kind_labels",
    "coordinate_suffixes",
    "run_type",
    "project_name",
    "charge",
    "multiplicity",
)


def missing_controls(source: Any, overrides: Mapping[str, Any] | None) -> set[str]:
    """Use the saved controls only for fields not available on the frame."""
    missing = set()
    for name in _CONTROL_FIELDS:
        if overrides is not None and (
            overrides.get(name) is not None
            or (name == "pbc" and isinstance(overrides.get("cell"), PeriodicCell))
        ):
            continue
        value: Any = getattr(source, name, _ABSENT)
        if (
            value is _ABSENT
            or (name in ("project_name", "run_type", "coordinate_suffixes") and value is None)
            or (name == "kind_labels" and (value is None or not len(value)))
        ):
            missing.add(name)
    return missing


def changed_kind(entry: Any) -> bool:
    """Only explicit changes of name use the original record and KIND label."""
    return bool(entry.raw and entry.name and entry.name != entry.raw.split()[-1])


def _kind_paths(source: StoredFields, paths: frozenset[str]) -> frozenset[str]:
    model = StoredFields(getattr(source, "model_chemistry", None))
    entries = getattr(model, "basis_sets", None)
    if not isinstance(entries, (list, tuple)):
        return paths - {_KIND_ENTRIES}
    selected: set[str] = set()
    for i, entry in enumerate(entries):
        row = StoredFields(entry)
        if changed_kind(row):
            selected.update(f"{_KIND_ENTRIES}.{i}.{name}" for name in _KIND_FIELDS)
    return paths.difference((_KIND_ENTRIES,), _SAVED_CONTROLS.extra_paths) | selected


_GLOBAL_FIELDS = {"RUN_TYPE": "run_type", "PROJECT": "project_name", "PROJECT_NAME": "project_name"}
COORD_CONTROLS = frozenset({"UNIT", "SCALED"})


def _reuse_paths(source: StoredFields, sections: list[Section] | tuple[Section, ...]) -> set[str]:
    """Track the saved controls retained or validated by a native job.

    Shared sections are compared after removing source offsets. The two
    global settings replaced from the frame never reach the output. Site
    tags in COORD can also be replaced, but the original KIND sequence
    still constrains assignments. Keep paths independent of atom count.
    """
    paths: set[str] = set()
    missing = missing_controls(source, None)

    def visit(section: Section, path: str, parents: tuple[str, ...]) -> None:
        names = (*parents, section.name)
        if names[0] == "FORCE_EVAL" and names not in (
            ("FORCE_EVAL",),
            ("FORCE_EVAL", "SUBSYS"),
            ("FORCE_EVAL", "SUBSYS", "COORD"),
        ):
            # The cell and electronic settings also distinguish an absent
            # section by its start marker. Retain these subtrees intact.
            paths.add(path)
            return
        paths.update((f"{path}.name", f"{path}.arguments"))
        records = f"{path}.records"
        if names == ("GLOBAL",):
            for i, row in enumerate(section.records):
                field = _GLOBAL_FIELDS.get(row[0].upper())
                if field is None or field in missing:
                    paths.add(f"{records}.{i}")
        elif names == ("FORCE_EVAL", "SUBSYS", "COORD") and "coordinate_suffixes" not in missing:
            paths.add(f"{records}.*.0")
            for i, row in enumerate(section.records):
                if row[0].upper() in COORD_CONTROLS:
                    paths.add(f"{records}.{i}")
        else:
            paths.add(records)
        for i, child in enumerate(section.children):
            visit(child, f"{path}.children.{i}", names)

    for i, section in enumerate(sections):
        if not isinstance(section, Section):
            # A projected mapping is validated as a complete tree first.
            return {"cp2k_sections"}
        visit(section, f"cp2k_sections.{i}", ())
    return paths


def _template_paths(
    source: StoredFields, sections: list[Section] | tuple[Section, ...]
) -> set[str]:
    """A template borrows missing controls, but drops the saved calculation.

    Only inspect the names used to find an inherited field. Raw mappings
    still need the renderer's validation of the entire section tree.
    """
    if not all(isinstance(item, Section) for item in sections):
        return {"cp2k_sections"}
    paths: set[str] = set()

    def child(parent: Section, path: str, name: str) -> tuple[Section, str]:
        matches = [(i, item) for i, item in enumerate(parent.children) if item.name == name]
        if len(matches) > 1:
            # Reuse the conservative path set for this malformed tree.
            raise ValueError(f"Repeated CP2K {name} section")
        if not matches:
            return Section(name), ""
        i, item = matches[0]
        return item, f"{path}.{i}"

    def settings(section: Section, path: str, names: set[str]) -> None:
        for i, row in enumerate(section.records):
            if row[0].upper() in names:
                paths.add(f"{path}.records.{i}")

    root = Section("ROOT", children=list(sections))
    evaluation, path = child(root, "cp2k_sections", "FORCE_EVAL")
    if not path:
        return {"cp2k_sections.name"}
    # Loss reporting checks the unmodified source even with explicit overrides.
    missing = missing_controls(source, None)
    if not missing:
        return paths
    subsystem, sub = child(evaluation, f"{path}.children", "SUBSYS")
    if missing.intersection(("cell", "pbc")):
        _, box = child(subsystem, f"{sub}.children", "CELL")
        if box:
            paths.update((f"{box}.start", f"{box}.records"))
    if missing.intersection(("kind_labels", "coordinate_suffixes")):
        _, coords = child(subsystem, f"{sub}.children", "COORD")
        if coords:
            paths.add(f"{coords}.records")
    global_section, top = child(root, "cp2k_sections", "GLOBAL")
    dft, electronic = child(evaluation, f"{path}.children", "DFT")
    if "project_name" in missing:
        settings(global_section, top, {"PROJECT_NAME", "PROJECT"})
    if "run_type" in missing:
        settings(global_section, top, {"RUN_TYPE"})
    if "charge" in missing:
        settings(dft, electronic, {"CHARGE"})
    if "multiplicity" in missing:
        settings(dft, electronic, {"MULTIPLICITY", "MULTIP"})
    return paths


def input_mode(*, template: bool, saved: bool) -> WriterMode:
    return TEMPLATE if template else REUSE if saved else QUICKSTEP


@dataclass(frozen=True, slots=True)
class _InputPaths:
    mode: str

    def __call__(
        self, source: StoredFields, options: Mapping[str, Any], paths: frozenset[str]
    ) -> frozenset[str]:
        template = options.get("structure_only", False)
        if not isinstance(template, (bool, np.bool_)) or (
            template and any(options.get(key) is not None for key in (*_ELECTRONIC, *_LIBRARIES))
        ):
            return frozenset()
        sections = getattr(source, "cp2k_sections", None)
        dynamic = source.is_dynamic("cp2k_sections")
        saved = has_items(sections) or (dynamic and self.mode == "reuse")
        selected = input_mode(template=bool(template), saved=saved)
        if selected.name != self.mode:
            return frozenset()
        transfers = request_geometry_paths("cp2kinp", {}, source=source)
        # cp2k_source accepts empty section sequences as a fresh input.
        # Even an empty mapping or string still has to pass its type check.
        if not saved and (sections is None or isinstance(sections, (list, tuple))):
            paths -= {"cp2k_sections"}
        if selected is QUICKSTEP and selected.missing_args(options):
            # Geometry transfer guards and saved-job selection run before
            # checking the mandatory Quickstep settings. Site data does not.
            return transfers | paths.intersection({"cp2k_sections"})
        if selected is REUSE:
            paths = _kind_paths(source, paths)
        if saved and isinstance(sections, (tuple, list)):
            select = _template_paths if selected is TEMPLATE else _reuse_paths
            paths = (paths - {"cp2k_sections"}) | select(source, sections)
        paths = atom_paths(source, paths) | transfers
        # Even a geometry template can inherit missing KIND and site fields.
        # The loss report separately compares any overridden state and cell.
        paths -= {key for key in selected.optional_args if options.get(key) is not None}
        if options.get("method") is not None:
            paths -= {"model_chemistry.functional"}
        if options.get("basis_set") is not None:
            paths -= {"model_chemistry.basis_set"}
        replacement = options.get("cell")
        original = getattr(source, "cell", None)
        if isinstance(replacement, PeriodicCell) or options.get("pbc") is not None:
            paths -= PBC.paths
            if replacement is None and isinstance(original, PeriodicCell):
                paths = (paths - CELL.paths) | {"cell.vectors"}
        elif isinstance(original, PeriodicCell) and original.pbc is not None:
            paths -= {"pbc"}
        elif replacement is not None and original is not None:
            # A bare matrix retains only the separate frame axes. The
            # missing-cell case uses a different default in CELL_AXES.
            paths -= {"cell.pbc"}
        return paths


QUICKSTEP = WriterMode(
    "quickstep",
    (ATOMS, COORDS, *_BOX, WriterField("settings", ()).accepting(*_ELECTRONIC)),
    (_STATE, _SITES, _PROJECT),
    required_args=_ELECTRONIC,
    extra_args=("run_type", *_LIBRARIES),
    extra_paths=("cp2k_sections",),
    dependencies=_InputPaths("quickstep"),
)
REUSE = WriterMode(
    "reuse",
    (ATOMS, COORDS, WriterField("settings", ("cp2k_sections",))),
    (*_BOX, _STATE, _SITES, _SAVED_CONTROLS),
    extra_args=(*_ELECTRONIC, *_LIBRARIES),
    dependencies=_InputPaths("reuse"),
)
TEMPLATE = WriterMode(
    "template",
    (ATOMS, COORDS),
    (*_BOX, _STATE, _SITES, _PROJECT),
    required_args=("structure_only",),
    extra_args=("run_type",),
    extra_paths=("cp2k_sections",),
    dependencies=_InputPaths("template"),
)

CP2KINP_MODES = (QUICKSTEP, REUSE, TEMPLATE)
