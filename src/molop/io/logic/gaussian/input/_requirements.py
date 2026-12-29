"""Data requirements and field selection for Gaussian input export."""

from collections.abc import Mapping
from typing import Any

from numpy import bool_

from molop.io.base_models.data_classes.comments import CommentContainer
from molop.io.codecs._shared.export_diagnostics import StoredFields
from molop.io.codecs._shared.frame_data import first_comment_paths
from molop.io.codecs._shared.graph_input import graph_dependencies
from molop.io.codecs.writer_requirements import GRAPH, STATE, WriterField, WriterMode
from molop.io.logic.gaussian.input._source import (
    GaussianInputSource,
    _checkpoint_option,
    gjf_checkpoint_mode,
    gjf_route_option,
)
from molop.io.logic.qm._writer_data import (
    job_settings,
    native_geometry,
    native_state_record,
    prepare_input_state,
    starts_input_request,
)


def title_paths(source: StoredFields, paths: frozenset[str], *, clean: bool) -> frozenset[str]:
    """Both Gaussian writers take one title, falling back to one comment."""
    if "comments" not in paths:
        return paths
    title = getattr(source, "title_card", None)
    if isinstance(title, dict):
        title = dict.get(title, "title_card")
    elif not isinstance(title, str):
        title = getattr(StoredFields(title), "title_card", None)
    if isinstance(title, str) and title:
        if clean:
            from molop.io.logic.gaussian.input.GaussianInput import GJFTitleCard

            title = GJFTitleCard.cleaned_text(title)
        if title:
            return paths - {"comments"}
    comments = getattr(source, "comments", None)
    if isinstance(comments, CommentContainer):
        selected = first_comment_paths(comments, "title")[0]
        return (paths - {"comments"}) | (selected or first_comment_paths(comments, "comment")[0])
    return paths


def _uses_native_connectivity(source: StoredFields, options: Mapping[str, Any]) -> bool:
    if options.get("molecule_specifications") is not None or _checkpoint_option(options):
        return False
    if _needs_connectivity(options, validating=False):
        return True
    if starts_input_request(options):
        return False
    route = gjf_route_option(options)
    if route is None:
        if source.is_dynamic("route_section") or source.is_dynamic("keywords"):
            return True
        route = getattr(source, "route_section", None)
        if route is None:
            route = getattr(source, "keywords", None)
    if isinstance(route, Mapping):
        return True
    if not isinstance(route, str):
        route = getattr(StoredFields(route), "route", "")
    return isinstance(route, str) and "connectivity" in route.lower()


class _JobInputs(GaussianInputSource):
    def prepare_state(
        self, data: dict[str, Any], options: dict[str, Any], edits: dict[str, Any], mode: WriterMode
    ) -> None:
        names = self.geometry_state
        raw = data.get("molecule_specifications")
        if isinstance(raw, str) and not any(s.partition("!")[0].strip() for s in raw.splitlines()):
            data.pop("molecule_specifications")
        record = native_state_record(data, "molecule_specifications", names)
        spec = data.get("molecule_specifications")
        supplied = options.get("molecule_specifications") is not None
        route = gjf_route_option(options)
        if route is None:
            route = data.get("route_section")
        # Echoed Gaussian log keywords have the checkpoint option stripped
        # when the target will use the complete Cartesian geometry instead.
        if route is None and not (data.get("atoms") and data.get("coords") is not None):
            from molop.io.logic.gaussian.input.GaussianInput import gaussian_route_text

            route = gaussian_route_text(data)
        checkpoint = gjf_checkpoint_mode(route) if options.get("method") is None else None
        native = None
        if supplied or spec or checkpoint:
            native = not (supplied or isinstance(spec, str) or checkpoint == "allcheck")
        prepare_input_state(
            data, options, edits, mode=mode, native=native, record=record, names=names
        )

    def job_paths(
        self,
        source: StoredFields,
        options: Mapping[str, Any],
        paths: frozenset[str],
        geometry: Any,
    ) -> frozenset[str]:
        # The optional graph has its own lazy projection.
        names = paths - GRAPH.paths
        fresh = starts_input_request(options)
        if not _uses_native_connectivity(source, options):
            names -= {"gaussian_connectivity"}
        # A raw molecule block needs its *original* route to interpret Units=Bohr.
        if (fresh or gjf_route_option(options) is not None) and not isinstance(geometry, str):
            names -= {"route_section", "keywords"}
        if fresh or options.get("link0_commands") is not None or options.get("options") is not None:
            names -= {"link0_commands", "resources_raw"}
        if fresh or any(
            options.get(key) is not None
            for key in ("additional_sections", "parsed_additional_sections", "suffix")
        ):
            names -= {"additional_sections", "parsed_additional_sections"}
        # AllCheck reads the title as well. Only an automatically named
        # checkpoint can still need the original title as a filename.
        if options.get("title_card") is not None or (
            _checkpoint_option(options) == "allcheck"
            and all(
                value is None or value is False or isinstance(value, str)
                for value in (options.get("chk"), options.get("old_chk"))
            )
        ):
            names -= {"title_card", "comments"}
        # A structured section shadows its legacy text. Supplying the latter
        # to the target would validate it even when the renderer never reads it.
        if getattr(source, "link0_commands", None) is not None:
            names -= {"resources_raw"}
        software = getattr(source, "qm_software", None)
        # In an unlabelled log, a leading '#' can identify Gaussian Link0
        # resources even when the route itself is already structured.
        echo = "resources_raw" in names and (
            getattr(source, "resources_raw", None) is not None or source.is_dynamic("resources_raw")
        )
        labelled = isinstance(software, str) and software.strip().lower() == "gaussian"
        if getattr(source, "route_section", None) is not None and (labelled or not echo):
            names -= {"keywords"}
        if not names.intersection(("keywords", "resources_raw")):
            names -= {"qm_software"}
        elif isinstance(software, str) and software.strip().lower() not in {"", "gaussian"}:
            names -= {"keywords", "resources_raw"}
        sections = getattr(source, "parsed_additional_sections", None)
        if isinstance(sections, (list, tuple)) and sections:
            names -= {"additional_sections"}
        return title_paths(source, names, clean=True)


GJF_INPUTS = _JobInputs()


_GEOMETRY = tuple(
    field.accepting("molecule_specifications")
    for field in native_geometry(
        "molecule_specifications.molecule_fragments",
        state=(
            ("molecule_specifications.total_charge", "molecule_specifications.spin_multiplicity"),
        ),
    )
)
_SECTIONS = WriterField(
    "additional_settings",
    ("link0_commands",),
    alternatives=(
        ("additional_sections",),
        ("parsed_additional_sections",),
        ("resources_raw", "qm_software"),
    ),
    argument_groups=(
        ("link0_commands",),
        ("additional_sections",),
        ("parsed_additional_sections",),
    ),
    extra_paths=("gaussian_connectivity",),
)
_TITLE = WriterField("metadata", ("title_card",), alternatives=(("comments",),)).accepting(
    "title_card"
)
_OPTIONS = (
    "chk",
    "old_chk",
    "coords_type",
    "add_gjf_connectivity",
)
_ALIASES = (
    ("options", "link0_commands"),
    ("suffix", "additional_sections"),
    ("route", "route_section"),
)


def _needs_connectivity(options: Mapping[str, object], *, validating: bool = True) -> bool:
    """Only a molecule written from the source frame can use the source graph."""
    requested = options.get("add_gjf_connectivity")
    return (
        isinstance(requested, (bool, bool_))
        and bool(requested)
        and options.get("molecule_specifications") is None
        and GJF_INPUTS.uses_source_positions(options, validating=validating)
    )


def _dependencies(
    source: StoredFields, options: Mapping[str, Any], paths: frozenset[str]
) -> frozenset[str]:
    fields = GJF_INPUTS.dependencies(source, options, paths)
    if GJF_INPUTS.projects_source_geometry(options) and source.is_dynamic(
        GJF_INPUTS.geometry_field
    ):
        # A lazy provider may have returned raw site records in the source route's units.
        fields |= paths & {"route_section", "keywords", "qm_software"}
    if (
        _needs_connectivity(options, validating=False)
        and getattr(source, "gaussian_connectivity", None) is None
    ):
        fields |= graph_dependencies(
            source,
            include_positions=True,
            override_state=frozenset(
                key for key in STATE.attributes if options.get(key) is not None
            ),
            reset_inference=getattr(source, GJF_INPUTS.geometry_field, None) is not None,
        )
    return fields


GJF_MODES = (
    WriterMode(
        "job",
        (
            *_GEOMETRY,
            job_settings(
                "route_section",
                arguments=("route_section",),
                alternatives=(("keywords", "qm_software"),),
            ),
        ),
        (GRAPH, _SECTIONS, _TITLE),
        extra_args=("task", *_OPTIONS),
        aliases=_ALIASES,
        graph_when=_needs_connectivity,
        dependencies=_dependencies,
    ),
    WriterMode(
        "template",
        _GEOMETRY,
        (GRAPH, _SECTIONS, _TITLE),
        extra_args=("route_section", *_OPTIONS),
        aliases=_ALIASES,
        graph_when=_needs_connectivity,
        dependencies=_dependencies,
    ),
)

GJF_OPTION_HELP = {
    "add_gjf_connectivity": "Append Gaussian connectivity data after the coordinate block.",
    "additional_sections": "Raw Gaussian extra-input sections appended after the molecule block.",
    "chk": "Append a Gaussian %chk Link0 directive for this render.",
    "coords_type": "Preferred Gaussian coordinate representation.",
    "link0_commands": "Gaussian Link0 resource and job-control directives.",
    "molecule_specifications": "Gaussian charge, multiplicity, and coordinate block override.",
    "old_chk": "Append a Gaussian %oldchk Link0 directive for this render.",
    "parsed_additional_sections": "Structured Gaussian extra-input sections to render.",
    "route_section": "Gaussian route section keyword line.",
    "title_card": "Gaussian title section override.",
}
