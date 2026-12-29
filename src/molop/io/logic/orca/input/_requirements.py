"""Data requirements and field selection for ORCA input export."""

from collections.abc import Mapping
from typing import Any

from molop.io.base_models.data_classes.comments import CommentContainer
from molop.io.codecs._shared.export_diagnostics import StoredFields
from molop.io.codecs.writer_requirements import WriterField, WriterMode
from molop.io.logic.orca.common import ORCABlock
from molop.io.logic.orca.input._source import ORCAInputSource
from molop.io.logic.qm._writer_data import (
    job_settings,
    native_geometry,
    native_state_record,
    prepare_input_state,
    starts_input_request,
)


def _block_paths(blocks: list[Any] | tuple[Any, ...], options: Mapping[str, Any]) -> set[str]:
    """A native block keeps its original text until the caller clears it."""
    replaced = {"coords"}
    if options.get("nprocs") is not None:
        replaced.add("pal")
    if options.get("maxcore") is not None:
        replaced.add("maxcore")
    overrides = options.get("blocks")
    if type(overrides) is dict:
        replaced.update(
            name.strip().removeprefix("%").strip().lower()
            for name in overrides
            if isinstance(name, str)
        )
    fields = {"blocks.name"}
    for index, block in enumerate(blocks):
        if type(block) is not ORCABlock or not isinstance(block.name, str):
            # Serialized blocks and unvalidated inputs need the complete record.
            return {"blocks"}
        key = block.name.lower()
        if key in replaced:
            continue
        fields.add(f"blocks.{index}.raw_text")
        # The resource and parameter parsers also consult the structured lines.
        if (
            key in {"pal", "paras"}
            or not isinstance(block.raw_text, str)
            or not block.raw_text.strip()
        ):
            fields.add(f"blocks.{index}.lines.text")
    return fields


class _JobInputs(ORCAInputSource):
    def prepare_state(
        self, data: dict[str, Any], options: dict[str, Any], edits: dict[str, Any], mode: WriterMode
    ) -> None:
        raw = data.get("geometry")
        if isinstance(raw, str) and not raw.strip():
            data.pop("geometry")
        record = native_state_record(data, "geometry", self.geometry_state)
        prepare_input_state(
            data,
            options,
            edits,
            mode=mode,
            # An xyzfile record has a native state and path but no atom rows.
            native=True if data.get("geometry") is not None else None,
            record=record,
        )

    def job_paths(
        self,
        source: StoredFields,
        options: Mapping[str, Any],
        paths: frozenset[str],
        geometry: Any,
    ) -> frozenset[str]:
        if starts_input_request(options):
            paths &= {"comment_lines", "comments"}
        # Individual blocks are merged by name rather than replacing the set.
        if options.get("keywords") is not None:
            paths -= {"keyword_lines", "keywords"}
        comments = getattr(source, "comment_lines", None)
        if isinstance(comments, (list, tuple)) and comments:
            paths -= {"comments"}
        elif isinstance(saved := getattr(source, "comments", None), CommentContainer):
            selected: set[str] = set()
            for i, row in enumerate(saved.items):
                kind = getattr(StoredFields(row), "kind", None)
                if kind is None:
                    break
                if kind == "comment":
                    selected.add(f"comments.items.{i}.text")
            else:
                paths = (paths - {"comments"}) | selected
        if "blocks" not in paths:
            return paths
        blocks = getattr(source, "blocks", None)
        if isinstance(blocks, (list, tuple)) and blocks:
            paths = (paths - {"blocks", "resources_raw"}) | _block_paths(blocks, options)
        lines = getattr(source, "keyword_lines", None)
        if "keyword_lines" in paths and isinstance(lines, (list, tuple)):
            for line in lines:
                text = (
                    dict.get(line, "text")
                    if isinstance(line, dict)
                    else getattr(StoredFields(line), "text", None)
                )
                if isinstance(text, str) and text.strip():
                    paths -= {"keywords"}
                    break
        if not paths.intersection(("keywords", "resources_raw")):
            return paths - {"qm_software"}
        # Free text is ORCA syntax only if labelled accordingly. Keep the
        # software selector even when the current program uses another syntax.
        software = getattr(source, "qm_software", None)
        if not source.is_dynamic("qm_software") and (
            software is None or isinstance(software, str) and software.strip().lower() != "orca"
        ):
            paths -= {"keywords", "resources_raw"}
        return paths


ORCAINP_INPUTS = _JobInputs()


def _dependencies(
    source: StoredFields, options: Mapping[str, Any], paths: frozenset[str]
) -> frozenset[str]:
    return ORCAINP_INPUTS.dependencies(source, options, paths)


ORCAINP_MODES = (
    WriterMode(
        "job",
        (
            *native_geometry(
                "geometry.items",
                "geometry.external_path",
                state=(("geometry.charge", "geometry.multiplicity"),),
            ),
            job_settings(
                "keyword_lines",
                arguments=("keywords",),
                alternatives=(("keywords", "qm_software"), ("blocks", "geometry.source")),
            ),
        ),
        (
            WriterField(
                "additional_settings",
                ("blocks",),
                alternatives=(("resources_raw", "qm_software"),),
            ).accepting("blocks"),
            WriterField(
                "metadata",
                ("comment_lines",),
                alternatives=(("comments",), ("trailing_lines",)),
            ),
        ),
        dependencies=_dependencies,
        extra_args=("task", "nprocs", "maxcore", "coordinate_decimal_places"),
    ),
)

ORCAINP_OPTION_HELP = {
    "nprocs": "Number of CPU cores requested in the generated input.",
    "keywords": "Input keywords used in the generated quantum-chemistry input.",
}
