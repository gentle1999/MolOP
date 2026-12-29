"""Data requirements and field selection for Q-Chem input export."""

from collections.abc import Mapping
from typing import Any

from molop.io.codecs._shared.export_diagnostics import StoredFields
from molop.io.codecs.writer_requirements import WriterField, WriterMode
from molop.io.logic.qchem.input._source import QChemGeometry
from molop.io.logic.qm._writer_data import job_settings, native_geometry, starts_input_request
from molop.io.logic.qm.input_geometry import InputGeometry


def _uses_product(source: StoredFields, options: Mapping[str, Any], geometry: Any) -> bool:
    """Only an inline FSM request consumes product coordinates."""
    if isinstance(geometry, InputGeometry) and geometry.read is not None:
        return False
    # The explicit rem takes priority. Keep unknown mappings and lazy
    # providers conservative until the renderer normalizes their settings.
    for rem in (options.get("rem"), getattr(source, "rem", None)):
        if rem is None:
            continue
        if not isinstance(rem, dict):
            return True
        for key, value in dict.items(rem):
            if isinstance(key, str) and key.lower() in {"jobtype", "job_type"}:
                return isinstance(value, str) and value.lower() == "fsm"
    return source.is_dynamic("rem")


class _JobInputs(QChemGeometry):
    def job_paths(
        self,
        source: StoredFields,
        options: Mapping[str, Any],
        paths: frozenset[str],
        geometry: Any,
    ) -> frozenset[str]:
        # rem= and sections= override individual entries; the other keys survive.
        if starts_input_request(options):
            return frozenset()
        return paths if _uses_product(source, options, geometry) else paths - {"product_coords"}


QCHEMINP_INPUTS = _JobInputs()


def _dependencies(
    source: StoredFields, options: Mapping[str, Any], paths: frozenset[str]
) -> frozenset[str]:
    return QCHEMINP_INPUTS.dependencies(source, options, paths)


QCHEMINP_MODES = (
    WriterMode(
        "job",
        (
            *native_geometry(
                "input_geometry.fragments",
                "input_geometry.read",
                state=(("input_geometry.state",), ("input_geometry.read",)),
            ),
            job_settings("rem", arguments=("rem",)),
        ),
        (WriterField("additional_settings", ("sections",)).accepting("sections"),),
        extra_paths=("product_coords",),
        dependencies=_dependencies,
        extra_args=("task", "coordinate_decimal_places"),
    ),
)
