"""Data requirements and field selection for Psi4 input export."""

from collections.abc import Mapping
from typing import Any

from molop.io.codecs._shared.export_diagnostics import StoredFields
from molop.io.codecs.writer_requirements import WriterField, WriterMode
from molop.io.logic.psi4.input._source import Psi4Geometry
from molop.io.logic.qm._writer_data import job_settings, native_geometry, starts_input_request


class _JobInputs(Psi4Geometry):
    def project(
        self, source: Any, options: Mapping[str, Any], paths: frozenset[str]
    ) -> dict[str, Any]:
        fields = super().project(source, options, paths)
        # Only the thread count comes from the shared resource record. In
        # particular, an unrelated program's memory settings are not Psithon.
        resource = fields.get("resource_request")
        if isinstance(resource, Mapping):
            fields["resource_request"] = {"num_cpu": resource.get("num_cpu")}
        elif resource is not None:
            fields["resource_request"] = {"num_cpu": getattr(resource, "num_cpu", None)}
        return fields

    def job_paths(
        self,
        source: StoredFields,
        options: Mapping[str, Any],
        paths: frozenset[str],
        geometry: Any,
    ) -> frozenset[str]:
        if starts_input_request(options):
            # Only native jobs can reactivate an earlier molecule in a joined file.
            return frozenset()
        if options.get("memory") is not None:
            paths -= {"memory_spec"}
        if options.get("nprocs") is not None:
            paths -= {"resource_request.num_cpu"}
        return paths


PSI4INP_INPUTS = _JobInputs()


def _dependencies(
    source: StoredFields, options: Mapping[str, Any], paths: frozenset[str]
) -> frozenset[str]:
    return PSI4INP_INPUTS.dependencies(source, options, paths)


PSI4INP_MODES = (
    WriterMode(
        "job",
        (
            *native_geometry(
                "input_geometry.fragments",
                state=(("input_geometry.state",), ("input_geometry.fragments",)),
            ),
            # A Psithon molecule block can stand alone. An ordinary frame
            # needs a driver or a new request, with options independent of it.
            job_settings("drivers", alternatives=(("input_geometry.fragments",),)),
        ),
        (
            WriterField(
                "additional_settings",
                ("psi4_options",),
                alternatives=(
                    ("psi4_blocks",),
                    ("memory_spec",),
                    ("resource_request.num_cpu",),
                ),
                argument_groups=(("options",), ("memory",), ("nprocs",)),
            ),
            WriterField("metadata", ("molecule_name",), alternatives=(("molecule_start",),)),
        ),
        dependencies=_dependencies,
        extra_args=("task", "coordinate_decimal_places"),
    ),
)

PSI4INP_OPTION_HELP = {
    "nprocs": "Number of CPU cores requested in the generated input.",
}
