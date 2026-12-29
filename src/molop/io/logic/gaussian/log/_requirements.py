"""Data requirements and field selection for Gaussian log export."""

from collections.abc import Mapping
from typing import Any

from molop.io.base_models.data_classes.populations import TotalSpin
from molop.io.codecs._shared.export_diagnostics import StoredFields, has_items
from molop.io.codecs._shared.frame_data import atom_paths, frame_fields
from molop.io.codecs.writer_requirements import (
    ATOMS,
    ORIENTED_COORDS,
    STATE,
    WriterField,
    WriterMode,
)
from molop.io.logic.gaussian.input._requirements import title_paths
from molop.io.logic.gaussian.input.GaussianLink0 import GaussianLink0Commands
from molop.io.logic.qm._writer_data import projection_names


def _fakeg_dependencies(
    source: StoredFields, options: Mapping[str, Any], paths: frozenset[str]
) -> frozenset[str]:
    if isinstance(raw := getattr(source, "options", None), str) and raw:
        paths -= {"link0_commands", "resources_raw"}
    elif not source.is_dynamic("link0_commands"):
        link0 = getattr(source, "link0_commands", None)
        if link0 is None or (
            isinstance(link0, GaussianLink0Commands)
            and has_items(getattr(StoredFields(link0), "link0_keywords", None))
        ):
            paths -= {"resources_raw"}
    paths = title_paths(source, paths, clean=False)
    if getattr(source, "cpu_time", None) is None and not source.is_dynamic("cpu_time"):
        paths -= {"cpu_time_source", "cpu_time_num_processes"}
    elif (
        isinstance(origin := getattr(source, "cpu_time_source", None), str) and origin == "observed"
    ):
        paths -= {"cpu_time_num_processes"}
    spin = getattr(source, "total_spin", None)
    if isinstance(spin, TotalSpin) and getattr(StoredFields(spin), "spin_square", None) is None:
        paths -= {"total_spin.spin_quantum_number"}
    # A raw mapping still needs whole-record validation (including unknown keys).
    if isinstance(getattr(source, "energies", None), Mapping):
        paths |= {"energies"}
    return atom_paths(source, paths)


FAKEG_MODES = (
    WriterMode(
        "log",
        (ATOMS, ORIENTED_COORDS, STATE),
        (
            WriterField("settings", ("keywords",)),
            WriterField(
                "additional_settings",
                ("options",),
                alternatives=(("link0_commands",),),
                extra_paths=("resources_raw",),
            ),
            # The log validates mode, displacement and intensity arrays together.
            WriterField("vibrations", ("vibrations.frequencies",), extra_paths=("vibrations",)),
            WriterField("energies", ("energies.reference_energy",)),
            WriterField(
                "metadata",
                ("title_card",),
                alternatives=(
                    ("comments",),
                    ("qm_software_version",),
                    ("total_spin.spin_square",),
                    ("geometry_optimization_status",),
                    ("thermal_informations",),
                    ("temperature",),
                    ("pressure",),
                    ("cpu_time",),
                    ("wall_time",),
                    ("running_time",),
                ),
                extra_paths=(
                    "total_spin.spin_quantum_number",
                    "cpu_time_source",
                    "cpu_time_num_processes",
                ),
            ),
        ),
        extra_paths=("standard_orientation_transformation_matrix",),
        dependencies=_fakeg_dependencies,
    ),
)


def project_fakeg_fields(
    source: Any, options: Mapping[str, Any], mode: WriterMode
) -> dict[str, Any]:
    """Skip shadowed fields, including source comments when a title is available."""
    paths = mode.dependency_paths(StoredFields(source), options)
    return frame_fields(source, projection_names(paths))
