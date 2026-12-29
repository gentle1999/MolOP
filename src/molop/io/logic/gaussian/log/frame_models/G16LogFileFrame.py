"""Gaussian calculation frames and synthetic log components."""

import math
from collections.abc import Mapping
from typing import Any, ClassVar, cast

import numpy as np
from pint._typing import UnitLike
from pydantic import Field, ValidationInfo, model_validator
from typing_extensions import Self

from molop.io.base_models.ChemFileFrame import BaseCalcFrame, _HasVibrations
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_types import WriterPlan
from molop.io.codecs._export.prepared import note_array_view
from molop.io.codecs._shared.export_diagnostics import ExportProfile
from molop.io.codecs._shared.frame_data import borrowed_cartesian_positions
from molop.io.codecs.writer_requirements import WriterMode
from molop.io.logic.gaussian._connectivity import GaussianConnectivityFields
from molop.io.logic.gaussian.input.GaussianLink0 import GaussianLink0Commands
from molop.io.logic.gaussian.input.GaussianRoute import GaussianRouteSemanticFieldsMixin
from molop.io.logic.gaussian.log._diagnostics import FAKEG_PROFILE
from molop.io.logic.gaussian.log._requirements import FAKEG_MODES, project_fakeg_fields
from molop.io.logic.gaussian.log.frame_models.G16Components import (
    G16ComponentTree,
    G16ComponentTreeBuilder,
    _rawify_payload,
)
from molop.io.logic.qm.render_geometry import position_values
from molop.unit import atom_ureg
from molop.utils.arrays import all_finite, arrays_equal, iter_array_chunks
from molop.utils.functions import find_rigid_transform, invert_transform_coords, transform_coords
from molop.utils.types import Array4x4, PintArrayNx3


def _log_positions(positions: PintArrayNx3) -> PintArrayNx3:
    # Convert lengths before the component tree turns coordinates into
    # Python floats, preserving the input dtype during unit conversion.
    return cast(PintArrayNx3, type(positions)(position_values(positions), "angstrom"))


class G16LogFileFrameMixin(GaussianConnectivityFields, GaussianRouteSemanticFieldsMixin):
    _deferred_orientations: bool = False
    export_profile: ClassVar[ExportProfile] = FAKEG_PROFILE
    writer_requirements: ClassVar[tuple[WriterMode, ...]] = FAKEG_MODES
    default_units: ClassVar[dict[str, UnitLike]] = {"standard_coords": atom_ureg.angstrom}
    standard_orientation_transformation_matrix: Array4x4 | None = Field(
        default=None,
        description="Transformation matrix to standard orientation, unit is `angstrom`",
        title="Transformation matrix to standard orientation",
    )
    standard_coords: PintArrayNx3 | None = Field(
        default=None,
        description="Atom coordinates with standard orientation, unit is `angstrom`",
        title="Atom coordinates with standard orientation",
    )

    @classmethod
    def _writer_fields_with_options(cls, source: Any, options: dict[str, Any]) -> dict[str, Any]:
        return project_fakeg_fields(source, options, cls.writer_requirements[0])

    @classmethod
    def adapt_writer_payload(
        cls, data: dict[str, Any], *, geometry_edits: Mapping[str, Any] | None = None
    ) -> dict[str, Any]:
        mode = cls.writer_requirements[0]
        # A geometry-free log can still have valid vibrational data. Report
        # the missing centers before Gaussian validates the mode count.
        for name in ("coords", "standard_coords"):
            if data.get(name) is not None and not len(data[name]):
                data.pop(name)
        missing = mode.missing_fields(data, groups=("atoms", "coords"))
        if missing:
            raise MissingExportData(
                "fakeG requires a non-empty geometry for each selected frame",
                *missing,
                hint="Supply a conformer or matching standard coordinates.",
            )
        # The Gaussian frame validator can recover input axes from a standard
        # orientation and its transformation, or use the standard axes alone.
        standard = data.get("standard_coords")
        if standard is not None:
            standard = borrowed_cartesian_positions(standard)
            if len(standard) != len(data["atoms"]):
                raise ValueError("fakeG requires one standard coordinate row per atom")
            data["standard_coords"] = standard
        coords = data.get("coords")
        if coords is not None and len(coords) != len(data["atoms"]):
            raise ValueError("fakeG requires one coordinate row per atom")
        missing = mode.missing_fields(data, groups=("state",))
        if missing:
            raise MissingExportData(
                "fakeG requires charge and multiplicity for its symbolic Z-matrix",
                *missing,
                hint="Set the electronic charge and spin multiplicity on the frame.",
            )
        # The common atom/coordinate fields already contain any geometry edits.
        # GJF stores its title as a section and its Link0 directives as commands.
        if isinstance(title := data.get("title_card"), Mapping):
            data["title_card"] = title.get("title_card", "")
        elif title is not None and hasattr(title, "title_card"):
            data["title_card"] = title.title_card
        if data.get("title_card"):
            # A lazy title may only have become available during projection.
            # Its normalization must not append to a source-owned comment list.
            data.pop("comments", None)
        if not data.get("options") and (link0 := data.get("link0_commands")) is not None:
            directives = GaussianLink0Commands.from_writer_value(link0).link0_keywords
            lines = "\n".join(command.checked_line() for command in directives).rstrip()
            data["options"] = lines or data.get("resources_raw") or ""
        return data

    @model_validator(mode="after")
    def _post_processing(self, info: ValidationInfo) -> Self:
        if info.context and info.context.get("defer_render"):
            self._deferred_orientations = True
            return self
        return self._resolve_orientations()

    def _ensure_input_orientation(self) -> None:
        """Recover missing coordinates without fitting a rotation or transforming modes."""
        frame = cast(_HasVibrations, self)
        if len(frame.coords) == len(frame.atoms):
            return
        if self.standard_coords is None:
            raise ValueError(
                "The number of atoms and coordinates do not match, "
                "and the standard orientation is not provided."
            )
        matrix = self.standard_orientation_transformation_matrix
        if matrix is None:
            frame.coords = self.standard_coords
        else:
            frame.coords = (
                invert_transform_coords(self.standard_coords.m_as("angstrom"), matrix)
                * atom_ureg.angstrom
            )

    def _resolve_orientations(self) -> Self:
        """Map positions and displacement vectors only when the log is needed."""
        typed_self = cast(_HasVibrations, self)
        if self.standard_coords is not None and len(typed_self.coords) == len(self.standard_coords):
            source = typed_self.coords.m_as("angstrom")
            target = self.standard_coords.m_as("angstrom")
            # A standard-only frame uses the same coordinates for both fields.
            # Revalidation cannot recover a missing input rotation from that copy.
            if not arrays_equal(source, target):
                self.standard_orientation_transformation_matrix = find_rigid_transform(
                    source, target
                )

        self._ensure_input_orientation()
        if (
            self.standard_coords is None
            and self.standard_orientation_transformation_matrix is not None
        ):
            self.standard_coords = (
                transform_coords(
                    typed_self.coords.m_as("angstrom"),
                    self.standard_orientation_transformation_matrix,
                )
                * atom_ureg.angstrom
            )
        if (
            self.standard_orientation_transformation_matrix is not None
            and typed_self.vibrations is not None
            and typed_self.vibrations.vibration_modes
            and typed_self.vibrations.orientation != "input"
        ):
            # model_validate and writer clones may receive already transformed
            # modes. Keep this projection idempotent and leave the caller's data intact.
            vibrations = typed_self.vibrations.model_copy()
            vibrations.transform_orientation(
                self.standard_orientation_transformation_matrix, inverse=True
            )
            vibrations.orientation = "input"
            typed_self.vibrations = vibrations

        return self

    def _check_fakeg_fields(self) -> None:
        """Check the numeric fields emitted by the log, without building its component tree."""
        # The target frame checks both orientations, site counts and vibration arrays.
        frame = cast(BaseCalcFrame, self)
        matrix = self.standard_orientation_transformation_matrix
        note_array_view(matrix)
        if frame.vibrations is not None:
            for name in frame.vibrations.default_units:
                note_array_view(getattr(frame.vibrations, name).m)
            for mode in frame.vibrations.vibration_modes:
                note_array_view(mode.m)
        if matrix is not None and not all_finite(matrix):
            raise ValueError("fakeG requires a finite orientation transformation")

        def scalar(value: Any, unit: str | None = None) -> None:
            if value is not None:
                number = value.m_as(unit) if unit else getattr(value, "m", value)
                if np.size(number) != 1 or not np.isfinite(number).all():
                    raise ValueError("fakeG requires finite numeric values")

        if frame.energies is not None:
            scalar(frame.energies.reference_energy, "hartree")
        spin = frame.total_spin
        if spin is not None and spin.spin_square is not None:
            scalar(spin.spin_square)
            scalar(spin.spin_quantum_number)
        thermal = frame.thermal_informations
        for name in ("temperature", "pressure"):
            value = getattr(frame, name)
            scalar(value if value is not None else getattr(thermal, name, None))
        if thermal is not None:
            for name in (
                "ZPVE",
                "TCE",
                "TCH",
                "TCG",
                "U_0",
                "U_T",
                "H_T",
                "G_T",
                "S",
                "C_V",
                "molecular_mass",
            ):
                scalar(getattr(thermal, name))
            for name in (
                "moments_of_inertia",
                "rotational_temperatures",
                "rotational_constants",
                "vibrational_temperatures",
            ):
                if (values := getattr(thermal, name)) is not None:
                    note_array_view(values.m)
                    # A linear rotor may use positive infinity as an overflow marker.
                    valid = (
                        all_finite(values.m)
                        if name == "vibrational_temperatures"
                        else all(
                            (np.isfinite(chunk) | np.isposinf(chunk)).all()
                            for chunk in iter_array_chunks(values.m)
                        )
                    )
                    if not valid:
                        raise ValueError(f"fakeG requires finite {name} values")
        if (status := frame.geometry_optimization_status) is not None:
            for name in ("max_force", "rms_force", "max_displacement", "rms_displacement"):
                value = getattr(status, name)
                if value is None:
                    continue
                for item in (value, getattr(status, name + "_threshold")):
                    if item is not None and not all_finite(getattr(item, "m", item)):
                        raise ValueError(f"fakeG requires finite convergence values for {name}")
        for duration in (
            frame.cpu_time,
            frame.wall_time if frame.wall_time is not None else frame.running_time,
        ):
            if duration is not None and not 0 <= float(duration.m) < math.inf:
                raise ValueError("fakeG requires finite, non-negative durations")

    def _prepare_export(self, **kwargs: Any) -> WriterPlan[str]:
        """Validate this record without fitting orientations or building the component tree."""
        if not cast(_HasVibrations, self).atoms:
            raise ValueError("fakeG requires a non-empty geometry for each selected frame")
        self._check_fakeg_fields()
        return WriterPlan(lambda: self._render(**kwargs))

    def _render(self, **kwargs: Any) -> str:
        """Render a log body. The file owns headers, Link1 boundaries and step numbers."""
        # Parsed frames have already resolved their orientations. Only a deferred
        # projection may replace borrowed fields without invalidating the source.
        if self._deferred_orientations:
            frame = cast(BaseCalcFrame, self)
            frame.coords = _log_positions(frame.coords)
            if self.standard_coords is not None:
                self.standard_coords = _log_positions(self.standard_coords)
            self._resolve_orientations()
            self._deferred_orientations = False
        return self.render_fakeg(**kwargs)

    @property
    def component_tree(self) -> G16ComponentTree:
        """Return a snapshot. Nested quantities and arrays can change in place."""
        tree = G16ComponentTreeBuilder.from_frame_data(self)
        for component in tree.iter_components(include_synthetic=True):
            component.payload = _rawify_payload(component.payload)
        tree.payloads_rawified = True
        return tree

    def render_fakeg(self, **kwargs) -> str:
        if not cast(_HasVibrations, self).atoms:
            raise ValueError("fakeG requires a non-empty geometry for each selected frame")
        return self.component_tree.render_fakeg(**kwargs)


class G16LogFileFrameMemory(
    MemoryStorageMixin, G16LogFileFrameMixin, BaseCalcFrame["G16LogFileFrameMemory"]
): ...


class G16LogFileFrameDisk(
    DiskStorageMixin, G16LogFileFrameMixin, BaseCalcFrame["G16LogFileFrameDisk"]
): ...


G16LogFileFrameMemory.model_rebuild()
G16LogFileFrameDisk.model_rebuild()
