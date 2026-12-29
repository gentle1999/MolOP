"""Vibrational analysis data classes."""

from __future__ import annotations

from collections.abc import Iterator, Sequence
from typing import Any, ClassVar, Literal, cast, overload

import numpy as np
from pint._typing import UnitLike
from pint.facets.plain import PlainQuantity
from pydantic import Field, StrictBool, computed_field, field_validator, model_validator
from typing_extensions import Self

from molop.io.base_models.Bases import BaseDataClassWithUnit, SpectralBand, Spectrum
from molop.io.base_models.summary import (
    SummaryDict,
    summary_column,
    summary_dict_from_fields,
)
from molop.io.frame_selection import integer_indices
from molop.unit import atom_ureg, unit_transform
from molop.utils.arrays import all_finite
from molop.utils.functions import invert_transform_displacements, transform_displacements
from molop.utils.types import Integer, PintArrayN, PintArrayNx3


class Vibration(BaseDataClassWithUnit):
    default_units: ClassVar[dict[str, UnitLike]] = {
        "frequency": atom_ureg.cm_1,
        "reduced_mass": atom_ureg.amu,
        "force_constant": atom_ureg.Unit("mdyne/angstrom"),
        "IR_intensity": atom_ureg.Unit("km/mol"),
        "vibration_mode": atom_ureg.angstrom,
        "raman_activity": atom_ureg.Unit("angstrom**4/amu"),
        "raman_scattering_cross_section": atom_ureg.Unit("angstrom**2/steradian"),
        "raman_depolarization_ratio": atom_ureg.dimensionless,
        "raman_depolarization_ratio_polarized": atom_ureg.dimensionless,
        "raman_depolarization_ratio_unpolarized": atom_ureg.dimensionless,
    }
    set_default_units: ClassVar[bool] = True

    mode_index: Integer | None = Field(
        default=None, ge=0, description="Stable 0-based internal mode index"
    )
    source_mode_index: Integer | None = Field(
        default=None, ge=0, description="Original printed mode number, when available"
    )
    reported_imaginary: StrictBool | None = Field(
        default=None,
        description="Whether the source explicitly marks this mode as imaginary",
        exclude_if=lambda x: x is None,
    )
    atom_order: Literal["source"] | None = None
    normalization: Literal["unknown", "source_program"] | None = None
    mass_weighting: Literal["unknown", "mass_weighted", "not_mass_weighted"] | None = None
    source_program: str | None = Field(default=None, description="Program producing these modes")
    frequency_method: str | None = None
    raman_activity_method: str | None = None
    orientation: Literal["input", "standard", "source", "unknown"] = "unknown"

    frequency: PlainQuantity | None = Field(
        default=None,
        description="Frequency of each mode, unit is `cm^-1`",
        exclude_if=lambda x: x is None,
    )
    reduced_mass: PlainQuantity | None = Field(
        default=None,
        description="Reduced mass of each mode, unit is `amu`",
        exclude_if=lambda x: x is None,
    )
    force_constant: PlainQuantity | None = Field(
        default=None,
        description="Force constant of each mode, unit is `mdyne/angstrom`",
        exclude_if=lambda x: x is None,
    )
    IR_intensity: PlainQuantity | None = Field(
        default=None,
        description="IR intensity of each mode, unit is `km/mol`",
        exclude_if=lambda x: x is None,
    )
    vibration_mode: PintArrayNx3 = Field(
        default=np.zeros((0, 3)) * atom_ureg.angstrom,
        description="Vibration mode of each mode, unit is `angstrom`",
        exclude_if=lambda x: len(x) == 0,
    )
    raman_activity: PlainQuantity | None = Field(
        default=None,
        description="Raman scattering activity, unit is `angstrom^4/amu`",
        exclude_if=lambda x: x is None,
    )
    raman_scattering_cross_section: PlainQuantity | None = Field(
        default=None,
        description="Differential Raman scattering cross section in angstrom^2/sr",
        exclude_if=lambda x: x is None,
    )
    raman_depolarization_ratio: PlainQuantity | None = Field(
        default=None,
        description="Dimensionless Raman depolarization ratio; source polarization unspecified",
        exclude_if=lambda x: x is None,
    )
    raman_depolarization_ratio_polarized: PlainQuantity | None = Field(
        default=None,
        description="Raman depolarization ratio for plane-polarized incident light (P)",
        exclude_if=lambda x: x is None,
    )
    raman_depolarization_ratio_unpolarized: PlainQuantity | None = Field(
        default=None,
        description="Raman depolarization ratio for unpolarized incident light (U)",
        exclude_if=lambda x: x is None,
    )

    @computed_field()  # type: ignore[prop-decorator]
    @property
    def is_imaginary(self) -> bool:
        return bool(
            self.reported_imaginary
            or (self.frequency is not None and cast(Any, self.frequency) < 0)
        )

    def to_summary_dict(self, **kwargs) -> SummaryDict:
        return summary_dict_from_fields(self, "Vibration", **kwargs)

    def transform_orientation(
        self, transformation_matrix: np.ndarray, inverse: bool = False
    ) -> None:
        if inverse:
            mode = cast(Any, self.vibration_mode)
            self.vibration_mode = (
                invert_transform_displacements(mode.m, transformation_matrix) * mode.u
            )
        else:
            mode = cast(Any, self.vibration_mode)
            self.vibration_mode = transform_displacements(mode.m, transformation_matrix) * mode.u


def compatible_mode_count(atom_count: int, mode_count: int) -> bool:
    """Accept nonlinear, linear, and translation-only projections of Cartesian modes."""
    return 3 * atom_count - mode_count in (6, 5, 3)


class Vibrations(BaseDataClassWithUnit, Sequence[Vibration]):
    default_units: ClassVar[dict[str, UnitLike]] = {
        "frequencies": atom_ureg.cm_1,
        "reduced_masses": atom_ureg.amu,
        "force_constants": atom_ureg.Unit("mdyne/angstrom"),
        "IR_intensities": atom_ureg.Unit("km/mol"),
        "raman_activities": atom_ureg.Unit("angstrom**4/amu"),
        "raman_scattering_cross_sections": atom_ureg.Unit("angstrom**2/steradian"),
        "raman_depolarization_ratios": atom_ureg.dimensionless,
        "raman_depolarization_ratios_polarized": atom_ureg.dimensionless,
        "raman_depolarization_ratios_unpolarized": atom_ureg.dimensionless,
    }
    set_default_units: ClassVar[bool] = True

    frequencies: PintArrayN = Field(
        default=np.array([]) * atom_ureg.cm_1,
        description="Frequency of each mode, unit is `cm^-1`",
        exclude_if=lambda x: len(x) == 0,
    )
    reduced_masses: PintArrayN = Field(
        default=np.array([]) * atom_ureg.amu,
        description="Reduced mass of each mode, unit is `amu`",
        exclude_if=lambda x: len(x) == 0,
    )
    force_constants: PintArrayN = Field(
        default=np.array([]) * atom_ureg.mdyne / atom_ureg.angstrom,
        description="Force constant of each mode, unit is `mdyne/angstrom`",
        exclude_if=lambda x: len(x) == 0,
    )
    IR_intensities: PintArrayN = Field(
        default=np.array([]) * atom_ureg.km / atom_ureg.mol,
        description="IR intensity of each mode, unit is `km/mol`",
        exclude_if=lambda x: len(x) == 0,
    )
    vibration_modes: list[PintArrayNx3] = Field(
        default_factory=list,
        description="Vibration mode of each mode, unit is `angstrom`",
        exclude_if=lambda x: len(x) == 0,
    )
    raman_activities: PintArrayN = Field(
        default=np.array([]) * atom_ureg.angstrom**4 / atom_ureg.amu,
        description="Raman scattering activity of each mode, unit is `angstrom^4/amu`",
        exclude_if=lambda x: len(x) == 0,
    )
    raman_scattering_cross_sections: PintArrayN = Field(
        default=np.array([]) * atom_ureg.Unit("angstrom**2/steradian"),
        description="Differential Raman scattering cross sections in angstrom^2/sr",
        exclude_if=lambda x: len(x) == 0,
    )
    raman_depolarization_ratios: PintArrayN = Field(
        default=np.array([]) * atom_ureg.dimensionless,
        description="Raman depolarization ratios whose source polarization is unspecified",
        exclude_if=lambda x: len(x) == 0,
    )
    raman_depolarization_ratios_polarized: PintArrayN = Field(
        default=np.array([]) * atom_ureg.dimensionless,
        description="Raman depolarization ratios for plane-polarized incident light (P)",
        exclude_if=lambda x: len(x) == 0,
    )
    raman_depolarization_ratios_unpolarized: PintArrayN = Field(
        default=np.array([]) * atom_ureg.dimensionless,
        description="Raman depolarization ratios for unpolarized incident light (U)",
        exclude_if=lambda x: len(x) == 0,
    )
    mode_indices: list[Integer] = Field(
        default_factory=list,
        description="Stable 0-based internal mode index for each stored mode",
        exclude_if=lambda x: len(x) == 0,
    )
    source_mode_indices: list[Integer | None] = Field(
        default_factory=list, description="Original printed mode numbers; None for unnumbered modes"
    )
    reported_imaginary: list[StrictBool] = Field(
        default_factory=list,
        description="Source imaginary-mode markers in stored order, empty when unavailable",
        exclude_if=lambda x: len(x) == 0,
    )
    source_program: str | None = Field(default=None, description="Program producing these modes")
    frequency_method: str | None = Field(
        default=None, description="Printed method used for frequencies"
    )
    raman_activity_method: str | None = Field(
        default=None, description="Printed method used for Raman activities"
    )
    orientation: Literal["input", "standard", "source", "unknown"] = "unknown"

    axis_order: tuple[Literal["mode"], Literal["atom"], Literal["cartesian"]] | None = Field(
        default=None,
        description="Axis order of the conceptual stacked vibration_modes array",
        exclude_if=lambda x: x is None,
    )
    atom_order: Literal["source"] | None = Field(
        default=None,
        description="Atom ordering used by vibration_modes",
        exclude_if=lambda x: x is None,
    )
    normalization: Literal["unknown", "source_program"] | None = Field(
        default=None,
        description="Normalization convention of vibration_modes",
        exclude_if=lambda x: x is None,
    )
    mass_weighting: Literal["unknown", "mass_weighted", "not_mass_weighted"] | None = Field(
        default=None,
        description="Mass-weighting convention of vibration_modes",
        exclude_if=lambda x: x is None,
    )

    @field_validator("vibration_modes")
    @classmethod
    def normalize_displacement_units(cls, modes: list[PintArrayNx3]) -> list[PintArrayNx3]:
        return [cast(PintArrayNx3, unit_transform(mode, atom_ureg.angstrom)) for mode in modes]

    @model_validator(mode="after")
    def validate_mode_metadata(self) -> Self:
        mode_count = len(self.frequencies)
        for name in (
            "frequencies",
            "reduced_masses",
            "force_constants",
            "IR_intensities",
            "raman_activities",
            "raman_scattering_cross_sections",
            "raman_depolarization_ratios",
            "raman_depolarization_ratios_polarized",
            "raman_depolarization_ratios_unpolarized",
        ):
            values = getattr(self, name)
            if len(values) not in (0, mode_count):
                raise ValueError(f"{name} must match frequencies")
            if not all_finite(values.magnitude):
                raise ValueError(f"{name} must contain only finite values")
        if not self.mode_indices and mode_count:
            self.mode_indices = list(range(mode_count))
        if not self.source_mode_indices:
            self.source_mode_indices = [None] * mode_count
        if len(self.source_mode_indices) != mode_count:
            raise ValueError("source_mode_indices must match frequencies")
        if self.reported_imaginary and len(self.reported_imaginary) != mode_count:
            raise ValueError("reported_imaginary must match frequencies")
        printed = [index for index in self.source_mode_indices if index is not None]
        if len(set(printed)) != len(printed) or any(index < 0 for index in printed):
            raise ValueError("Printed source_mode_indices must be unique and non-negative")
        if self.mode_indices and len(self.mode_indices) != mode_count:
            raise ValueError("mode_indices must match frequencies")
        if len(set(self.mode_indices)) != len(self.mode_indices) or any(
            index < 0 for index in self.mode_indices
        ):
            raise ValueError("mode_indices must be unique non-negative indices")
        if self.vibration_modes:
            if len(self.vibration_modes) != mode_count:
                raise ValueError("vibration_modes must match frequencies")
            mode_shapes = {tuple(mode.shape) for mode in self.vibration_modes}
            if len(mode_shapes) != 1 or next(iter(mode_shapes))[-1:] != (3,):
                raise ValueError("vibration_modes must share an (atom, 3) shape")
            if any(not all_finite(mode.magnitude) for mode in self.vibration_modes):
                raise ValueError("vibration_modes must contain only finite values")
            self.axis_order = self.axis_order or ("mode", "atom", "cartesian")
            self.atom_order = self.atom_order or "source"
            self.normalization = self.normalization or "unknown"
            self.mass_weighting = self.mass_weighting or "unknown"
        return self

    def __iter__(self) -> Iterator[Vibration]:  # type: ignore[override]
        for i in range(len(self)):
            yield self[i]

    @overload
    def __getitem__(self, frame: int) -> Vibration: ...

    @overload
    def __getitem__(self, frame: slice) -> list[Vibration]: ...

    @overload
    def __getitem__(self, frame: Sequence) -> list[Vibration]: ...

    def __getitem__(self, frame: int | slice | Sequence) -> Vibration | list[Vibration]:
        if isinstance(frame, slice):
            return [self[idx] for idx in range(*frame.indices(len(self)))]
        selected = integer_indices(frame, parameter_name="vibration index")
        if isinstance(selected, list):
            return [self[idx] for idx in selected]
        index = range(len(self))[selected]
        item_dict: dict[str, Any] = {}
        item_dict.update(
            mode_index=self.mode_indices[index],
            source_mode_index=self.source_mode_indices[index],
            source_program=self.source_program,
            frequency_method=self.frequency_method,
            raman_activity_method=self.raman_activity_method,
            orientation=self.orientation,
            atom_order=self.atom_order,
            normalization=self.normalization,
            mass_weighting=self.mass_weighting,
        )
        if self.reported_imaginary:
            item_dict["reported_imaginary"] = self.reported_imaginary[index]
        if len(self.frequencies) > index:
            item_dict["frequency"] = self.frequencies[index]
        if len(self.reduced_masses) > index:
            item_dict["reduced_mass"] = self.reduced_masses[index]
        if len(self.force_constants) > index:
            item_dict["force_constant"] = self.force_constants[index]
        if len(self.IR_intensities) > index:
            item_dict["IR_intensity"] = self.IR_intensities[index]
        if len(self.vibration_modes) > index:
            item_dict["vibration_mode"] = self.vibration_modes[index]
        if len(self.raman_activities) > index:
            item_dict["raman_activity"] = self.raman_activities[index]
        if len(self.raman_scattering_cross_sections) > index:
            item_dict["raman_scattering_cross_section"] = self.raman_scattering_cross_sections[
                index
            ]
        if len(self.raman_depolarization_ratios) > index:
            item_dict["raman_depolarization_ratio"] = self.raman_depolarization_ratios[index]
        if len(self.raman_depolarization_ratios_polarized) > index:
            item_dict["raman_depolarization_ratio_polarized"] = (
                self.raman_depolarization_ratios_polarized[index]
            )
        if len(self.raman_depolarization_ratios_unpolarized) > index:
            item_dict["raman_depolarization_ratio_unpolarized"] = (
                self.raman_depolarization_ratios_unpolarized[index]
            )
        return Vibration.model_validate(item_dict)

    def __len__(self) -> int:
        return len(self.frequencies)

    @property
    def num_imaginary(self) -> int:
        return len(self.imaginary_idxs)

    @property
    def imaginary_idxs(self) -> list[int]:
        # At the precision of the source table an imaginary frequency can
        # print as zero. Preserve the measured number and its label separately.
        mask = self.frequencies.magnitude < 0
        if self.reported_imaginary:
            mask = np.logical_or(mask, self.reported_imaginary)
        return np.flatnonzero(mask).tolist()

    @property
    def imaginary_vibrations(self) -> Vibrations:
        imaginary_idxs = self.imaginary_idxs
        payload = self.model_dump(exclude_computed_fields=True)
        for field in (
            "frequencies",
            "reduced_masses",
            "force_constants",
            "IR_intensities",
            "raman_activities",
            "raman_scattering_cross_sections",
            "raman_depolarization_ratios",
            "raman_depolarization_ratios_polarized",
            "raman_depolarization_ratios_unpolarized",
        ):
            values = getattr(self, field)
            if len(values):
                payload[field] = values[imaginary_idxs]
        payload["mode_indices"] = [self.mode_indices[i] for i in imaginary_idxs]
        payload["source_mode_indices"] = [self.source_mode_indices[i] for i in imaginary_idxs]
        if self.reported_imaginary:
            payload["reported_imaginary"] = [self.reported_imaginary[i] for i in imaginary_idxs]
        payload["vibration_modes"] = (
            [self.vibration_modes[i] for i in imaginary_idxs] if self.vibration_modes else []
        )
        return self.model_validate(payload)

    def transform_orientation(
        self, transformation_matrix: np.ndarray, inverse: bool = False
    ) -> None:
        if inverse:
            self.vibration_modes = [
                invert_transform_displacements(cast(Any, mode).m, transformation_matrix)
                * cast(Any, mode).u
                for mode in self.vibration_modes
            ]
        else:
            self.vibration_modes = [
                transform_displacements(cast(Any, mode).m, transformation_matrix)
                * cast(Any, mode).u
                for mode in self.vibration_modes
            ]

    def _mode_metadata(self, index: int) -> dict[str, Any]:
        return {
            **(
                {"reported_imaginary": self.reported_imaginary[index]}
                if self.reported_imaginary
                else {}
            ),
            "mode_index": self.mode_indices[index],
            "source_mode_index": self.source_mode_indices[index],
            "source_program": self.source_program,
            "frequency_method": self.frequency_method,
            "raman_activity_method": self.raman_activity_method,
            "orientation": self.orientation,
            "normalization": self.normalization,
            "mass_weighting": self.mass_weighting,
            "atom_order": self.atom_order,
        }

    def to_ir_spectrum(self, label: str = "IR") -> Spectrum:
        bands: list[SpectralBand] = []
        for mode_idx, frequency in enumerate(self.frequencies):
            intensity = (
                cast(Any, self.IR_intensities)[mode_idx]
                if len(self.IR_intensities) > mode_idx
                else None
            )
            bands.append(
                SpectralBand(
                    label=f"mode {self.mode_indices[mode_idx]}",
                    center=frequency,
                    intensity=intensity,
                    metadata=self._mode_metadata(mode_idx),
                )
            )
        return Spectrum(
            label=label,
            x_label="wavenumber",
            y_label="IR intensity",
            bands=bands,
            metadata={"source": "Vibrations"},
        )

    def to_raman_spectrum(self, label: str = "Raman") -> Spectrum:
        """Expose Raman activities without assuming an experimental setup."""
        bands: list[SpectralBand] = []
        for index, frequency in enumerate(self.frequencies):
            metadata: dict[str, Any] = self._mode_metadata(index)
            if len(self.raman_depolarization_ratios):
                metadata["depolarization_ratio"] = float(
                    self.raman_depolarization_ratios[index].magnitude
                )
                metadata["depolarization_convention"] = "unspecified"
            for polarization in ("polarized", "unpolarized"):
                values = getattr(self, f"raman_depolarization_ratios_{polarization}")
                if len(values):
                    metadata[f"depolarization_ratio_{polarization}"] = float(
                        values[index].magnitude
                    )
            bands.append(
                SpectralBand(
                    label=f"mode {self.mode_indices[index]}",
                    center=frequency,
                    intensity=self.raman_activities[index] if len(self.raman_activities) else None,
                    metadata=metadata,
                )
            )
        return Spectrum(
            label=label,
            x_label="wavenumber",
            y_label="Raman activity",
            bands=bands,
            metadata={"source": "Vibrations"},
        )

    def to_summary_dict(self, **kwargs) -> SummaryDict:
        return {
            summary_column("Vibration", "num_imaginary"): self.num_imaginary,
            summary_column("Vibration", "num_vibrations"): len(self),
        }


__all__ = ["Vibration", "Vibrations", "compatible_mode_count"]
