"""
Author: TMJ
Date: 2025-07-26 19:08:33
LastEditors: TMJ
LastEditTime: 2026-06-30 16:05:44
Description: 请填写简介
"""

from collections.abc import Iterable, Iterator, Mapping, Sequence
from fractions import Fraction
from math import isfinite
from numbers import Integral, Real
from typing import Any, ClassVar, Literal, TypeAlias, cast, get_args, get_origin, overload

import numpy as np
import pandas as pd
from pint import DimensionalityError
from pint._typing import UnitLike
from pint.facets.numpy.quantity import NumpyQuantity
from pint.facets.plain import PlainQuantity
from pydantic import BaseModel, ConfigDict, Field, ValidationInfo, model_validator
from typing_extensions import Self

from molop.config import molopconfig, moloplogger
from molop.io.base_models._export_tracking import contains_array, track_field
from molop.io.base_models.summary import SummaryDict, normalize_summary_series
from molop.unit import atom_ureg, unit_transform
from molop.utils.functions import integer_index
from molop.utils.types import Array, PintArray, PintArray3, PintArrayN


PropertyScalarValue: TypeAlias = str | int | float | bool | PlainQuantity | PintArray | None
PropertyColumnValue: TypeAlias = (
    list[str | int | float | bool | None] | Array | PlainQuantity | PintArray
)
UnitlessDumpArrayMode: TypeAlias = Literal["list", "ndarray"]


_CANONICAL_UNIT_NAME_ALIASES: dict[str, str] = {
    "atomic_mass_unit": "unified_atomic_mass_unit",
    "dalton": "unified_atomic_mass_unit",
}


def _format_unit_exponent(exponent: Any) -> str:
    """Return a stable, ASCII exponent for a canonical unit label."""

    if isinstance(exponent, Integral):
        return str(int(exponent))
    if isinstance(exponent, Fraction):
        if exponent.denominator == 1:
            return str(exponent.numerator)
        return f"{exponent.numerator}/{exponent.denominator}"
    if isinstance(exponent, Real):
        numeric_exponent = float(exponent)
        if numeric_exponent.is_integer():
            return str(int(numeric_exponent))
        return format(numeric_exponent, ".15g")
    raise TypeError(f"Unsupported unit exponent type: {type(exponent).__name__}")


def _format_unit_term(unit_name: str, exponent: Any) -> str:
    normalized_name = _CANONICAL_UNIT_NAME_ALIASES.get(unit_name, unit_name)
    exponent_label = _format_unit_exponent(exponent)
    if exponent_label == "1":
        return normalized_name
    if "/" in exponent_label:
        exponent_label = f"({exponent_label})"
    return f"{normalized_name}^{exponent_label}"


def _canonical_unit_label(unit: Any) -> str:
    """Build a deterministic label without relying on Pint's display formatter."""

    units = getattr(unit, "_units", None)
    if units is None:
        raise TypeError(f"Expected a Pint unit, got {type(unit).__name__}")
    if not units:
        return "dimensionless"

    numerator: list[str] = []
    denominator: list[str] = []
    for unit_name, exponent in units.items():
        numeric_exponent = float(exponent)
        if numeric_exponent == 0:
            continue
        target = numerator if numeric_exponent > 0 else denominator
        target.append(_format_unit_term(str(unit_name), abs(exponent)))

    numerator_label = "*".join(sorted(numerator)) or "1"
    denominator = sorted(denominator)
    if not denominator:
        return numerator_label
    denominator_label = "*".join(denominator)
    if len(denominator) > 1:
        denominator_label = f"({denominator_label})"
    return f"{numerator_label}/{denominator_label}"


def mask_missing_values(value: Any) -> Any:
    """Mask NaN only for fields whose contract explicitly permits missing data.

    Keep numeric arrays internally; masked exports become JSON null, while
    infinities remain errors. This helper is opt-in, not a global NaN policy.
    """
    if isinstance(value, Mapping):
        return {key: mask_missing_values(item) for key, item in value.items()}
    if isinstance(value, PlainQuantity):
        return atom_ureg.Quantity(mask_missing_values(value.magnitude), value.units)
    if isinstance(value, np.ndarray) and value.dtype.kind in "fc":
        return np.ma.masked_where(np.isnan(value), value) if np.isnan(value).any() else value
    return value


def _dump_ndarray(item: np.ndarray, array_mode: UnitlessDumpArrayMode) -> Any:
    if array_mode == "ndarray" and item.dtype.kind in "biufc":
        if isinstance(item, np.ma.MaskedArray) and item.dtype.kind in "fc":
            return item.filled(np.nan).copy()
        return item.copy()
    if item.dtype.kind == "O":
        raise ValueError("object-dtype arrays are not supported by the public dump")
    if item.dtype.kind == "c":
        raise ValueError("complex arrays require array_mode='ndarray'")
    observed = item.compressed() if isinstance(item, np.ma.MaskedArray) else item
    if item.dtype.kind == "f" and not np.isfinite(observed).all():
        raise ValueError("non-finite array values are not valid JSON")
    return item.tolist()


def _dump_scalar(item: Any) -> Any:
    if isinstance(item, complex):
        raise ValueError("complex scalar values are not valid JSON")
    if isinstance(item, float) and not isfinite(item):
        raise ValueError("non-finite scalar values are not valid JSON")
    return item


def _quantity_sequence(key: Any, values: list | tuple) -> tuple[str | None, list | tuple]:
    """Give a quantity column one unit while retaining missing entries and order."""
    first = next((item for item in values if isinstance(item, PlainQuantity)), None)
    if first is None:
        return None, values
    unit = first.units
    if any(item is not None and not isinstance(item, PlainQuantity) for item in values):
        raise ValueError(f"{key!r} mixes quantities and values without units")
    if any(item is not None and item.units != unit for item in values):
        try:
            converted = [None if item is None else item.to(unit) for item in values]
        except DimensionalityError as exc:
            raise ValueError(f"{key!r} contains incompatible units") from exc
        values = tuple(converted) if isinstance(values, tuple) else converted
    return _canonical_unit_label(unit), values


def _equal_field(left: Any, right: Any) -> bool:
    """Compare data columns without coercing arrays to a scalar truth value."""
    if left is right:
        return True
    if isinstance(left, PlainQuantity) or isinstance(right, PlainQuantity):
        if not isinstance(left, PlainQuantity) or not isinstance(right, PlainQuantity):
            return False
        try:
            return _equal_field(left.magnitude, right.m_as(left.units))
        except DimensionalityError:
            return False
    if isinstance(left, np.ndarray) or isinstance(right, np.ndarray):
        if not isinstance(left, np.ndarray) or not isinstance(right, np.ndarray):
            return False
        if np.ma.isMaskedArray(left) or np.ma.isMaskedArray(right):
            if not np.array_equal(np.ma.getmaskarray(left), np.ma.getmaskarray(right)):
                return False
            left, right = np.ma.compressed(left), np.ma.compressed(right)
        numeric = left.dtype.kind in "fc" and right.dtype.kind in "fc"
        return bool(np.array_equal(left, right, equal_nan=numeric))
    if isinstance(left, (list, tuple)) and isinstance(right, type(left)):
        return len(left) == len(right) and all(
            _equal_field(a, b) for a, b in zip(left, right, strict=True)
        )
    if isinstance(left, dict) and isinstance(right, dict):
        return left.keys() == right.keys() and all(
            _equal_field(v, right[k]) for k, v in left.items()
        )
    return bool(left == right)


def _default_exclusions(value: Any, exclude: Any, round_trip: bool) -> Any:
    """Build a Pydantic exclusion tree without comparing arrays as booleans."""
    if exclude is True or exclude is Ellipsis:
        return exclude
    items: Iterable[tuple[Any, Any]]
    if isinstance(value, BaseModel):
        fields = type(value).model_fields
        items = ((key, vars(value)[key]) for key in fields if key in vars(value))
    elif isinstance(value, Mapping):
        fields = {}
        items = value.items()
    elif isinstance(value, (list, tuple)):
        fields = {}
        items = enumerate(value)
    else:
        return exclude

    mask: dict[Any, Any] = (
        dict(exclude) if isinstance(exclude, Mapping) else dict.fromkeys(exclude or (), True)
    )
    for key, current in items:
        if mask.get(key) is True or mask.get(key) is Ellipsis:
            continue
        field = fields.get(key) if isinstance(key, str) else None
        if (
            field is not None
            and not field.is_required()
            and not field.default_factory_takes_validated_data
            # A single literal can identify a union member, e.g. a GJF section.
            and not (
                round_trip
                and get_origin(field.annotation) is Literal
                and len(get_args(field.annotation)) == 1
            )
            # Reading a static default needs no copy. Pydantic's smart
            # deepcopy probes the truth value of empty NumPy/Pint arrays.
            and _equal_field(
                current,
                field.default
                if field.default_factory is None
                else field.get_default(call_default_factory=True),
            )
        ):
            mask[key] = True
            continue
        child = _default_exclusions(current, mask.get(key), round_trip)
        if child:
            mask[key] = child
    return mask or None


class BaseDataClassWithUnit(BaseModel):
    model_config = ConfigDict(arbitrary_types_allowed=True)
    default_units: ClassVar[dict[str, UnitLike]] = {}
    set_default_units: ClassVar[bool] = False
    _array_fields: ClassVar[frozenset[str]] = frozenset()

    def model_post_init(self, __context: Any) -> None:
        super().model_post_init(__context)
        self._track_arrays()

    def __setstate__(self, state: dict[str, Any]) -> None:
        super().__setstate__(state)
        # Older pickles contain ordinary arrays and lists.
        self._track_arrays()

    def _track_arrays(self) -> None:
        fields = self.__dict__
        for name in type(self)._array_fields:
            value = fields.get(name)
            if value is not None:
                object.__setattr__(self, name, track_field(value))

    def __setattr__(self, name: str, value: Any) -> None:
        super().__setattr__(name, value)
        # Assignment validators may convert units or replace the array.
        if name in type(self)._array_fields:
            object.__setattr__(self, name, track_field(self.__dict__[name]))

    def model_copy(self, *, update: Mapping[str, Any] | None = None, deep: bool = False) -> Self:
        if update:
            update = {
                key: track_field(value) if key in type(self)._array_fields else value
                for key, value in update.items()
            }
        return super().model_copy(update=update, deep=deep)

    def model_dump(self, **kwargs: Any) -> dict[str, Any]:
        """Keep standard field selection for models containing Pint or NumPy arrays."""
        if kwargs.pop("exclude_defaults", False):
            # Pydantic normally tests value == default, which can yield an array
            # or raise when the two shapes differ. Keep selection in Pydantic.
            kwargs["exclude"] = _default_exclusions(
                self, kwargs.get("exclude"), kwargs.get("round_trip", False)
            )
        return super().model_dump(**kwargs)

    def _dump_for_unitless_export(self, **kwargs: Any) -> dict[str, Any]:
        # Unitless exports still need JSON-safe missing values when computed
        # fields are skipped. Python round trips retain the raw array sentinels.
        if kwargs.pop("round_trip", False):
            kwargs["exclude_computed_fields"] = True
        return self.model_dump(**kwargs)

    def __eq__(self, other: object) -> bool:
        if type(other) is not type(self):
            return super().__eq__(other)
        # Include private state just as Pydantic does, but never ask a
        # dictionary to reduce a NumPy comparison to a single truth value.
        # Reading stored fields directly also avoids lazy property evaluation.
        missing = object()
        return self is other or (
            _equal_field(self.__pydantic_private__, other.__pydantic_private__)
            and _equal_field(self.__pydantic_extra__, other.__pydantic_extra__)
            and all(
                _equal_field(self.__dict__.get(key, missing), other.__dict__.get(key, missing))
                for key in type(self).model_fields
            )
        )

    @staticmethod
    def __unitless_dump__(
        item: Any,
        *,
        _include_units_in_keys: bool = False,
        _array_mode: UnitlessDumpArrayMode = "list",
        **kwargs,
    ) -> Any:
        if hasattr(item, "m") and hasattr(item, "units"):
            if isinstance(item.m, np.ndarray):
                return _dump_ndarray(item.m, _array_mode)
            if isinstance(item.m, np.generic):
                return _dump_scalar(item.m.item())
            else:
                return _dump_scalar(item.m)
        if isinstance(item, np.ndarray):
            return _dump_ndarray(item, _array_mode)
        if isinstance(item, np.generic):
            return _dump_scalar(item.item())
        if isinstance(item, list):
            return [
                BaseDataClassWithUnit.__unitless_dump__(
                    i,
                    _include_units_in_keys=_include_units_in_keys,
                    _array_mode=_array_mode,
                    **kwargs,
                )
                for i in item
            ]
        if isinstance(item, tuple):
            return tuple(
                BaseDataClassWithUnit.__unitless_dump__(
                    i,
                    _include_units_in_keys=_include_units_in_keys,
                    _array_mode=_array_mode,
                    **kwargs,
                )
                for i in item
            )
        if isinstance(item, Mapping):
            result: dict[Any, Any] = {}
            for key, value in item.items():
                unit = None
                if _include_units_in_keys:
                    if hasattr(value, "units"):
                        unit = _canonical_unit_label(value.units)
                    elif isinstance(value, list | tuple) and value:
                        unit, value = _quantity_sequence(key, value)
                dumped_key = f"{key} ({unit})" if unit is not None else key
                if dumped_key in result:
                    raise ValueError(f"Duplicate unit-annotated key {dumped_key!r}")
                result[dumped_key] = BaseDataClassWithUnit.__unitless_dump__(
                    value,
                    _include_units_in_keys=_include_units_in_keys,
                    _array_mode=_array_mode,
                    **kwargs,
                )
            return result
        if isinstance(item, BaseDataClassWithUnit):
            if _include_units_in_keys:
                return item.to_unitless_dump_with_unit_keys(array_mode=_array_mode, **kwargs)
            return item.to_unitless_dump(**kwargs)
        return _dump_scalar(item)

    def to_unitless_dump(self, **kwargs) -> dict[str, Any]:
        """
        Parameters:
            kwargs:
                follow the same format as
                [`model_dump`](https://docs.pydantic.dev/latest/concepts/serialization/) method.
        """
        return self.__unitless_dump__(self._dump_for_unitless_export(**kwargs), **kwargs)

    def _materialize_unitless_dump_with_unit_keys(self, **kwargs: Any) -> None:
        """Materialize lazy public fields needed by the export dump."""

    def to_unitless_dump_with_unit_keys(
        self,
        *,
        array_mode: UnitlessDumpArrayMode = "list",
        **kwargs,
    ) -> dict[str, Any]:
        """Dump magnitudes and include each quantity's unit in its mapping key.

        Keys use ``field (unit)`` with deterministic canonical unit labels.
        Quantity sequences use the first non-missing quantity's unit. Incompatible
        units and collisions between generated keys raise ``ValueError``.
        Numeric arrays become JSON-safe lists by default. Pass
        ``array_mode="ndarray"`` to retain independent ndarray copies for
        binary sidecars. ``kwargs`` are forwarded unchanged to
        :meth:`pydantic.BaseModel.model_dump` before quantities are converted,
        preserving its ``include`` and ``exclude`` semantics.
        """

        if array_mode not in {"list", "ndarray"}:
            raise ValueError("array_mode must be 'list' or 'ndarray'")
        self._materialize_unitless_dump_with_unit_keys(**kwargs)
        return BaseDataClassWithUnit.__unitless_dump__(
            self._dump_for_unitless_export(**kwargs),
            _include_units_in_keys=True,
            _array_mode=array_mode,
        )

    @model_validator(mode="after")
    def __unit_transform__(self, info: ValidationInfo) -> Self:
        force_unit_transform = molopconfig.force_unit_transform
        if info.context is not None and "force_unit_transform" in info.context:
            configured_value = info.context["force_unit_transform"]
            if configured_value is not None:
                force_unit_transform = bool(configured_value)
        if self.set_default_units or force_unit_transform:
            self._transform_units(self.default_units)
            if moloplogger.isEnabledFor(10):
                moloplogger.debug(f"Data class {self.__class__.__name__} parsed.")
        return self

    def _transform_units(self, unit_dict: Mapping[str, UnitLike]) -> None:
        for key, unit in unit_dict.items():
            if hasattr(self, key):
                setattr(self, key, unit_transform(getattr(self, key), unit))

    def to_summary_series(self, **kwargs) -> pd.Series:
        return normalize_summary_series(pd.Series(self.to_summary_dict(**kwargs)))

    def to_summary_dict(self, **kwargs) -> SummaryDict:
        return {}

    @classmethod
    def __pydantic_init_subclass__(cls, **kwargs):
        super().__pydantic_init_subclass__(**kwargs)
        cls._array_fields = frozenset(
            name for name, field in cls.model_fields.items() if contains_array(field.annotation)
        )
        final_default_units: dict[str, UnitLike] = {}
        for base in reversed(cls.__mro__):
            if hasattr(base, "default_units"):
                base_default_units = getattr(base, "default_units", {})
                final_default_units.update(base_default_units)
        cls.default_units = final_default_units


class PropertyPoint(BaseDataClassWithUnit):
    label: str | None = Field(default=None, description="Point label or identifier")
    value: PlainQuantity | PintArray | float | None = Field(
        default=None, description="Point value, stored as a pint quantity or dimensionless float"
    )
    uncertainty: PlainQuantity | PintArray | float | None = Field(
        default=None,
        description="Optional uncertainty, stored as a pint quantity or dimensionless float",
    )
    metadata: dict[str, Any] = Field(default_factory=dict, description="Extra point metadata")


class PropertySeries(BaseDataClassWithUnit, Sequence[PropertyPoint]):
    points: list[PropertyPoint] = Field(default_factory=list, description="Ordered property points")
    axis_label: str | None = Field(default=None, description="Independent-axis label")
    value_label: str | None = Field(default=None, description="Dependent-axis label")
    metadata: dict[str, Any] = Field(default_factory=dict, description="Series-level metadata")

    def __iter__(self) -> Iterator[PropertyPoint]:  # type: ignore[override]
        return iter(self.points)

    def __len__(self) -> int:
        return len(self.points)

    @overload
    def __getitem__(self, index: int) -> PropertyPoint: ...

    @overload
    def __getitem__(self, index: slice) -> list[PropertyPoint]: ...

    def __getitem__(self, index: int | slice) -> PropertyPoint | list[PropertyPoint]:
        return self.points[index]


class TensorProperty(BaseDataClassWithUnit):
    label: str | None = Field(default=None, description="Property label")
    tensor: PintArray | Array | None = Field(default=None, description="Tensor payload")
    frame: str | None = Field(default=None, description="Reference frame")
    metadata: dict[str, Any] = Field(default_factory=dict, description="Extra tensor metadata")


class PropertyTable(BaseDataClassWithUnit):
    columns: dict[str, PropertyColumnValue] = Field(
        default_factory=dict,
        description="Column-oriented property table. Quantity columns keep pint units.",
    )
    row_labels: list[str] = Field(default_factory=list, description="Optional row labels")
    metadata: dict[str, Any] = Field(default_factory=dict, description="Table-level metadata")

    @staticmethod
    def _column_length(column: PropertyColumnValue) -> int:
        if isinstance(column, list | np.ndarray):
            return len(column)
        magnitude = column.magnitude
        if isinstance(magnitude, np.ndarray) and magnitude.ndim:
            return len(magnitude)
        return 1

    @staticmethod
    def _column_item(column: PropertyColumnValue, row_index: int) -> PropertyScalarValue:
        if isinstance(column, list):
            return column[row_index]
        if isinstance(column, np.ndarray):
            item = column[row_index]
            if np.ma.is_masked(item):
                return None
            if isinstance(item, np.generic):
                return cast(PropertyScalarValue, item.item())
            return cast(PropertyScalarValue, item)
        if np.ndim(column.magnitude) == 0:
            return None if np.ma.is_masked(column.magnitude) else column
        value = cast(NumpyQuantity, column)[row_index]
        return None if np.ma.is_masked(value.magnitude) else cast(PropertyScalarValue, value)

    @model_validator(mode="after")
    def validate_property_table(self) -> Self:
        if not self.columns:
            return self
        column_lengths = {
            name: self._column_length(column) for name, column in self.columns.items()
        }
        expected_length = next(iter(column_lengths.values()))
        mismatched = {
            name: length for name, length in column_lengths.items() if length != expected_length
        }
        if mismatched:
            raise ValueError(f"PropertyTable columns have inconsistent lengths: {mismatched}")
        if self.row_labels and len(self.row_labels) != expected_length:
            raise ValueError(
                f"PropertyTable row_labels length {len(self.row_labels)} does not match "
                f"column length {expected_length}"
            )
        return self

    def __len__(self) -> int:
        if not self.columns:
            return 0
        return self._column_length(next(iter(self.columns.values())))

    def __getitem__(self, column_name: str) -> PropertyColumnValue:
        return self.columns[column_name]

    @property
    def column_names(self) -> list[str]:
        return list(self.columns)

    def row(self, row_index: int) -> dict[str, PropertyScalarValue]:
        row_index = integer_index(row_index, message="PropertyTable row index must be an integer")
        if row_index < 0:
            row_index += len(self)
        if row_index < 0 or row_index >= len(self):
            raise IndexError(f"PropertyTable row index {row_index} out of range")

        row_data: dict[str, PropertyScalarValue] = {}
        for column_name, column in self.columns.items():
            row_data[column_name] = self._column_item(column, row_index)
        return row_data


class PropertyTransition(BaseDataClassWithUnit):
    label: str | None = Field(default=None, description="Transition label")
    initial_state: int | None = Field(default=None, description="Initial state index")
    final_state: int | None = Field(default=None, description="Final state index")
    energy: PlainQuantity | None = Field(default=None, description="Transition energy")
    wavelength: PlainQuantity | None = Field(default=None, description="Transition wavelength")
    oscillator_strength: float | None = Field(default=None, description="Oscillator strength")
    rotatory_strength: float | None = Field(default=None, description="Rotatory strength")
    transition_dipole: PintArray3 | None = Field(default=None, description="Transition dipole")
    properties: dict[str, PropertyScalarValue] = Field(
        default_factory=dict, description="Extra transition properties"
    )


class SpectralBand(BaseDataClassWithUnit):
    label: str | None = Field(default=None, description="Band label")
    center: PlainQuantity | None = Field(default=None, description="Band center")
    width: PlainQuantity | None = Field(default=None, description="Band width")
    intensity: PlainQuantity | float | None = Field(default=None, description="Band intensity")
    assignment: str | None = Field(default=None, description="Band assignment")
    metadata: dict[str, Any] = Field(default_factory=dict, description="Extra band metadata")


class Spectrum(BaseDataClassWithUnit):
    label: str | None = Field(default=None, description="Spectrum label")
    x_label: str | None = Field(default=None, description="X-axis label")
    y_label: str | None = Field(default=None, description="Y-axis label")
    bands: list[SpectralBand] = Field(default_factory=list, description="Spectrum bands")
    transitions: list[PropertyTransition] = Field(
        default_factory=list, description="Resolved transitions"
    )
    metadata: dict[str, Any] = Field(default_factory=dict, description="Spectrum metadata")


class PropertyBundle(BaseDataClassWithUnit):
    scalar_properties: dict[str, PropertyScalarValue] = Field(
        default_factory=dict, description="Scalar results"
    )
    vector_properties: dict[str, PintArrayN] = Field(
        default_factory=dict, description="Vector results"
    )
    tensor_properties: dict[str, TensorProperty] = Field(
        default_factory=dict, description="Tensor-valued results"
    )
    tables: dict[str, PropertyTable] = Field(default_factory=dict, description="Tabular results")
    spectra: dict[str, Spectrum] = Field(default_factory=dict, description="Spectral results")
    series: dict[str, PropertySeries] = Field(default_factory=dict, description="Generic series")
    transitions: dict[str, list[PropertyTransition]] = Field(
        default_factory=dict, description="Transition collections"
    )
    metadata: dict[str, Any] = Field(default_factory=dict, description="Bundle metadata")
