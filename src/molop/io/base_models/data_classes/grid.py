"""Scalar fields sampled on a uniform, possibly skew, three-dimensional lattice."""

from __future__ import annotations

from math import isfinite
from typing import TYPE_CHECKING, Any, Literal

import numpy as np
from pint import DimensionalityError
from pint.facets.plain import PlainQuantity, PlainUnit
from pydantic import ConfigDict, Field, ValidationInfo, field_validator, model_validator
from typing_extensions import Self

from molop.io.base_models._export_tracking import as_native_array
from molop.io.base_models.Bases import BaseDataClassWithUnit
from molop.unit import atom_ureg
from molop.utils.arrays import all_finite
from molop.utils.types import Array, Integer, PintArray3, PintArray3x3


if TYPE_CHECKING:
    from collections.abc import Sequence

    from numpy.typing import ArrayLike


GridKind = Literal[
    "unknown", "orbital", "electron_density", "spin_density", "electrostatic_potential"
]
_Orientation = Literal["source", "input", "standard"]
_UNITS = {
    "orbital": "bohr**(-1.5)",
    "electron_density": "bohr**-3",
    "spin_density": "bohr**-3",
    "electrostatic_potential": "hartree / elementary_charge",
}


def atomic_grid_values(values: PlainQuantity, kind: str) -> np.ndarray:
    """Convert a field to the atomic units associated with its declared kind."""
    if kind not in _UNITS:
        raise ValueError("Specify the grid kind for values with units")
    try:
        return as_native_array(values.m_as(_UNITS[kind]))
    except DimensionalityError as exc:
        raise ValueError(f"Incompatible units for {kind} values") from exc


class ScalarGrid(BaseDataClassWithUnit):
    """Values at `origin + [i, j, k] @ axes`, with optional channels last.

    Bare lengths are in Bohr. Values follow the atomic units of the declared
    field. Leave the kind unknown for a source with no reliable field label.
    """

    model_config = ConfigDict(extra="forbid", revalidate_instances="always")
    origin: PintArray3
    axes: PintArray3x3 = Field(description="One step vector per row, in x/y/z index order")
    kind: GridKind = "unknown"
    values: Array = Field(repr=False)
    channel_ids: tuple[Integer, ...] | None = Field(
        default=None, description="Dataset identifiers in source order, often MO numbers"
    )
    nuclear_charges: tuple[float, ...] | None = Field(
        default=None, description="Effective nuclear charges in source atom order"
    )
    orientation: _Orientation = "source"

    if TYPE_CHECKING:
        # The validators accept bare arrays as well as Pint quantities. After
        # validation the lengths always carry units and values are an ndarray.
        def __init__(
            self,
            *,
            origin: ArrayLike | PlainQuantity,
            axes: ArrayLike | PlainQuantity,
            values: ArrayLike | PlainQuantity,
            kind: GridKind = "unknown",
            channel_ids: Sequence[int] | None = None,
            nuclear_charges: Sequence[float] | None = None,
            orientation: _Orientation = "source",
        ) -> None: ...

    @field_validator("origin", "axes", mode="before")
    @classmethod
    def _length(cls, value: Any) -> Any:
        try:
            values = value.m_as("bohr") if isinstance(value, PlainQuantity) else value
        except DimensionalityError as exc:
            raise ValueError("Grid origin and axes require length units") from exc
        array = as_native_array(values)
        if np.ma.is_masked(values) or array.dtype.kind not in "iuf" or not all_finite(array):
            raise ValueError("Grid lengths must be finite and real")
        return atom_ureg.Quantity(array.astype(float, copy=False), "bohr")

    @field_validator("values", mode="before")
    @classmethod
    def _values(cls, value: Any, info: ValidationInfo) -> Array:
        if isinstance(value, PlainQuantity):
            if np.ma.is_masked(value.magnitude):
                raise ValueError("Grid values cannot be masked")
            value = atomic_grid_values(value, info.data.get("kind", "unknown"))
        if np.ma.is_masked(value):
            raise ValueError("Grid values cannot be masked")
        array = as_native_array(value)
        if array.ndim not in (3, 4) or not all(array.shape):
            raise ValueError("Expected non-empty values with shape (nx, ny, nz[, channels])")
        if array.dtype.kind not in "iuf" or not all_finite(array):
            raise ValueError("Grid values must be finite and real")
        return array[..., 0] if array.ndim == 4 and array.shape[3] == 1 else array

    @model_validator(mode="after")
    def _validate_grid(self) -> Self:
        if np.linalg.matrix_rank(self.axes.magnitude) != 3:
            raise ValueError("Grid axes must be linearly independent")
        if self.channel_ids is not None and len(self.channel_ids) != self.n_channels:
            raise ValueError("Expected one dataset identifier per grid channel")
        if self.nuclear_charges is not None and not all(map(isfinite, self.nuclear_charges)):
            raise ValueError("Grid nuclear charges must be finite")
        return self

    @property
    def shape(self) -> tuple[int, int, int]:
        """Number of samples along the three axes, excluding channels."""
        x, y, z = self.values.shape[:3]
        return x, y, z

    @property
    def n_channels(self) -> int:
        return self.values.shape[3] if self.values.ndim == 4 else 1

    @property
    def unit(self) -> PlainUnit | None:
        """Physical unit of each value, if identified by the source or caller."""
        return atom_ureg.Unit(_UNITS[self.kind]) if self.kind != "unknown" else None
